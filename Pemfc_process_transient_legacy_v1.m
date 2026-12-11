function [CV_V, T_max, Outpower_net, Lamda_min, S_max, Q_cathode_in, eff_ac, state, hist] = Pemfc_process_transient_legacy_v1( ...
    I_test, P_inlet_cathode_test, P_inlet_anode_test, ...
    Q_coolant_in_test, RH_cathode_test, RH_anode_test, Stoich_air_in_test, ...
    Stoich_hyd_in_test, t_end, dt_global, options)
%PEMFC_PROCESS_TRANSIENT_V1 First coupled transient PEMFC stack driver.
%
% Pressures are in Pa. The first seven outputs keep the legacy driver order.
% The default gas boundary mode is 'mixed': inlet pressure and a wet inlet
% mass flow derived from the target excess ratio are prescribed, while the
% outlet pressure is solved. Set options.gas_boundary_mode to
% 'pressure_pressure' to retain the legacy inlet/outlet-pressure boundary.
% Target/actual inlet flows and excess ratios plus solved outlet pressures
% are returned in state.boundary, state.metrics, and hist.boundary.

% 瞬态主入口只负责组织耦合流程：把常数或函数句柄输入统一封装，
% 初始化一次全局/状态结构，然后按 dt_global 推进到 t_end。
if nargin < 11 || isempty(options)
    options = struct();
end
if nargin < 10 || isempty(dt_global)
    dt_global = 1e-3;
end
if nargin < 9 || isempty(t_end)
    t_end = dt_global;
end

add_current_folder_to_path();

inputs = build_inputs(I_test, P_inlet_cathode_test, P_inlet_anode_test, ...
    Q_coolant_in_test, RH_cathode_test, RH_anode_test, Stoich_air_in_test, ...
    Stoich_hyd_in_test, t_end, dt_global, options);

% 初始化阶段会建立初始流场、冷却液、温度、电压，并写入旧模型依赖的 globals。
[state, hist] = initialize_pemfc_transient_v1(inputs, options);
state.metrics = compute_main_metrics(state, current_operating_inputs(state, 0));
hist.metrics = state.metrics;

% 外层是时间步循环；每个时间步内部是否做热-电一次校正由 step 函数控制。
n_steps = round(t_end / dt_global);
next_progress_s = state.options.progress_interval_s;
for k = 1:n_steps
    [state, metrics] = step_pemfc_transient_v1(state);
    hist = append_history(hist, state, metrics, k + 1);
    if next_progress_s > 0 && (state.t + 100*eps(max(state.t,1))) >= next_progress_s
        print_transient_progress(state,metrics,k,n_steps,t_end);
        while next_progress_s <= state.t + 100*eps(max(state.t,1))
            next_progress_s = next_progress_s + state.options.progress_interval_s;
        end
    end
end

% 后处理仍复用旧的 Post_Output_V，只在电化学模型已经启用时执行。
post_output_check = skipped_diagnostic('Post_Output_V');
if state.options.enable_post_output && state.options.enable_electrochem
    [~, S_matrix, Lamda_matrix, ~, ~, ~, post_output_diagnostics] = ...
        Post_Output_V(state.thermal.T_mea);
    post_output_check = validate_post_output_result( ...
        S_matrix, Lamda_matrix, post_output_diagnostics);
    state.post.S_matrix = S_matrix;
    state.post.Lamda_matrix = Lamda_matrix;
    state.post.diagnostics = post_output_diagnostics;
    metrics = state.metrics;
    metrics.S_max = max(S_matrix(:, 4));
    metrics.Lamda_min = min(Lamda_matrix(:, 3));
    state.metrics = metrics;
    hist.metrics(end) = metrics;
elseif state.options.enable_post_output
    warning('PemfcTransientV1:PostOutputSkipped', ...
        'Post_Output_V is skipped because enable_electrochem is false.');
    metrics = state.metrics;
else
    metrics = state.metrics;
end
state.diagnostics.post_output = post_output_check;
state.diagnostics.valid = state.diagnostics.valid && post_output_check.valid;
hist.diagnostics_post_output = post_output_check;

CV_V = metrics.CV_V;
T_max = metrics.T_max;
Outpower_net = metrics.Outpower_net;
Lamda_min = metrics.Lamda_min;
S_max = metrics.S_max;
Q_cathode_in = metrics.Q_cathode_in;
eff_ac = metrics.eff_ac;
validate_compatibility_outputs( ...
    [CV_V,T_max,Outpower_net,Q_cathode_in], ...
    [Lamda_min,S_max],eff_ac,state.options);
end

function inputs = build_inputs(I_test, P_cathode, P_anode, Q_coolant, RH_c, RH_a, ST_air, ST_hyd, t_end, dt, options)
% 输入支持常数或函数句柄；函数句柄用于阶跃、扰动等瞬态边界。
inputs.i_current_fn = make_fn(I_test);
inputs.P_cathode_in_fn = get_function_option(options, 'P_cathode_in_fn', make_fn(P_cathode));
inputs.P_anode_in_fn = get_function_option(options, 'P_anode_in_fn', make_fn(P_anode));
inputs.Q_coolant_in_fn = get_function_option(options, 'Q_coolant_in_fn', make_fn(Q_coolant));
inputs.RH_cathode_fn = get_function_option(options, 'RH_cathode_fn', make_fn(RH_c));
inputs.RH_anode_fn = get_function_option(options, 'RH_anode_fn', make_fn(RH_a));
inputs.Stoich_air_in_fn = get_function_option(options, ...
    'Stoich_air_in_fn', make_fn(ST_air));
inputs.Stoich_hyd_in_fn = get_function_option(options, ...
    'Stoich_hyd_in_fn', make_fn(ST_hyd));
inputs.Stoich_air_in = inputs.Stoich_air_in_fn(0);
inputs.Stoich_hyd_in = inputs.Stoich_hyd_in_fn(0);
inputs.T_air_in = get_option(options, 'T_air_in', 75 + 273.15);
inputs.T_hyd_in = get_option(options, 'T_hyd_in', 75 + 273.15);
inputs.T_coolant_in = get_option(options, 'T_coolant_in', 75 + 273.15);
inputs.t_end = t_end;
inputs.dt_global = dt;
end

function fn = make_fn(value)
if isa(value, 'function_handle')
    fn = value;
else
    fn = @(t) value;
end
end

function fn = get_function_option(options, field_name, default_fn)
if isfield(options, field_name) && ~isempty(options.(field_name))
    fn = options.(field_name);
else
    fn = default_fn;
end
end

function operating = current_operating_inputs(state, t)
operating.i_current = state.inputs.i_current_fn(t);
operating.P_cathode_in = state.inputs.P_cathode_in_fn(t);
operating.P_anode_in = state.inputs.P_anode_in_fn(t);
operating.Q_coolant_in = state.inputs.Q_coolant_in_fn(t);
operating.RH_cathode = state.inputs.RH_cathode_fn(t);
operating.RH_anode = state.inputs.RH_anode_fn(t);
operating.Stoich_air_target = state.inputs.Stoich_air_in_fn(t);
operating.Stoich_hyd_target = state.inputs.Stoich_hyd_in_fn(t);
end

function metrics = compute_main_metrics(state, operating)
global A_act n coolant_dens

% 指标计算保持旧输出顺序，同时保留瞬态诊断字段在 metrics/state 中。
V_cell = state.elec.V(:);
Average_v = mean(V_cell);
metrics.CV_V = sqrt(sum(((Average_v - V_cell) / Average_v).^2.0) / n) * 100;
metrics.T_max = max(state.thermal.T_mea) - 273.15;
metrics.Q_cathode_in = 2 * state.mapping.air.Q_inlet(1);
metrics.Outpower_all = 4 * operating.i_current * A_act * sum(V_cell);
metrics.V_stack_V = sum(V_cell);
metrics.I_cell_A = operating.i_current * A_act;
metrics.I_system_A = 4 * metrics.I_cell_A;
metrics.P_stack_W = metrics.Outpower_all;
metrics.ECSA_factor_min = min(state.elec.ECSA_factor_cell);
metrics.ECSA_factor_max = max(state.elec.ECSA_factor_cell);
metrics.power_pump = 2 / coolant_dens * state.coolant.delt_P / 0.7 * 4;

if state.options.enable_compressor
    [metrics.power_ac, metrics.eff_ac] = enviroment_ac( ...
        state.options.altitude, operating.P_cathode_in, metrics.Q_cathode_in);
else
    metrics.power_ac = 0;
    metrics.eff_ac = NaN;
end

metrics.Outpower_net = metrics.Outpower_all - metrics.power_pump - metrics.power_ac;
metrics.Lamda_min = NaN;
metrics.S_max = NaN;
metrics.min_Stoich_air = min(state.mapping.air.Stoich);
metrics.min_Stoich_hyd = min(state.mapping.hyd.Stoich);
metrics.air_mass_residual = max(abs( ...
    state.mapping.air.Q_mid - state.mapping.air.Q_exit - state.mapping.air.q_o2));
metrics.hyd_mass_residual = max(abs( ...
    state.mapping.hyd.Q_mid - state.mapping.hyd.Q_exit - state.mapping.hyd.q_h2));
metrics = add_boundary_metrics(metrics, state.boundary);
end

function metrics = add_boundary_metrics(metrics, boundary)
metrics.air_target_inlet_mass_flow_kg_s = boundary.air.target_inlet_mass_flow_kg_s;
metrics.air_actual_inlet_mass_flow_kg_s = boundary.air.actual_inlet_mass_flow_kg_s;
metrics.air_inlet_flow_constraint_residual_kg_s = ...
    boundary.air.inlet_flow_constraint_residual_kg_s;
metrics.air_target_excess_ratio = boundary.air.target_excess_ratio;
metrics.air_actual_excess_ratio = boundary.air.actual_excess_ratio;
metrics.air_outlet_pressure_Pa = boundary.air.outlet_pressure_Pa;
metrics.hyd_target_inlet_mass_flow_kg_s = boundary.hyd.target_inlet_mass_flow_kg_s;
metrics.hyd_actual_inlet_mass_flow_kg_s = boundary.hyd.actual_inlet_mass_flow_kg_s;
metrics.hyd_inlet_flow_constraint_residual_kg_s = ...
    boundary.hyd.inlet_flow_constraint_residual_kg_s;
metrics.hyd_target_excess_ratio = boundary.hyd.target_excess_ratio;
metrics.hyd_actual_excess_ratio = boundary.hyd.actual_excess_ratio;
metrics.hyd_outlet_pressure_Pa = boundary.hyd.outlet_pressure_Pa;
end

function hist = append_history(hist, state, metrics, row)
% hist 保存时间序列；state 保存当前步完整状态。两者分开便于后处理和调试。
hist.t(row, 1) = state.t;
hist.V(row, :) = state.elec.V(:).';
hist.T_mea(row, :) = state.thermal.T_mea(:).';
hist.T_cell(row, 1) = state.thermal.T_cell;
hist.ccl = append_transient_ccl_history(hist.ccl,state,row);
hist.metrics(row) = metrics;
if state.options.save_full_state
    hist.air.P_nodes(row, :) = state.air.P_nodes(:).';
    hist.air.Q_edges(row, :) = state.air.Q_edges(:).';
    hist.hyd.P_nodes(row, :) = state.hyd.P_nodes(:).';
    hist.hyd.Q_edges(row, :) = state.hyd.Q_edges(:).';
end
hist.air.P_cell(row, :) = state.mapping.air.P_cell(:).';
hist.air.Q_entry(row, :) = state.mapping.air.Q_entry(:).';
hist.air.Q_exit(row, :) = state.mapping.air.Q_exit(:).';
hist.hyd.P_cell(row, :) = state.mapping.hyd.P_cell(:).';
hist.hyd.Q_entry(row, :) = state.mapping.hyd.Q_entry(:).';
hist.hyd.Q_exit(row, :) = state.mapping.hyd.Q_exit(:).';
hist.coolant.m_cell(row, :) = state.coolant.m_cell(:).';
hist.boundary.air(row) = state.boundary.air;
hist.boundary.hyd(row) = state.boundary.hyd;
hist.solver(row).air = state.solver.air;
hist.solver(row).hyd = state.solver.hyd;
hist.solver(row).coolant = state.solver.coolant;
if isfield(state, 'timing') && isfield(state.timing, 'last_step')
    hist.timing_step{row - 1, 1} = state.timing.last_step;
end
if isfield(state, 'diagnostics') && isfield(state.diagnostics, 'last_step')
    hist.diagnostics_step{row - 1, 1} = state.diagnostics.last_step;
end
end

function print_transient_progress(state,metrics,step,n_steps,t_end)
if t_end > 0
    percent = min(100,100*state.t/t_end);
else
    percent = 100;
end
fprintf(['[transient progress] t=%.0f/%.0f s (%5.1f%%), ', ...
    'step=%d/%d, V_stack=%.3f V, P_net=%.3f kW\n'], ...
    state.t,t_end,percent,step,n_steps,metrics.V_stack_V, ...
    metrics.Outpower_net/1000);
end

function diagnostics = validate_post_output_result(S_matrix, Lamda_matrix, post_output)
nernst_available = isstruct(post_output) && isfield(post_output, 'nernst') ...
    && isstruct(post_output.nernst) && isfield(post_output.nernst, 'valid');
nernst_valid = nernst_available && logical(post_output.nernst.valid);
matrices_are_real = isreal(S_matrix) && isreal(Lamda_matrix);
matrices_are_finite = all(isfinite(S_matrix(:))) && all(isfinite(Lamda_matrix(:)));
valid = nernst_valid && matrices_are_real && matrices_are_finite;
diagnostics = struct( ...
    'context','Post_Output_V', ...
    'valid',valid, ...
    'status','valid', ...
    'nernst_available',nernst_available, ...
    'nernst_valid',nernst_valid, ...
    'matrices_are_real',matrices_are_real, ...
    'matrices_are_finite',matrices_are_finite);
if ~valid
    diagnostics.status = 'invalid_post_output';
    error('PemfcTransientV1:InvalidPostOutput', ...
        ['Post_Output_V returned invalid results: nernst_valid=%d, ', ...
        'real=%d, finite=%d.'], ...
        nernst_valid,matrices_are_real,matrices_are_finite);
end
end

function validate_compatibility_outputs(required_values, post_values, eff_ac, options)
values = required_values(:);
if options.enable_post_output && options.enable_electrochem
    values = [values;post_values(:)]; %#ok<AGROW>
end
if options.enable_compressor
    values = [values;eff_ac]; %#ok<AGROW>
end
if ~isreal(values) || any(~isfinite(values))
    error('PemfcTransientV1:InvalidCompatibilityOutputs', ...
        'The enabled transient outputs must be real and finite.');
end
end

function diagnostics = skipped_diagnostic(context)
diagnostics = struct( ...
    'context',char(context), ...
    'valid',true, ...
    'hard_valid',true, ...
    'status','skipped');
end

function add_current_folder_to_path()
this_dir = fileparts(mfilename('fullpath'));
if ~isempty(this_dir)
    addpath(this_dir);
end
end

function value = get_option(options, name, default_value)
if isfield(options, name) && ~isempty(options.(name))
    value = options.(name);
else
    value = default_value;
end
end
