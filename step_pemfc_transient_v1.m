function [state, metrics] = step_pemfc_transient_v1(state)
%STEP_PEMFC_TRANSIENT_V1 Advance one global coupled transient step.

% 单步推进流程：
% 1) 读取 t_new 的外部工况；
% 2) 推进气体瞬态状态并更新冷却液准稳态；
% 3) 映射到单片电池量并写入旧模型 globals；
% 4) 按热模型选项执行固定温度或 Output_T 一次校正。
global i_current RH_cathode RH_anode coolant_visc coolant_dens
global n_coolant nch_co width_co height_co
global Mix_dens Mix_visc V T_mea T_cell
global Output_V_timing Output_V_internal_diagnostics
global ECSA_factor_cell

step_timer = tic;
t_old = state.t;
t_new = t_old + state.dt;
operating = current_operating_inputs(state, t_new);
ECSA_factor_cell = state.elec.ECSA_factor_cell(:);

% 当前时间点的电流和湿度需要写入 global，供反应源项和电化学模型读取。
i_current = operating.i_current;
RH_cathode = operating.RH_cathode;
RH_anode = operating.RH_anode;
anode_boundary_check = validate_transient_anode_boundary( ...
    operating.P_anode_in, operating.RH_anode, state.thermal.T_in_hyd, ...
    sprintf('step t=%.6g s', t_new));
[air_target_flow, air_target_check] = compute_target_inlet_mass_flow( ...
    'air', operating.i_current, operating.P_cathode_in, ...
    state.thermal.T_in_air, operating.RH_cathode, ...
    operating.Stoich_air_target, global_n(), global_active_area());
[hyd_target_flow, hyd_target_check] = compute_target_inlet_mass_flow( ...
    'hydrogen', operating.i_current, operating.P_anode_in, ...
    state.thermal.T_in_hyd, operating.RH_anode, ...
    operating.Stoich_hyd_target, global_n(), global_active_area());
assert_mixed_target_feasible('air', state.options.air_boundary_mode, ...
    air_target_check, t_new);
assert_mixed_target_feasible('hydrogen', state.options.hyd_boundary_mode, ...
    hyd_target_check, t_new);

% 空气和氢气求解共用部分压降函数的 global 物性，求解前必须切换到对应气体物性。
stage_timer = tic;
Mix_dens = state.air.mix_dens;
Mix_visc = state.air.mix_visc;
air_solver_options = state.options.air_solver;
air_solver_options.boundary_mode = state.options.air_boundary_mode;
air_solver_options.inlet_mass_flow_fn = @(t) air_target_flow;
[~, P_air_step, Q_air_step, info_air] = transient_air_step3_implicit( ...
    state.air.net, state.air.P_nodes, state.air.Q_edges, ...
    state.inputs.P_cathode_in_fn, state.inputs.P_air_outlet_fn, ...
    state.inputs.i_current_fn, state.dt, t_old, t_new, air_solver_options);
timing.air_solve = toc(stage_timer);
air_flow_check = validate_transient_flow_result( ...
    'air', P_air_step(end, :).', Q_air_step(end, :).', info_air, ...
    sprintf('step t=%.6g s', t_new));

stage_timer = tic;
Mix_dens = state.hyd.mix_dens;
Mix_visc = state.hyd.mix_visc;
hyd_solver_options = state.options.hyd_solver;
hyd_solver_options.boundary_mode = state.options.hyd_boundary_mode;
hyd_solver_options.inlet_mass_flow_fn = @(t) hyd_target_flow;
[~, P_hyd_step, Q_hyd_step, info_hyd] = transient_hyd_out_step3_implicit( ...
    state.hyd.net, state.hyd.P_nodes, state.hyd.Q_edges, ...
    state.inputs.P_anode_in_fn, state.inputs.P_hyd_outlet_fn, ...
    state.inputs.i_current_fn, state.dt, t_old, t_new, hyd_solver_options);
timing.hyd_solve = toc(stage_timer);
hyd_flow_check = validate_transient_flow_result( ...
    'hydrogen', P_hyd_step(end, :).', Q_hyd_step(end, :).', info_hyd, ...
    sprintf('step t=%.6g s', t_new));

state.air.P_nodes = P_air_step(end, :).';
state.air.Q_edges = Q_air_step(end, :).';
state.hyd.P_nodes = P_hyd_step(end, :).';
state.hyd.Q_edges = Q_hyd_step(end, :).';

% 冷却液第一版仍为准稳态。入口流量、温度、物性和几何均未变化时，
% 直接复用初始化/最近一次网络解；任一缓存键变化时自动重新求解。
stage_timer = tic;
coolant_visc = physical_par_weg(state.thermal.T_in_coolant, 4);
coolant_dens = physical_par_weg(state.thermal.T_in_coolant, 1);
coolant_cache_available = isfield(state, 'cache') ...
    && isfield(state.cache, 'coolant') && isstruct(state.cache.coolant);
if coolant_cache_available
    [coolant_cache_valid,coolant_reuse_reason] = ...
        coolant_network_cache_is_valid(state.cache.coolant, ...
        operating.Q_coolant_in,state.thermal.T_in_coolant, ...
        coolant_dens,coolant_visc,n_coolant,nch_co,width_co,height_co);
else
    coolant_cache_valid = false;
    coolant_reuse_reason = 'cache_unavailable';
end
if state.options.reuse_coolant_solution && coolant_cache_valid
    [m_coolant,m_intake_coolant,delt_P_coolant,coolant_info] = ...
        reuse_coolant_network_cache(state.cache.coolant,coolant_reuse_reason);
else
    [m_coolant,m_intake_coolant,delt_P_coolant,coolant_info] = ...
        flow_u_coolant_in(operating.Q_coolant_in);
    coolant_info.reused = false;
    if state.options.reuse_coolant_solution
        coolant_info.reuse_reason = coolant_reuse_reason;
    else
        coolant_info.reuse_reason = 'reuse_disabled';
    end
    coolant_info.source_iteration = round(t_new/state.dt);
    state.cache.coolant = make_coolant_network_cache( ...
        operating.Q_coolant_in,state.thermal.T_in_coolant, ...
        coolant_dens,coolant_visc,n_coolant,nch_co,width_co,height_co, ...
        m_coolant,m_intake_coolant,delt_P_coolant,coolant_info);
end
coolant_state_valid = isstruct(coolant_info) && isfield(coolant_info, 'converged') ...
    && coolant_info.converged && isreal([m_coolant(:);m_intake_coolant(:);delt_P_coolant]) ...
    && all(isfinite([m_coolant(:);m_intake_coolant(:);delt_P_coolant]));
if ~coolant_state_valid
    error('PemfcTransientV1:InvalidCoolantFlowState', ...
        '[step t=%.6g s] Coolant flow is invalid or nonconverged.', t_new);
end
state.coolant.m_cell = m_coolant;
state.coolant.m_manifold = m_intake_coolant;
state.coolant.delt_P = delt_P_coolant;
state.coolant.Q_inlet = operating.Q_coolant_in;
state.coolant.info = coolant_info;
timing.coolant_solve = toc(stage_timer);

% 将网络状态转成 Output_T/Output_V 所需的 cell 级压力、流量和入口边界量。
stage_timer = tic;
state.mapping.air = map_air_step3_to_cell(state.air.P_nodes, state.air.Q_edges, state.air.net);
state.mapping.hyd = map_hyd_out_step3_to_cell(state.hyd.P_nodes, state.hyd.Q_edges, state.hyd.net);
state.mapping.coolant = state.coolant;
state.boundary.air = evaluate_transient_gas_boundary( ...
    'air', state.air.P_nodes, state.air.Q_edges, state.air.net, ...
    operating, state.thermal.T_in_air, operating.Stoich_air_target, ...
    state.options.air_boundary_mode, info_air);
state.boundary.hyd = evaluate_transient_gas_boundary( ...
    'hydrogen', state.hyd.P_nodes, state.hyd.Q_edges, state.hyd.net, ...
    operating, state.thermal.T_in_hyd, operating.Stoich_hyd_target, ...
    state.options.hyd_boundary_mode, info_hyd);
timing.mapping = toc(stage_timer);

output_v_predict_check = skipped_diagnostic('Output_V predictor');
output_v_correct_check = skipped_diagnostic('Output_V corrector');
output_v_check = skipped_diagnostic('Output_V');

if strcmpi(state.options.thermal_model, 'steady_output_t')
    % steady_output_t 模式执行一次校正，不做时间步内 Picard 收敛：
    % 先用旧温度算一次电压作为热源，再更新温度，最后用新温度重算电压。
    stage_timer = tic;
    state.mapping = update_transient_global_variables(state.mapping, state.thermal, operating);
    timing.global_before_thermal = toc(stage_timer);

    stage_timer = tic;
    if state.options.enable_electrochem
        V_for_heat = Output_V(T_mea);
        timing.output_v_predict_detail = latest_output_v_timing();
        output_v_predict_check = validate_transient_output_v_result( ...
            V_for_heat, Output_V_internal_diagnostics, ...
            timing.output_v_predict_detail, ...
            sprintf('predictor t=%.6g s', t_new));
    else
        V_for_heat = state.elec.V(:);
        V = V_for_heat;
    end
    timing.output_v_predict = toc(stage_timer);

    % 热模型只取 Output_T 返回的 MEA 温度和入口歧管温升，用于本步校正。
    stage_timer = tic;
    state.thermal = update_steady_output_t_thermal(state, V_for_heat);
    timing.thermal_output_t = toc(stage_timer);

    stage_timer = tic;
    state.mapping = update_transient_global_variables(state.mapping, state.thermal, operating);
    timing.global_after_thermal = toc(stage_timer);

    stage_timer = tic;
    if state.options.enable_electrochem
        V = Output_V(T_mea);
        timing.output_v_correct_detail = latest_output_v_timing();
        output_v_correct_check = validate_transient_output_v_result( ...
            V, Output_V_internal_diagnostics, ...
            timing.output_v_correct_detail, ...
            sprintf('corrector t=%.6g s', t_new));
    else
        V = V_for_heat;
    end
    timing.output_v_correct = toc(stage_timer);
elseif strcmpi(state.options.thermal_model, 'fixed')
    % fixed 模式用于复现早期接口调通路径：温度保持入口/初始设定，只更新电压。
    stage_timer = tic;
    state.thermal = update_fixed_thermal(state.thermal);
    timing.thermal_fixed = toc(stage_timer);

    stage_timer = tic;
    state.mapping = update_transient_global_variables(state.mapping, state.thermal, operating);
    timing.global_update = toc(stage_timer);

    stage_timer = tic;
    if state.options.enable_electrochem
        V = Output_V(T_mea);
        timing.output_v_detail = latest_output_v_timing();
        output_v_check = validate_transient_output_v_result( ...
            V, Output_V_internal_diagnostics, timing.output_v_detail, ...
            sprintf('fixed-thermal Output_V t=%.6g s', t_new));
    else
        V = state.elec.V(:);
    end
    timing.output_v = toc(stage_timer);
else
    error('PemfcTransientV1:InvalidThermalModel', ...
        'options.thermal_model must be ''steady_output_t'' or ''fixed''.');
end
state.elec.V = V;
if state.options.enable_electrochem
    state.elec.ccl = get_output_v_ccl_snapshot( ...
        Output_V_internal_diagnostics,global_n());
end
T_cell = mean(T_mea);
state.thermal.T_cell = T_cell;

% 指标基于本时间步最终校正后的 state 计算，并随 state 一起返回。
stage_timer = tic;
metrics = compute_metrics(state, operating);
timing.metrics = toc(stage_timer);
timing.total = toc(step_timer);
state.metrics = metrics;
state.t = t_new;
state.solver.air = info_air;
state.solver.hyd = info_hyd;
state.solver.coolant = coolant_info;
timing.output_v_predict_diagnostics = output_v_predict_check;
timing.output_v_correct_diagnostics = output_v_correct_check;
timing.output_v_diagnostics = output_v_check;
current_diagnostics_valid = anode_boundary_check.valid ...
    && air_flow_check.valid && hyd_flow_check.valid ...
    && state.boundary.air.valid && state.boundary.hyd.valid ...
    && coolant_info.converged ...
    && output_v_predict_check.valid ...
    && output_v_correct_check.valid && output_v_check.valid;
state.diagnostics.last_step = struct( ...
    'valid',current_diagnostics_valid, ...
    'anode_boundary',anode_boundary_check, ...
    'air_flow',air_flow_check, ...
    'hyd_flow',hyd_flow_check, ...
    'air_boundary',state.boundary.air, ...
    'hyd_boundary',state.boundary.hyd, ...
    'coolant_flow',coolant_info, ...
    'output_v_predict',output_v_predict_check, ...
    'output_v_correct',output_v_correct_check, ...
    'output_v',output_v_check);
state.diagnostics.valid = state.diagnostics.valid && current_diagnostics_valid;
state.timing.last_step = timing;
print_timing(sprintf('step t=%.6g', t_new), timing, state.options);
end

function detail = latest_output_v_timing()
global Output_V_timing
detail = struct();
if isstruct(Output_V_timing) && isfield(Output_V_timing, 'last_call')
    detail = Output_V_timing.last_call;
end
end

function diagnostics = skipped_diagnostic(context)
diagnostics = struct( ...
    'context',char(context), ...
    'valid',true, ...
    'hard_valid',true, ...
    'status','skipped');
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

function thermal = update_steady_output_t_thermal(state, V_for_heat)
global n

% Output_T 沿电堆逐片推进入口温度；这里保留第一版需要的 T_mea 和入口温度。
thermal = state.thermal;
T_mea_new = zeros(n, 1);
T_intake_air = ones(numel(thermal.T_intake_air), 1) * thermal.T_in_air;
T_intake_hyd = ones(numel(thermal.T_intake_hyd), 1) * thermal.T_in_hyd;
T_intake_coolant = ones(numel(thermal.T_intake_coolant), 1) * thermal.T_in_coolant;

for i = 1:n
    output_t_total = Output_T(i, ...
        state.coolant.m_cell(i), ...
        state.coolant.m_cell(i + 1), ...
        state.mapping.air.Q_entry(i), ...
        state.mapping.hyd.Q_entry(i), ...
        state.coolant.m_manifold(i + 1), ...
        state.mapping.air.Q_inlet(i), ...
        state.mapping.hyd.Q_inlet(i), ...
        T_intake_coolant(i), ...
        T_intake_air(i), ...
        T_intake_hyd(i), ...
        V_for_heat(i));

    T_mea_new(i) = output_t_total(1);
    dT_total_manifold = output_t_total(6:8);
    T_intake_coolant(i + 1) = T_intake_coolant(i) + dT_total_manifold(1);
    T_intake_hyd(i + 1) = T_intake_hyd(i) + dT_total_manifold(2);
    T_intake_air(i + 1) = T_intake_air(i) + dT_total_manifold(3);
end

thermal.T_mea = T_mea_new;
thermal.T_cell = mean(T_mea_new);
thermal.T_intake_air = T_intake_air;
thermal.T_intake_hyd = T_intake_hyd;
thermal.T_intake_coolant = T_intake_coolant;
end

function thermal = update_fixed_thermal(thermal)
% 固定温度路径不引入热反馈，只保证 thermal 结构字段形状一致。
thermal.T_cell = mean(thermal.T_mea);
thermal.T_intake_air(:) = thermal.T_in_air;
thermal.T_intake_hyd(:) = thermal.T_in_hyd;
thermal.T_intake_coolant(:) = thermal.T_in_coolant;
end

function print_timing(label, timing, options)
if ~options.verbose_timing
    return;
end

names = fieldnames(timing);
fprintf('[timing:%s]', label);
for i = 1:numel(names)
    value = timing.(names{i});
    if isnumeric(value) && isscalar(value)
        fprintf(' %s=%.4fs', names{i}, value);
    end
end
fprintf('\n');
end

function metrics = compute_metrics(state, operating)
global A_act n coolant_dens

% 这里计算瞬态主入口的兼容输出，同时保留最小化学计量比和质量残差诊断。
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

function assert_mixed_target_feasible(side_name, boundary_mode, diagnostics, t)
if strcmp(boundary_mode, 'mixed') && ~diagnostics.feasible
    error('PemfcTransientV1:UnrealizableMixedBoundary', ...
        ['[%s t=%.6g s] Cannot construct the requested inlet mass flow: ', ...
        '%s.'], side_name, t, diagnostics.status);
end
end

function value = global_n()
global n
value = n;
end

function value = global_active_area()
global A_act
value = A_act;
end
