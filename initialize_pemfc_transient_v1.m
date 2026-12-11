function [state, hist] = initialize_pemfc_transient_v1(inputs, options)
%INITIALIZE_PEMFC_TRANSIENT_V1 Build the first coupled transient state.

% 初始化阶段只构造 t=0 状态：几何/工况 globals、初始流动状态、
% 冷却液准稳态、温度场、电压场，以及供后续时间步使用的 state/hist。
if nargin < 2 || isempty(options)
    options = struct();
end
if ~isfield(inputs, 'Stoich_air_in_fn') || isempty(inputs.Stoich_air_in_fn)
    initial_stoich_air = inputs.Stoich_air_in;
    inputs.Stoich_air_in_fn = @(t) initial_stoich_air;
end
if ~isfield(inputs, 'Stoich_hyd_in_fn') || isempty(inputs.Stoich_hyd_in_fn)
    initial_stoich_hyd = inputs.Stoich_hyd_in;
    inputs.Stoich_hyd_in_fn = @(t) initial_stoich_hyd;
end
options = set_default_options(options);
total_timer = tic;
setup_timer = tic;

global A_act i_current n n_coolant Lx_gas Lx_co nch_gas nch_co
global width_co height_co width_an height_an width_ca height_ca
global Stoich_air_in Stoich_hyd_in P_sat_in T_mea RH_cathode RH_anode
global Stoich_air Stoich_hyd T_cell P_inlet_air P_inlet_hyd
global coolant_dens coolant_visc
global delt_P_hyd delt_P_coolant delt_P_air
global T_in_air T_in_hyd T_in_coolant V
global m_coolant m_air m_hyd m_intake_coolant m_intake_air m_intake_hyd
global T_intake_coolant T_intake_air T_intake_hyd
global Mix_dens Mix_visc
global Output_V_timing Output_V_timing_verbose Output_V_options Output_V_cache
global Output_V_internal_diagnostics
global ECSA_factor_cell

format longE

% Output_V 仍通过 global 接收诊断和快速模式配置；每次新仿真从空缓存开始。
Output_V_timing = [];
Output_V_timing_verbose = options.verbose_output_v_timing;
Output_V_options = options.output_v_options;
Output_V_options.mode = options.output_v_mode;
Output_V_cache = [];

% 电堆几何和基础结构参数。这里保持旧稳态模型的变量名，便于复用子模型。
n = get_option(options, 'n', 350);
n_coolant = n + 1;
A_act = get_option(options, 'A_act', 0.034925);
options.ECSA_factor_cell = normalize_ecsa_factor( ...
    options.ECSA_factor_cell,n);
options.ccl_history_cell_ids = normalize_ccl_history_cell_ids( ...
    options.ccl_history_cell_ids,n);
ECSA_factor_cell = options.ECSA_factor_cell;
Lx_gas = 0.254;
Lx_co = 0.1375;
nch_gas = 115;
nch_co = 50;

width_co = [0.8, 254, 254] * 1e-3;
height_co = [0.3, 35, 20] * 1e-3;
width_ca = [0.5, 95, 95] * 1e-3;
height_ca = [0.4, 40, 25] * 1e-3;
width_an = [0.5, 45, 45] * 1e-3;
height_an = [0.4, 25, 40] * 1e-3;

% 读取 t=0 工况；函数句柄输入在此处取初始值。
i_current = inputs.i_current_fn(0);
T_in_air = get_option(inputs, 'T_air_in', 75 + 273.15);
T_in_hyd = get_option(inputs, 'T_hyd_in', 75 + 273.15);
T_in_coolant = get_option(inputs, 'T_coolant_in', 75 + 273.15);
RH_cathode = inputs.RH_cathode_fn(0);
RH_anode = inputs.RH_anode_fn(0);
Stoich_air_in = inputs.Stoich_air_in_fn(0);
Stoich_hyd_in = inputs.Stoich_hyd_in_fn(0);

T_cell = get_option(options, 'T_initial', 353.15);
T_mea = ones(n, 1) * T_cell;
P_sat_in = saturation_pressure_from_temperature(T_cell);
V = ones(n, 1) * get_option(options, 'V_initial', 0.6);

% 先给旧模型依赖的流量、化学计量比和温度 globals 一个一致初值。
coolant_visc = physical_par_weg(T_in_coolant, 4);
coolant_dens = physical_par_weg(T_in_coolant, 1);
m_air = zeros(n, 1);
m_hyd = zeros(n, 1);
m_intake_air = zeros(n, 1);
m_intake_hyd = zeros(n, 1);
Stoich_air = ones(n, 1) * Stoich_air_in;
Stoich_hyd = ones(n, 1) * Stoich_hyd_in;
m_coolant = inputs.Q_coolant_in_fn(0) * coolant_dens / n_coolant / 60000 * ones(n_coolant, 1);
m_intake_coolant = zeros(n_coolant, 1);
delt_P_air = 0;
delt_P_hyd = 0;
delt_P_coolant = 0;

T_intake_air = ones(n + 1, 1) * T_in_air;
T_intake_hyd = ones(n + 1, 1) * T_in_hyd;
T_intake_coolant = ones(n_coolant, 1) * T_in_coolant;
timing.parameter_setup = toc(setup_timer);

P_cathode_in_0 = inputs.P_cathode_in_fn(0);
P_anode_in_0 = inputs.P_anode_in_fn(0);
Q_coolant_in_0 = inputs.Q_coolant_in_fn(0);
anode_boundary_check = validate_transient_anode_boundary( ...
    P_anode_in_0, RH_anode, T_in_hyd, 'initialization');
[~, air_target_check] = compute_target_inlet_mass_flow( ...
    'air', i_current, P_cathode_in_0, T_in_air, RH_cathode, ...
    Stoich_air_in, n, A_act);
[~, hyd_target_check] = compute_target_inlet_mass_flow( ...
    'hydrogen', i_current, P_anode_in_0, T_in_hyd, RH_anode, ...
    Stoich_hyd_in, n, A_act);
assert_initial_mixed_target('air', options.air_boundary_mode, air_target_check);
assert_initial_mixed_target('hydrogen', options.hyd_boundary_mode, hyd_target_check);

% 初始空气/氢气网络状态由现有三阶段模型给出；这里不展开流量分配内部。
stage_timer = tic;
air_net = build_air_network_step3();
air_init_options = options.init_options;
if strcmp(options.air_boundary_mode, 'mixed')
    air_init_options.fix_inlet_flow = true;
    air_init_options.inlet_mass_flow_temperature_K = T_in_air;
end
[P_air_0, Q_air_0, air_net, air_init] = initialize_air_step3( ...
    P_cathode_in_0, air_net, air_init_options);
air_mix_dens = Mix_dens;
air_mix_visc = Mix_visc;
timing.air_init = toc(stage_timer);

stage_timer = tic;
hyd_net = build_hyd_network_out_step3();
hyd_init_options = options.init_options;
if strcmp(options.hyd_boundary_mode, 'mixed')
    hyd_init_options.fix_inlet_flow = true;
    hyd_init_options.inlet_mass_flow_temperature_K = T_in_hyd;
end
[P_hyd_0, Q_hyd_0, hyd_net, hyd_init] = initialize_hyd_out_step3( ...
    P_anode_in_0, hyd_net, hyd_init_options);
hyd_mix_dens = Mix_dens;
hyd_mix_visc = Mix_visc;
timing.hyd_init = toc(stage_timer);

% 冷却液当前仍按准稳态处理，作为每个时间步的边界/热模型输入。
stage_timer = tic;
[m_coolant, m_intake_coolant, delt_P_coolant, coolant_info] = ...
    flow_u_coolant_in(Q_coolant_in_0);
coolant_state_valid = isstruct(coolant_info) && isfield(coolant_info, 'converged') ...
    && coolant_info.converged && isreal([m_coolant(:);m_intake_coolant(:);delt_P_coolant]) ...
    && all(isfinite([m_coolant(:);m_intake_coolant(:);delt_P_coolant]));
if ~coolant_state_valid
    error('PemfcTransientV1:CoolantInitializationFailed', ...
        'The coolant flow used for transient initialization is invalid or nonconverged.');
end
coolant_info.reused = false;
coolant_info.reuse_reason = 'initial_network_solve';
coolant_info.source_iteration = 0;
coolant_cache = make_coolant_network_cache( ...
    Q_coolant_in_0,T_in_coolant,coolant_dens,coolant_visc, ...
    n_coolant,nch_co,width_co,height_co,m_coolant,m_intake_coolant, ...
    delt_P_coolant,coolant_info);
timing.coolant_init = toc(stage_timer);

inputs.P_air_outlet_fn = get_outlet_fn(options, 'P_air_outlet_fn', air_init.P_out_boundary_ss);
inputs.P_hyd_outlet_fn = get_outlet_fn(options, 'P_hyd_outlet_fn', hyd_init.P_out_boundary_ss);

state.t = 0;
state.dt = inputs.dt_global;
state.t_end = inputs.t_end;
state.inputs = inputs;
state.options = options;

% state 是瞬态主状态容器；后续 step 函数只更新 state，不重新初始化全局常量。
state.air.P_nodes = P_air_0;
state.air.Q_edges = Q_air_0;
state.air.net = air_net;
state.air.init = air_init;
state.air.mix_dens = air_mix_dens;
state.air.mix_visc = air_mix_visc;

state.hyd.P_nodes = P_hyd_0;
state.hyd.Q_edges = Q_hyd_0;
state.hyd.net = hyd_net;
state.hyd.init = hyd_init;
state.hyd.mix_dens = hyd_mix_dens;
state.hyd.mix_visc = hyd_mix_visc;

state.coolant.m_cell = m_coolant;
state.coolant.m_manifold = m_intake_coolant;
state.coolant.delt_P = delt_P_coolant;
state.coolant.Q_inlet = Q_coolant_in_0;
state.coolant.info = coolant_info;
state.cache.coolant = coolant_cache;

state.thermal.T_mea = T_mea;
state.thermal.T_cell = T_cell;
state.thermal.T_in_air = T_in_air;
state.thermal.T_in_hyd = T_in_hyd;
state.thermal.T_in_coolant = T_in_coolant;
state.thermal.T_intake_air = T_intake_air;
state.thermal.T_intake_hyd = T_intake_hyd;
state.thermal.T_intake_coolant = T_intake_coolant;

% 把网络节点/边变量映射成单片电池量，并写回旧 Output_T/Output_V 需要的 globals。
stage_timer = tic;
state.mapping.air = map_air_step3_to_cell(P_air_0, Q_air_0, air_net);
state.mapping.hyd = map_hyd_out_step3_to_cell(P_hyd_0, Q_hyd_0, hyd_net);
state.mapping.coolant = state.coolant;

operating = current_operating_inputs(state, 0);
state.mapping = update_transient_global_variables(state.mapping, state.thermal, operating);
state.boundary.air = evaluate_transient_gas_boundary( ...
    'air', P_air_0, Q_air_0, air_net, operating, T_in_air, ...
    operating.Stoich_air_target, options.air_boundary_mode, ...
    air_init.steady_flow_info);
state.boundary.hyd = evaluate_transient_gas_boundary( ...
    'hydrogen', P_hyd_0, Q_hyd_0, hyd_net, operating, T_in_hyd, ...
    operating.Stoich_hyd_target, options.hyd_boundary_mode, ...
    hyd_init.steady_flow_info);
timing.mapping_global = toc(stage_timer);

% 初始电压是一次冷启动 Output_V；cached_fast 模式下会把收敛状态存入缓存。
stage_timer = tic;
initial_output_v_check = skipped_diagnostic('initial Output_V');
if options.enable_electrochem
    V = Output_V(T_mea);
end
timing.initial_output_v = toc(stage_timer);
if options.enable_electrochem
    timing.initial_output_v_detail = latest_output_v_timing();
    initial_output_v_check = validate_transient_output_v_result( ...
        V, Output_V_internal_diagnostics, timing.initial_output_v_detail, ...
        'initial Output_V');
end
timing.initial_output_v_diagnostics = initial_output_v_check;
state.elec.V = V;
state.elec.ccl = get_output_v_ccl_snapshot(Output_V_internal_diagnostics,n);
state.elec.ECSA_factor_cell = ECSA_factor_cell;
state.elec.power_gross = 4 * i_current * A_act * sum(V);
state.elec.power_net = state.elec.power_gross;

state.metrics = struct();
state.solver.air = air_init.steady_flow_info;
state.solver.hyd = hyd_init.steady_flow_info;
state.solver.coolant = coolant_info;
state.diagnostics.initial = struct( ...
    'valid',anode_boundary_check.valid ...
        && air_init.steady_flow_info.converged ...
        && hyd_init.steady_flow_info.converged ...
        && coolant_info.converged ...
        && air_init.edge_pressure_residual.valid ...
        && hyd_init.edge_pressure_residual.valid ...
        && state.boundary.air.valid ...
        && state.boundary.hyd.valid ...
        && initial_output_v_check.valid, ...
    'anode_boundary',anode_boundary_check, ...
    'air_steady_flow',air_init.steady_flow_info, ...
    'hyd_steady_flow',hyd_init.steady_flow_info, ...
    'coolant_flow',coolant_info, ...
    'air_mapped_edge_pressure',air_init.edge_pressure_residual, ...
    'hyd_mapped_edge_pressure',hyd_init.edge_pressure_residual, ...
    'air_boundary',state.boundary.air, ...
    'hyd_boundary',state.boundary.hyd, ...
    'output_v',initial_output_v_check);
state.diagnostics.valid = state.diagnostics.initial.valid;
timing.total = toc(total_timer);
state.timing.init = timing;
print_timing('init', timing, options);
% Store the t=0 snapshot; later steps append in the driver.
hist = initialize_history(state);
end

function options = set_default_options(options)
% Mixed inlet-pressure/inlet-flow boundaries are the default. The legacy
% pressure-pressure mode remains selectable globally or per gas side.
options.init_options = get_option(options, 'init_options', struct());
options.air_solver = get_option(options, 'air_solver', default_air_solver_options());
options.hyd_solver = get_option(options, 'hyd_solver', default_hyd_solver_options());
options.gas_boundary_mode = normalize_boundary_mode( ...
    get_option(options, 'gas_boundary_mode', ...
    get_option(options, 'boundary_mode', 'mixed')));
options.air_boundary_mode = normalize_boundary_mode( ...
    get_option(options, 'air_boundary_mode', options.gas_boundary_mode));
options.hyd_boundary_mode = normalize_boundary_mode( ...
    get_option(options, 'hyd_boundary_mode', options.gas_boundary_mode));
options.air_solver.boundary_mode = options.air_boundary_mode;
options.hyd_solver.boundary_mode = options.hyd_boundary_mode;
options.enable_electrochem = get_option(options, 'enable_electrochem', true);
options.enable_compressor = get_option(options, 'enable_compressor', true);
options.enable_post_output = get_option(options, 'enable_post_output', true);
options.save_full_state = get_option(options, 'save_full_state', true);
options.altitude = get_option(options, 'altitude', 0);
options.verbose_timing = get_option(options, 'verbose_timing', false);
options.verbose_output_v_timing = get_option(options, 'verbose_output_v_timing', options.verbose_timing);
options.progress_interval_s = get_option(options,'progress_interval_s',0);
validateattributes(options.progress_interval_s,{'numeric'}, ...
    {'scalar','real','finite','nonnegative'},mfilename, ...
    'options.progress_interval_s');
options.output_v_mode = normalize_output_v_mode( ...
    get_option(options, 'output_v_mode', 'legacy'));
options.output_v_options = get_option(options, 'output_v_options', struct());
options.reuse_coolant_solution = logical(get_option( ...
    options, 'reuse_coolant_solution', true));
options.ECSA_factor_cell = get_option(options, 'ECSA_factor_cell', 1);
options.ccl_history_cell_ids = get_option(options, ...
    'ccl_history_cell_ids', []);
options.thermal_model = normalize_thermal_model( ...
    get_option(options, 'thermal_model', 'steady_output_t'));
end

function opts = default_air_solver_options()
opts.max_iter = 80;
opts.tol_P = 1e-4;
opts.tol_Q = 1e-10;
opts.relaxation = 0.75;
opts.verbose = false;
end

function opts = default_hyd_solver_options()
opts.max_iter = 80;
opts.tol_P = 1e-2;
opts.tol_Q = 1e-9;
opts.relaxation = 1.0;
opts.verbose = false;
end

function fn = get_outlet_fn(options, field_name, default_value)
if isfield(options, field_name) && ~isempty(options.(field_name))
    fn = options.(field_name);
else
    fn = @(t) default_value;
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

function hist = initialize_history(state)
% 历史数组只保存时间序列诊断；完整可恢复状态仍在 state 中。
hist.t = state.t;
hist.V = state.elec.V(:).';
hist.T_mea = state.thermal.T_mea(:).';
hist.T_cell = state.thermal.T_cell;
hist.ccl = initialize_transient_ccl_history(state);
hist.metrics = struct([]);
if state.options.save_full_state
    hist.air.P_nodes = state.air.P_nodes(:).';
    hist.air.Q_edges = state.air.Q_edges(:).';
    hist.hyd.P_nodes = state.hyd.P_nodes(:).';
    hist.hyd.Q_edges = state.hyd.Q_edges(:).';
end
hist.air.P_cell = state.mapping.air.P_cell(:).';
hist.air.Q_entry = state.mapping.air.Q_entry(:).';
hist.air.Q_exit = state.mapping.air.Q_exit(:).';
hist.hyd.P_cell = state.mapping.hyd.P_cell(:).';
hist.hyd.Q_entry = state.mapping.hyd.Q_entry(:).';
hist.hyd.Q_exit = state.mapping.hyd.Q_exit(:).';
hist.coolant.m_cell = state.coolant.m_cell(:).';
hist.boundary.air = state.boundary.air;
hist.boundary.hyd = state.boundary.hyd;
hist.solver = struct([]);
hist.timing_init = state.timing.init;
hist.timing_step = {};
hist.diagnostics_init = state.diagnostics.initial;
hist.diagnostics_step = {};
end

function assert_initial_mixed_target(side_name, boundary_mode, diagnostics)
if strcmp(boundary_mode, 'mixed') && ~diagnostics.feasible
    error('PemfcTransientV1:UnrealizableMixedBoundary', ...
        ['[%s initialization] Cannot construct the requested inlet ', ...
        'mass flow: %s.'], side_name, diagnostics.status);
end
end

function diagnostics = skipped_diagnostic(context)
diagnostics = struct( ...
    'context',char(context), ...
    'valid',true, ...
    'hard_valid',true, ...
    'status','skipped');
end

function detail = latest_output_v_timing()
global Output_V_timing
detail = struct();
if isstruct(Output_V_timing) && isfield(Output_V_timing, 'last_call')
    detail = Output_V_timing.last_call;
end
end

function P_sat = saturation_pressure_from_temperature(T)
T_c = T - 273.15;
P_sat = power(10, ...
    1.4454e-7 * power(T_c, 3) ...
    - 9.1837e-5 * power(T_c, 2) ...
    + 0.02953 * T_c ...
    - 2.1794) * 101325;
end

function value = get_option(options, name, default_value)
if isfield(options, name) && ~isempty(options.(name))
    value = options.(name);
else
    value = default_value;
end
end

function thermal_model = normalize_thermal_model(value)
thermal_model = lower(char(value));
if ~ismember(thermal_model, {'steady_output_t', 'fixed'})
    error('PemfcTransientV1:InvalidThermalModel', ...
        'options.thermal_model must be ''steady_output_t'' or ''fixed''.');
end
end

function output_v_mode = normalize_output_v_mode(value)
output_v_mode = lower(char(value));
if ~ismember(output_v_mode, {'legacy', 'cached_fast'})
    error('PemfcTransientV1:InvalidOutputVMode', ...
        'options.output_v_mode must be ''legacy'' or ''cached_fast''.');
end
end

function factor = normalize_ecsa_factor(value,n_cell)
if isscalar(value)
    factor = repmat(value,n_cell,1);
elseif isnumeric(value) && numel(value) == n_cell
    factor = value(:);
else
    error('PemfcTransientV1:InvalidECSAFactor', ...
        'options.ECSA_factor_cell must be scalar or contain one value per cell.');
end
if ~isreal(factor) || any(~isfinite(factor)) || any(factor <= 0)
    error('PemfcTransientV1:InvalidECSAFactor', ...
        'ECSA factors must be real, finite, and positive.');
end
end

function cell_ids = normalize_ccl_history_cell_ids(value,n_cell)
if ischar(value) || (isstring(value) && isscalar(value))
    if strcmpi(char(value),'all')
        cell_ids = 1:n_cell;
    else
        error('PemfcTransientV1:InvalidCCLHistoryCells', ...
            'ccl_history_cell_ids text value must be ''all''.');
    end
elseif isempty(value)
    cell_ids = zeros(1,0);
else
    validateattributes(value,{'numeric'}, ...
        {'vector','real','finite','integer','>=',1,'<=',n_cell}, ...
        mfilename,'options.ccl_history_cell_ids');
    cell_ids = unique(value(:).','stable');
end
end

function mode = normalize_boundary_mode(value)
mode = lower(strrep(char(value), '-', '_'));
if ismember(mode, {'pressure', 'fixed_pressure', 'legacy', 'pressure_pressure'})
    mode = 'pressure_pressure';
elseif ismember(mode, {'mixed', 'pressure_flow', 'inlet_pressure_flow'})
    mode = 'mixed';
else
    error('PemfcTransientV1:InvalidBoundaryMode', ...
        ['Gas boundary mode must be ''mixed'' or ', ...
        '''pressure_pressure''.']);
end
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
