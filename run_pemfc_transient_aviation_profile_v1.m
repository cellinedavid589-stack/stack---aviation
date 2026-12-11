function result = run_pemfc_transient_aviation_profile_v1(cfg)
%RUN_PEMFC_TRANSIENT_AVIATION_PROFILE_V1 One complete fixed-health flight.
% cfg: optional experiment struct; t_end_s/dt_s seconds, boundary functions
% in SI, coolant L/min at the compatibility gateway. Default flight 1200 s.
% potential_field accepts cfg.health (Nc x Nl layer retention, membrane to
% gas). Standalone numeric ECSA_factor_cell means uniform layer scaling.
% Independently initializes gas/thermal/water state for each invocation.
% Health stays fixed during the trajectory. Returns summary, histories and
% output paths; full local RHE potentials (V) and layer health are saved MAT.
% Peripheral saving/progress is owned here; nonfinite fields, incompatible
% health or an unexpected execution route throw. No lifetime advance here.
% For explicit single_stack calls, omitted coolant settings follow the NT
% condition catalog; HT callers pass the HT catalog boundaries explicitly.
if nargin < 1 || isempty(cfg)
    cfg = struct();
end
root=fileparts(mfilename('fullpath'));
addpath(root,fullfile(root,'pemfc_potential'),fullfile(root,'thermal_shared_mean3'), ...
    fullfile(root,'thermal_reference_stage3'),fullfile(root,'thermal_reduction_stage4'));
cfg = normalize_config(cfg);
validate_time_grid(cfg.t_end_s,cfg.dt_s);

this_dir = fileparts(mfilename('fullpath'));
if ~isempty(this_dir)
    addpath(this_dir);
end

profile = build_profile(cfg);
options = build_solver_options(cfg,profile);

fprintf('\n=== Aviation profile at degradation mission %d ===\n', ...
    cfg.coupling_point_mission);
fprintf('t_end = %.3f s (%.3f min), dt = %.3f s, steps = %d\n', ...
    cfg.t_end_s,cfg.t_end_s/60,cfg.dt_s,round(cfg.t_end_s/cfg.dt_s));
fprintf('cells = %d, CCL history cells (%d) = %s, boundary = mixed\n', ...
    cfg.n_cell,numel(cfg.ccl_cell_ids),mat2str(cfg.ccl_cell_ids));
fprintf('ECSA factor mean/min/max = %.6g / %.6g / %.6g; compressor/EIS disabled.\n', ...
    mean(cfg.ECSA_factor_cell),min(cfg.ECSA_factor_cell), ...
    max(cfg.ECSA_factor_cell));

run_timer = tic;
[~,~,~,~,~,~,~,state,hist] = Pemfc_process_transient_v1( ...
    profile.i_current_A_m2_fn, ...
    profile.P_cathode_initial_Pa,profile.P_anode_initial_Pa, ...
    cfg.Q_coolant_L_min,cfg.RH_cathode,cfg.RH_anode, ...
    cfg.stoich_air,cfg.stoich_hyd,cfg.t_end_s,cfg.dt_s,options);
elapsed_s = toc(run_timer);

[stack_table,ccl_table] = build_output_tables(hist,profile,cfg);
summary = build_summary(stack_table,ccl_table,state,cfg,elapsed_s);
summary.performance_model=cfg.performance_model; summary.execution_path=state.execution_path;
summary.flow_topology=cfg.flow_topology;
validate_outputs(hist,stack_table,ccl_table,state,cfg);
paths = save_outputs(cfg,state,hist,stack_table,ccl_table,summary);

result = struct( ...
    'config',cfg, ...
    'profile',profile, ...
    'summary',summary, ...
    'stack_table',stack_table, ...
    'ccl_table',ccl_table, ...
    'state',state, ...
    'hist',hist, ...
    'paths',paths);

fprintf('Aviation profile finished in %.3f s.\n',elapsed_s);
fprintf('Mission gross/net energy = %.6g / %.6g kWh.\n', ...
    summary.gross_energy_kWh,summary.net_energy_kWh);
end

function cfg = normalize_config(cfg)
defaults = struct( ...
    't_end_s',20*60, ...
    'dt_s',1.0, ...
    'n_cell',350, ...
    'ccl_cell_ids',[], ...
    'ECSA_factor_cell',[], ...
    'health',[], ...
    'performance_model','legacy', ...
    'flow_topology','legacy_shared', ...
    'inlet_mode','legacy_rh', ...
    'coupling',struct('mode','vtv'), ...
    'coupling_point_mission',0, ...
    'Q_coolant_L_min',900, ...
    'T_air_in_K',75+273.15, ...
    'T_hyd_in_K',75+273.15, ...
    'T_coolant_in_K',75+273.15, ...
    'T_initial_K',80+273.15, ...
    'RH_cathode',1.0, ...
    'RH_anode',1.0, ...
    'stoich_air',1.6, ...
    'stoich_hyd',1.6, ...
    'P_anode_initial_Pa',270e3, ...
    'P_cathode_initial_Pa',250e3, ...
    'P_anode_cruise_Pa',210e3, ...
    'P_cathode_cruise_Pa',190e3, ...
    'mission_id','aviation_BOL_v1', ...
    'output_prefix','aviation_BOL', ...
    'output_dir','', ...
    'save_results',true, ...
    'save_full_history',true, ...
    'save_full_network_state',true, ...
    'thermal_model','steady_output_t', ...
    'output_v_mode','cached_fast', ...
    'verbose_timing',false, ...
    'progress_interval_s',10);

if ~isstruct(cfg) || ~isscalar(cfg)
    error('PemfcAviation:InvalidConfig','cfg must be a scalar struct.');
end
names = fieldnames(cfg);
for i = 1:numel(names)
    if ~isfield(defaults,names{i})
        error('PemfcAviation:UnknownConfig','Unknown cfg field: %s.',names{i});
    end
    defaults.(names{i}) = cfg.(names{i});
end
if strcmp(defaults.flow_topology,'single_stack')
    condition=aviation_ccl_operating_condition_v1('normal_temp_normal_pressure');
    for name={'Q_coolant_L_min','T_coolant_in_K'}
        if ~isfield(cfg,name{1}), defaults.(name{1})=condition.(name{1}); end
    end
end
cfg = defaults;

if isempty(cfg.ccl_cell_ids)
    if cfg.n_cell == 350
        cfg.ccl_cell_ids = [1 40 80 120 160 175 220 265 310 350];
    else
        cfg.ccl_cell_ids = unique(round(linspace(1,cfg.n_cell, ...
            min(10,cfg.n_cell))),'stable');
    end
end
if isempty(cfg.output_dir)
    cfg.output_dir = fullfile(fileparts(mfilename('fullpath')), ...
        'aviation_profile_results');
end

validateattributes(cfg.t_end_s,{'numeric'},{'scalar','real','finite','nonnegative'});
validateattributes(cfg.dt_s,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(cfg.n_cell,{'numeric'},{'scalar','integer','>=',3});
if strcmp(cfg.performance_model,'potential_field')
    [~,g,~,~,num]=pemfc_potential_parameters();
    if isempty(num.x_c_m), edges=linspace(0,g.L_c_m,num.N_c+1).'; else, edges=num.x_c_m(:); end
    value=cfg.health; if isempty(value), value=cfg.ECSA_factor_cell; end
    cfg.health=pemfc_stage1_health(value,cfg.n_cell,edges);
    assert(isequal(cfg.health.cell_ids,(1:cfg.n_cell).'),'PemfcAviation:HealthOrder','Health cell order mismatch.');
    cfg.ECSA_factor_cell=cfg.health.ECSA_factor_cell;
else
    assert(isempty(cfg.health),'PemfcAviation:HealthModel','Layer health requires potential_field.');
    cfg.ECSA_factor_cell=normalize_ecsa_factor(cfg.ECSA_factor_cell,cfg.n_cell);
end
validateattributes(cfg.coupling_point_mission,{'numeric'}, ...
    {'scalar','real','finite','integer','nonnegative'});
validateattributes(cfg.ccl_cell_ids,{'numeric'}, ...
    {'vector','real','finite','integer','>=',1,'<=',cfg.n_cell});
cfg.ccl_cell_ids = cfg.ccl_cell_ids(:).';
if numel(unique(cfg.ccl_cell_ids)) ~= numel(cfg.ccl_cell_ids)
    error('PemfcAviation:DuplicateCCLCellIds', ...
        'cfg.ccl_cell_ids must not contain duplicate cell IDs.');
end
validateattributes(cfg.Q_coolant_L_min,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(cfg.T_air_in_K,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(cfg.T_hyd_in_K,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(cfg.T_coolant_in_K,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(cfg.T_initial_K,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(cfg.RH_cathode,{'numeric'},{'scalar','real','finite','>=',0,'<=',1});
validateattributes(cfg.RH_anode,{'numeric'},{'scalar','real','finite','>=',0,'<=',1});
validateattributes(cfg.stoich_air,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(cfg.stoich_hyd,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(cfg.P_anode_initial_Pa,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(cfg.P_cathode_initial_Pa,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(cfg.P_anode_cruise_Pa,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(cfg.P_cathode_cruise_Pa,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(cfg.progress_interval_s,{'numeric'}, ...
    {'scalar','real','finite','nonnegative'});
cfg.save_results = logical(cfg.save_results);
cfg.save_full_history = logical(cfg.save_full_history);
cfg.save_full_network_state = logical(cfg.save_full_network_state);
cfg.verbose_timing = logical(cfg.verbose_timing);
cfg.output_dir = char(cfg.output_dir);
cfg.mission_id = char(string(cfg.mission_id));
cfg.output_prefix = char(string(cfg.output_prefix));
if isempty(cfg.mission_id) || isempty(cfg.output_prefix)
    error('PemfcAviation:InvalidOutputName', ...
        'mission_id and output_prefix must not be empty.');
end
if isempty(regexp(cfg.output_prefix,'^[A-Za-z0-9_-]+$','once'))
    error('PemfcAviation:InvalidOutputPrefix', ...
        'output_prefix may contain only letters, numbers, underscore, and hyphen.');
end

% 明确记录本版研究边界。
cfg.cycle_repeat_mode = 'direct_end_to_start_concatenation';
cfg.is_BOL = cfg.coupling_point_mission == 0 ...
    && all(cfg.ECSA_factor_cell == 1);
cfg.degradation_enabled = ~cfg.is_BOL;
cfg.compressor_enabled = false;
cfg.EIS_enabled = false;
cfg.pressure_basis = 'absolute';
cfg.ccl_spatial_basis = 'CCL_layer_average';
cfg.V_ccl_basis = 'V_cell_plus_eta_ohm_plus_eta_a';
if strcmp(cfg.performance_model,'potential_field')
    cfg.V_ccl_basis='resolved_local_RHE_pH0'; cfg.ccl_spatial_basis='membrane_to_gas_layers';
end
end

function validate_time_grid(t_end,dt)
n_step = round(t_end/dt);
tol = 100 * eps(max([t_end,dt,1]));
if abs(n_step*dt-t_end) > tol
    error('PemfcAviation:NonintegralTimeGrid', ...
        't_end_s must be an integer multiple of dt_s.');
end
end

function profile = build_profile(cfg)
profile.prepare_end_s = 3*60;
profile.takeoff_ramp_end_s = 3.5*60;
profile.takeoff_end_s = 4*60;
profile.climb_end_s = 16*60;
profile.nominal_end_s = 20*60;
profile.P_anode_initial_Pa = cfg.P_anode_initial_Pa;
profile.P_cathode_initial_Pa = cfg.P_cathode_initial_Pa;
profile.P_anode_cruise_Pa = cfg.P_anode_cruise_Pa;
profile.P_cathode_cruise_Pa = cfg.P_cathode_cruise_Pa;
profile.i_prepare_A_cm2 = 1.0;
profile.i_takeoff_A_cm2 = 1.5;
profile.i_cruise_A_cm2 = 0.9;
profile.i_current_A_cm2_fn = @(t) current_density_profile(t,profile);
profile.i_current_A_m2_fn = @(t) 1e4 * current_density_profile(t,profile);
profile.P_cathode_Pa_fn = @(t) cathode_pressure_profile(t,profile);
profile.P_anode_Pa_fn = @(t) anode_pressure_profile(t,profile);
profile.flight_phase_fn = @(t) flight_phase(t,profile);
profile.cycle_repeat_mode = cfg.cycle_repeat_mode;
end

function options = build_solver_options(cfg,profile)
options = struct();
options.n = cfg.n_cell;
options.performance_model=cfg.performance_model; options.health=cfg.health;
options.flow_topology=cfg.flow_topology; options.inlet_mode=cfg.inlet_mode;
options.coupling=cfg.coupling;
options.gas_boundary_mode = 'mixed';
options.enable_electrochem = true;
options.enable_post_output = false;
options.enable_compressor = false;
options.save_full_state = cfg.save_full_network_state;
options.thermal_model = cfg.thermal_model;
options.output_v_mode = cfg.output_v_mode;
options.verbose_timing = cfg.verbose_timing;
options.verbose_output_v_timing = cfg.verbose_timing;
options.progress_interval_s = cfg.progress_interval_s;
options.reuse_coolant_solution = true;
options.T_air_in = cfg.T_air_in_K;
options.T_hyd_in = cfg.T_hyd_in_K;
options.T_coolant_in = cfg.T_coolant_in_K;
options.T_initial = cfg.T_initial_K;
options.P_cathode_in_fn = profile.P_cathode_Pa_fn;
options.P_anode_in_fn = profile.P_anode_Pa_fn;
options.Q_coolant_in_fn = @(t) cfg.Q_coolant_L_min;
options.RH_cathode_fn = @(t) cfg.RH_cathode;
options.RH_anode_fn = @(t) cfg.RH_anode;
options.Stoich_air_in_fn = @(t) cfg.stoich_air;
options.Stoich_hyd_in_fn = @(t) cfg.stoich_hyd;
options.ccl_history_cell_ids = cfg.ccl_cell_ids;
options.ECSA_factor_cell = cfg.ECSA_factor_cell;
end

function value = current_density_profile(t,p)
if t < p.prepare_end_s
    value = p.i_prepare_A_cm2;
elseif t < p.takeoff_ramp_end_s
    value = p.i_prepare_A_cm2 + (t-p.prepare_end_s)/60;
elseif t < p.takeoff_end_s
    value = p.i_takeoff_A_cm2;
elseif t < p.climb_end_s
    value = p.i_takeoff_A_cm2 - 0.05*(t-p.takeoff_end_s)/60;
else
    value = p.i_cruise_A_cm2;
end
end

function value = cathode_pressure_profile(t,p)
if t < p.takeoff_end_s
    value = p.P_cathode_initial_Pa;
elseif t < p.climb_end_s
    value = p.P_cathode_initial_Pa - 5e3*(t-p.takeoff_end_s)/60;
else
    value = p.P_cathode_cruise_Pa;
end
end

function value = anode_pressure_profile(t,p)
if t < p.takeoff_end_s
    value = p.P_anode_initial_Pa;
elseif t < p.climb_end_s
    value = p.P_anode_initial_Pa - 5e3*(t-p.takeoff_end_s)/60;
else
    value = p.P_anode_cruise_Pa;
end
end

function value = flight_phase(t,p)
if t < p.prepare_end_s
    value = 'ground_prepare';
elseif t < p.takeoff_ramp_end_s
    value = 'takeoff_ramp';
elseif t < p.takeoff_end_s
    value = 'takeoff_hold';
elseif t < p.climb_end_s
    value = 'climb';
else
    value = 'cruise';
end
end

function [stack_table,ccl_table] = build_output_tables(hist,profile,cfg)
t_s = hist.t(:);
n_time = numel(t_s);
mission_id = repmat(string(cfg.mission_id),n_time,1);
phase = strings(n_time,1);
i_A_cm2 = zeros(n_time,1);
P_cathode = zeros(n_time,1);
P_anode = zeros(n_time,1);
for k = 1:n_time
    phase(k) = string(profile.flight_phase_fn(t_s(k)));
    i_A_cm2(k) = profile.i_current_A_cm2_fn(t_s(k));
    P_cathode(k) = profile.P_cathode_Pa_fn(t_s(k));
    P_anode(k) = profile.P_anode_Pa_fn(t_s(k));
end

V_mean = mean(hist.V,2);
V_min = min(hist.V,[],2);
V_max = max(hist.V,[],2);
T_mean = mean(hist.T_mea,2);
T_max = max(hist.T_mea,[],2);

stack_table = table( ...
    mission_id,t_s,phase,i_A_cm2, ...
    P_cathode,P_anode, ...
    repmat(cfg.T_air_in_K,n_time,1), ...
    repmat(cfg.T_hyd_in_K,n_time,1), ...
    repmat(cfg.RH_cathode,n_time,1), ...
    repmat(cfg.RH_anode,n_time,1), ...
    repmat(cfg.stoich_air,n_time,1), ...
    repmat(cfg.stoich_hyd,n_time,1), ...
    repmat(cfg.Q_coolant_L_min,n_time,1), ...
    metric_series(hist,'V_stack_V'), ...
    metric_series(hist,'I_cell_A'), ...
    metric_series(hist,'I_system_A'), ...
    metric_series(hist,'P_stack_W'), ...
    metric_series(hist,'power_pump'), ...
    metric_series(hist,'power_ac'), ...
    metric_series(hist,'Outpower_net'), ...
    V_mean,V_min,V_max,metric_series(hist,'CV_V'),T_mean,T_max, ...
    boundary_series(hist,'air','target_inlet_mass_flow_kg_s'), ...
    boundary_series(hist,'air','actual_inlet_mass_flow_kg_s'), ...
    boundary_series(hist,'air','target_excess_ratio'), ...
    boundary_series(hist,'air','actual_excess_ratio'), ...
    boundary_series(hist,'air','outlet_pressure_Pa'), ...
    boundary_series(hist,'hyd','target_inlet_mass_flow_kg_s'), ...
    boundary_series(hist,'hyd','actual_inlet_mass_flow_kg_s'), ...
    boundary_series(hist,'hyd','target_excess_ratio'), ...
    boundary_series(hist,'hyd','actual_excess_ratio'), ...
    boundary_series(hist,'hyd','outlet_pressure_Pa'), ...
    'VariableNames',{ ...
    'mission_id','t_s','flight_phase','i_current_A_cm2', ...
    'P_inlet_air_Pa','P_inlet_h2_Pa','T_inlet_air_K','T_inlet_h2_K', ...
    'RH_in_air_frac','RH_in_h2_frac','stoich_air_target','stoich_h2_target', ...
    'Q_coolant_L_min','V_stack_V','I_cell_A','I_system_A','P_stack_W', ...
    'P_coolant_pump_W','P_compressor_W','P_net_W', ...
    'V_cell_mean_V','V_cell_min_V','V_cell_max_V','CV_V_pct', ...
    'T_mea_mean_K','T_mea_max_K', ...
    'm_air_target_kg_s','m_air_actual_kg_s','stoich_air_boundary_target', ...
    'stoich_air_boundary_actual','P_outlet_air_Pa', ...
    'm_h2_target_kg_s','m_h2_actual_kg_s','stoich_h2_boundary_target', ...
    'stoich_h2_boundary_actual','P_outlet_h2_Pa'});

ccl = hist.ccl;
n_ccl_cell = numel(ccl.cell_ids);
n_ccl_row = n_time*n_ccl_cell;
mission_id_ccl = repelem(mission_id,n_ccl_cell,1);
t_s_ccl = repelem(t_s,n_ccl_cell,1);
phase_ccl = repelem(phase,n_ccl_cell,1);
cell_id = repmat(ccl.cell_ids(:),n_time,1);
i_A_cm2_ccl = repelem(i_A_cm2,n_ccl_cell,1);
ccl_table = table( ...
    mission_id_ccl,t_s_ccl,phase_ccl,cell_id,i_A_cm2_ccl, ...
    time_cell_long(hist.V(:,ccl.cell_ids),n_time,n_ccl_cell,'hist.V'), ...
    time_cell_long(ccl.V_ccl_rhe_V,n_time,n_ccl_cell,'V_ccl_rhe_V'), ...
    time_cell_long(ccl.eta_ohm_V,n_time,n_ccl_cell,'eta_ohm_V'), ...
    time_cell_long(ccl.eta_a_V,n_time,n_ccl_cell,'eta_a_V'), ...
    time_cell_long(ccl.eta_c_V,n_time,n_ccl_cell,'eta_c_V'), ...
    time_cell_long(ccl.E_thermo_V,n_time,n_ccl_cell,'E_thermo_V'), ...
    time_cell_long(ccl.V_ccl_identity_residual_V,n_time,n_ccl_cell, ...
        'V_ccl_identity_residual_V'), ...
    time_cell_long(ccl.T_ccl_K,n_time,n_ccl_cell,'T_ccl_K'), ...
    time_cell_long(ccl.RH_ccl_frac,n_time,n_ccl_cell,'RH_ccl_frac'), ...
    time_cell_long(ccl.RH_ccl_unclipped_frac,n_time,n_ccl_cell, ...
        'RH_ccl_unclipped_frac'), ...
    time_cell_long(ccl.pO2_ccl_Pa,n_time,n_ccl_cell,'pO2_ccl_Pa'), ...
    time_cell_long(ccl.pH2_acl_Pa,n_time,n_ccl_cell,'pH2_acl_Pa'), ...
    time_cell_long(ccl.C_O2_ccl_mol_m3,n_time,n_ccl_cell, ...
        'C_O2_ccl_mol_m3'), ...
    time_cell_long(ccl.C_H2_acl_mol_m3,n_time,n_ccl_cell, ...
        'C_H2_acl_mol_m3'), ...
    time_cell_long(ccl.lambda_ccl,n_time,n_ccl_cell,'lambda_ccl'), ...
    time_cell_long(ccl.s_ccl,n_time,n_ccl_cell,'s_ccl'), ...
    time_cell_long(ccl.ECSA_factor_cell,n_time,n_ccl_cell, ...
        'ECSA_factor_cell'), ...
    'VariableNames',{ ...
    'mission_id','t_s','flight_phase','cell_id','i_current_A_cm2', ...
    'V_cell_V','V_ccl_rhe_V','eta_ohm_V','eta_a_V','eta_c_V', ...
    'E_thermo_V','V_ccl_identity_residual_V','T_ccl_K', ...
    'RH_ccl_frac','RH_ccl_unclipped_frac','pO2_ccl_Pa','pH2_acl_Pa', ...
    'C_O2_ccl_mol_m3','C_H2_acl_mol_m3','lambda_ccl','s_ccl', ...
    'ECSA_factor_cell'});
if height(ccl_table) ~= n_ccl_row
    error('PemfcAviation:CCLLongTableSizeMismatch', ...
        'CCL long table row count is inconsistent with time and cell counts.');
end
end

function values = time_cell_long(values,n_time,n_cell,label)
if ~isequal(size(values),[n_time,n_cell])
    error('PemfcAviation:CCLHistorySizeMismatch', ...
        '%s must have size %d-by-%d; received %d-by-%d.', ...
        label,n_time,n_cell,size(values,1),size(values,2));
end
values = reshape(values.',[],1);
end

function values = metric_series(hist,name)
values = arrayfun(@(x) x.(name),hist.metrics(:));
values = values(:);
end

function values = boundary_series(hist,side,name)
items = hist.boundary.(side);
values = arrayfun(@(x) x.(name),items(:));
values = values(:);
end

function summary = build_summary(stack_table,ccl_table,state,cfg,elapsed_s)
summary = struct();
summary.mission_id = cfg.mission_id;
summary.coupling_point_mission = cfg.coupling_point_mission;
summary.cycle_repeat_mode = cfg.cycle_repeat_mode;
summary.is_BOL = cfg.is_BOL;
summary.degradation_enabled = cfg.degradation_enabled;
ecsa = state.elec.ECSA_factor_cell(:);
summary.ECSA_factor_mean = mean(ecsa);
summary.ECSA_factor_min = min(ecsa);
summary.ECSA_factor_max = max(ecsa);
summary.CV_ECSA = std(ecsa,1) / mean(ecsa);
summary.CV_ECSA_pct = 100 * summary.CV_ECSA;
summary.ccl_cell_ids = cfg.ccl_cell_ids;
summary.n_ccl_cells = numel(cfg.ccl_cell_ids);
summary.n_ccl_rows = height(ccl_table);
summary.elapsed_s = elapsed_s;
summary.t_end_s = stack_table.t_s(end);
summary.dt_s = cfg.dt_s;
summary.n_time = height(stack_table);
summary.gross_energy_kWh = integrate_power_kWh( ...
    stack_table.t_s,stack_table.P_stack_W);
summary.net_energy_kWh = integrate_power_kWh( ...
    stack_table.t_s,stack_table.P_net_W);
summary.min_cell_voltage_V = min(stack_table.V_cell_min_V);
summary.max_CV_V_pct = max(stack_table.CV_V_pct);
summary.max_abs_V_ccl_identity_residual_V = ...
    max(abs(ccl_table.V_ccl_identity_residual_V));
summary.min_pO2_ccl_Pa = min(ccl_table.pO2_ccl_Pa);
summary.min_pH2_acl_Pa = min(ccl_table.pH2_acl_Pa);
end

function energy_kWh = integrate_power_kWh(t_s,power_W)
if numel(t_s) < 2
    energy_kWh = 0;
else
    energy_kWh = trapz(t_s,power_W)/3.6e6;
end
end

function validate_outputs(hist,stack_table,ccl_table,state,cfg)
if abs(hist.t(end)-cfg.t_end_s) > 100*eps(max(cfg.t_end_s,1))
    error('PemfcAviation:FinalTimeMismatch','Final time does not equal cfg.t_end_s.');
end
if ~isequal(hist.ccl.cell_ids(:).',cfg.ccl_cell_ids)
    error('PemfcAviation:CCLCellMismatch','CCL history cell selection is inconsistent.');
end
expected_ccl_rows = height(stack_table)*numel(cfg.ccl_cell_ids);
if height(ccl_table) ~= expected_ccl_rows
    error('PemfcAviation:CCLRowCountMismatch', ...
        'Expected %d CCL rows but received %d.', ...
        expected_ccl_rows,height(ccl_table));
end
expected_cell_id = repmat(cfg.ccl_cell_ids(:),height(stack_table),1);
if ~isequal(ccl_table.cell_id,expected_cell_id)
    error('PemfcAviation:CCLLongTableOrderMismatch', ...
        'CCL long table must contain every configured cell at every time point.');
end
if ~isequal(state.elec.ECSA_factor_cell(:),cfg.ECSA_factor_cell)
    error('PemfcAviation:ECSAFactorStateMismatch', ...
        'Final state ECSA factors do not match the configured cell order.');
end
expected_hist_ecsa = repmat( ...
    cfg.ECSA_factor_cell(cfg.ccl_cell_ids).',height(stack_table),1);
if ~isequal(hist.ccl.ECSA_factor_cell,expected_hist_ecsa)
    error('PemfcAviation:ECSAFactorHistoryMismatch', ...
        'CCL history ECSA factors do not match the configured cell order.');
end
expected_table_ecsa = reshape(expected_hist_ecsa.',[],1);
if ~isequal(ccl_table.ECSA_factor_cell,expected_table_ecsa)
    error('PemfcAviation:ECSAFactorTableMismatch', ...
        'CCL table ECSA factors do not match the configured cell order.');
end
numeric_columns=ccl_table.Properties.VariableNames(6:end);
if strcmp(cfg.performance_model,'potential_field')
    assert(strcmp(state.execution_path,'stage1'),'PemfcAviation:Route','New model did not run through stage1.');
    assert(all(isnan(ccl_table.V_ccl_identity_residual_V)),'PemfcAviation:Identity','Old identity is not applicable.');
    numeric_columns=setdiff(numeric_columns,{'V_ccl_identity_residual_V'},'stable');
    expected_layers=repmat(reshape(cfg.health.cathode_area_retention(cfg.ccl_cell_ids,:), ...
        1,numel(cfg.ccl_cell_ids),[]),height(stack_table),1,1);
    assert(isequal(hist.ccl.cathode_area_retention_layers,expected_layers), ...
        'PemfcAviation:LayerHealth','Health changed within a flight or layers were lost.');
end
numeric_ccl = ccl_table{:,numeric_columns};
if ~isreal(numeric_ccl) || any(~isfinite(numeric_ccl),'all')
    error('PemfcAviation:InvalidCCLData','CCL output contains nonreal/nonfinite data.');
end
if any(ccl_table.RH_ccl_frac < 0 | ccl_table.RH_ccl_frac > 1)
    error('PemfcAviation:InvalidCCLRH','CCL relative humidity is outside [0,1].');
end
if any(ccl_table.pO2_ccl_Pa <= 0) || any(ccl_table.pH2_acl_Pa <= 0)
    error('PemfcAviation:InvalidCCLPartialPressure', ...
        'CCL/ACL partial pressure must remain positive.');
end
if max(abs(ccl_table.V_ccl_identity_residual_V)) > 1e-10
    error('PemfcAviation:CCLPotentialIdentityMismatch', ...
        'V_ccl reconstruction identity residual exceeds tolerance.');
end
if any(~isfinite(stack_table.P_stack_W)) || any(~isfinite(stack_table.P_net_W))
    error('PemfcAviation:InvalidPowerData','Power output contains nonfinite data.');
end
end

function paths = save_outputs(cfg,state,hist,stack_table,ccl_table,summary)
paths = struct('mat','','stack_csv','','ccl_csv','');
if ~cfg.save_results
    return;
end
if ~exist(cfg.output_dir,'dir')
    mkdir(cfg.output_dir);
end
stamp = char(datetime('now','Format','yyyyMMdd_HHmmss'));
base = sprintf('%s_%ds_dt_%s_%s',cfg.output_prefix, ...
    round(cfg.t_end_s),dt_label(cfg.dt_s),stamp);
paths.mat = fullfile(cfg.output_dir,[base '.mat']);
paths.stack_csv = fullfile(cfg.output_dir,[base '_stack.csv']);
paths.ccl_csv = fullfile(cfg.output_dir,[base '_ccl_cells.csv']);

if cfg.save_full_history
    save(paths.mat,'cfg','state','hist','stack_table','ccl_table','summary','-v7.3');
else
    save(paths.mat,'cfg','state','stack_table','ccl_table','summary','-v7.3');
end
writetable(stack_table,paths.stack_csv);
writetable(ccl_table,paths.ccl_csv);
end

function label = dt_label(dt)
label = strrep(sprintf('%.6g',dt),'.','p');
label = strrep(label,'-','m');
end

function factor = normalize_ecsa_factor(value,n_cell)
% 该上限是首版接口防护，不对CCL反馈做静默裁剪。
max_factor = 2.0;
if isempty(value)
    factor = ones(n_cell,1);
elseif isnumeric(value) && isscalar(value)
    factor = repmat(value,n_cell,1);
elseif isnumeric(value) && isvector(value) && numel(value) == n_cell
    factor = value(:);
else
    error('PemfcAviation:InvalidECSAFactor', ...
        'cfg.ECSA_factor_cell must be numeric scalar or contain %d values.', ...
        n_cell);
end
if ~isreal(factor) || any(~isfinite(factor)) || any(factor <= 0) ...
        || any(factor > max_factor)
    error('PemfcAviation:InvalidECSAFactor', ...
        ['ECSA factors must be real, finite, positive, and no greater ', ...
        'than %.6g. Zero ECSA is a coupling termination condition.'], ...
        max_factor);
end
end
