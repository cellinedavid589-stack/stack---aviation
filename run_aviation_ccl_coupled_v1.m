function result = run_aviation_ccl_coupled_v1(cfg)
%RUN_AVIATION_CCL_COUPLED_V1 Mission-level aviation/CCL weak coupling.
%
% Default production sequence:
%   aviation at mission 0 -> CCL 1:10 -> aviation at mission 10 -> ...
%   -> CCL 31:40 -> final aviation at mission 40.
%
% Every aviation call is independently initialized by
% run_pemfc_transient_aviation_profile_v1. Complete CCL states persist across
% missions; absolute initial-layer GSA retention feeds the next profile.
% cfg is an optional experiment struct (durations s, coolant L/min at its
% compatibility boundary); observation selects output times/cells only.
% Returns run_dir, v2 run_manifest and checkpoint. Owns peripheral I/O and
% parallel-pool setup. Invalid ports/v1 restarts or solver failures throw.

if nargin < 1 || isempty(cfg)
    cfg = struct();
end
user_cfg = cfg;
this_dir = fileparts(mfilename('fullpath'));
if ~isempty(this_dir)
    addpath(this_dir,fullfile(this_dir,'pemfc_potential'), ...
        fullfile(this_dir,'thermal_shared_mean3'),fullfile(this_dir,'thermal_reference_stage3'), ...
        fullfile(this_dir,'thermal_reduction_stage4'),'-begin');
end
cfg = normalize_config(cfg,this_dir);
[context,cfg,run_manifest,checkpoint] = initialize_or_resume( ...
    cfg,user_cfg,this_dir);

while true
    switch checkpoint.last_completed_stage
        case 'initialized'
            [checkpoint,~] = perform_aviation_stage( ...
                context,cfg,checkpoint,false);
        case 'aviation_complete'
            checkpoint = perform_ccl_stage(context,cfg,checkpoint);
        case 'ccl_batch_complete'
            is_final = checkpoint.completed_degradation_missions ...
                >= cfg.total_degradation_missions;
            [checkpoint,~] = perform_aviation_stage( ...
                context,cfg,checkpoint,is_final);
        case 'final_aviation_complete'
            checkpoint = finalize_run(context,cfg,checkpoint);
        case 'complete'
            run_summary = load_run_summary(context.run_dir);
            break;
        otherwise
            error('AviationCCLCoupling:InvalidStateMachineStage', ...
                'Unsupported checkpoint stage: %s.', ...
                checkpoint.last_completed_stage);
    end
end

result = struct();
result.run_dir = context.run_dir;
result.run_manifest = run_manifest;
result.checkpoint = checkpoint;
result.coupling_history = read_coupling_history(context);
result.run_summary = run_summary;
end

function cfg = normalize_config(cfg,this_dir)
default_condition=aviation_ccl_operating_condition_v1('normal_temp_normal_pressure');
defaults = struct( ...
    'total_degradation_missions',40, ...
    'coupling_interval_missions',10, ...
    'ccl_checkpoint_interval_missions',1, ...
    'n_cell',350, ...
    'aviation_t_end_s',1200, ...
    'aviation_dt_s',1, ...
    'aviation_progress_interval_s',10, ...
    'aviation_save_full_network_state',false, ...
    'ccl_param_overrides',struct(), ...
    'n_workers',[], ...
    'single_stack_coolant_L_min',default_condition.Q_coolant_L_min, ...
    'observation',struct(), ...
    'operating_condition_id','normal_temp_normal_pressure', ...
    'output_root',fullfile(this_dir,'coupled_runs'), ...
    'run_id','', ...
    'resume_run_dir','');
if ~isstruct(cfg) || ~isscalar(cfg)
    error('AviationCCLCoupling:InvalidConfig', ...
        'cfg must be a scalar struct.');
end
names = fieldnames(cfg);
for i = 1:numel(names)
    if ~isfield(defaults,names{i})
        error('AviationCCLCoupling:UnknownConfig', ...
            'Unknown cfg field: %s.',names{i});
    end
    defaults.(names{i}) = cfg.(names{i});
end
cfg = defaults;

integer_fields = {'total_degradation_missions', ...
    'coupling_interval_missions','ccl_checkpoint_interval_missions', ...
    'n_cell'};
for i = 1:numel(integer_fields)
    value = cfg.(integer_fields{i});
    if ~(isnumeric(value) && isscalar(value) && isfinite(value) ...
            && value == round(value) && value >= 1)
        error('AviationCCLCoupling:InvalidConfig', ...
            '%s must be a positive integer.',integer_fields{i});
    end
end
if cfg.n_cell < 3
    error('AviationCCLCoupling:InvalidConfig', ...
        'The aviation solver requires at least three cells.');
end
if cfg.coupling_interval_missions > cfg.total_degradation_missions
    error('AviationCCLCoupling:InvalidConfig', ...
        'coupling_interval_missions cannot exceed the total mission count.');
end
if cfg.ccl_checkpoint_interval_missions ~= 1
    error('AviationCCLCoupling:InvalidConfig', ...
        'The first coupled version requires a CCL checkpoint every mission.');
end
validateattributes(cfg.aviation_t_end_s,{'numeric'}, ...
    {'scalar','real','finite','positive'});
validateattributes(cfg.aviation_dt_s,{'numeric'}, ...
    {'scalar','real','finite','positive'});
validateattributes(cfg.aviation_progress_interval_s,{'numeric'}, ...
    {'scalar','real','finite','nonnegative'});
validateattributes(cfg.single_stack_coolant_L_min,{'numeric'},{'scalar','real','finite','positive'});
n_step = round(cfg.aviation_t_end_s/cfg.aviation_dt_s);
if abs(n_step*cfg.aviation_dt_s-cfg.aviation_t_end_s) ...
        > time_tolerance(cfg.aviation_t_end_s)
    error('AviationCCLCoupling:InvalidTimeGrid', ...
        'aviation_t_end_s must be an integer multiple of aviation_dt_s.');
end
[cfg.observation,~]=ccl_life_observation_options(cfg.observation, ...
    (0:n_step).'*cfg.aviation_dt_s,1:cfg.n_cell);
if ~isstruct(cfg.ccl_param_overrides) ...
        || ~isscalar(cfg.ccl_param_overrides)
    error('AviationCCLCoupling:InvalidConfig', ...
        'ccl_param_overrides must be a scalar struct.');
end
if ~isempty(cfg.n_workers)
    validateattributes(cfg.n_workers,{'numeric'}, ...
        {'scalar','real','finite','integer','positive'});
end
cfg.aviation_save_full_network_state = logical( ...
    cfg.aviation_save_full_network_state);
if ~(ischar(cfg.operating_condition_id) ...
        && isrow(cfg.operating_condition_id) ...
        || isstring(cfg.operating_condition_id) ...
        && isscalar(cfg.operating_condition_id))
    error('AviationCCLCoupling:InvalidConfig', ...
        'operating_condition_id must be scalar text.');
end
cfg.operating_condition_id = lower(strtrim( ...
    char(string(cfg.operating_condition_id))));
aviation_ccl_operating_condition_v1(cfg.operating_condition_id);
cfg.output_root = char(string(cfg.output_root));
cfg.run_id = char(string(cfg.run_id));
cfg.resume_run_dir = char(string(cfg.resume_run_dir));
if isempty(cfg.output_root)
    error('AviationCCLCoupling:InvalidConfig', ...
        'output_root must not be empty.');
end
if isempty(cfg.run_id) && isempty(cfg.resume_run_dir)
    cfg.run_id = sprintf('%s_%s',cfg.operating_condition_id, ...
        char(datetime('now','Format','yyyyMMdd_HHmmss_SSS')));
end
if ~isempty(cfg.run_id) ...
        && isempty(regexp(cfg.run_id,'^[A-Za-z0-9_-]+$','once'))
    error('AviationCCLCoupling:InvalidRunId', ...
        'run_id may contain only letters, numbers, underscore, and hyphen.');
end
end

function [context,cfg,manifest,checkpoint] = initialize_or_resume( ...
    cfg,user_cfg,this_dir)
if isempty(cfg.resume_run_dir)
    params = build_ccl_params(cfg);
    context = create_run_context(cfg);
    manifest = build_run_manifest(cfg,params,this_dir);
    atomic_save_value(fullfile(context.run_dir,'run_manifest.mat'), ...
        'run_manifest',manifest,@(x) validate_manifest(x,cfg.run_id));
    checkpoint = initial_checkpoint(cfg,manifest.ccl_params_hash,params);
    save_global_checkpoint(context,checkpoint,cfg);
    atomic_write_table(context.history_file,empty_coupling_history());
else
    context = existing_run_context(cfg.resume_run_dir);
    manifest_file = fullfile(context.run_dir,'run_manifest.mat');
    checkpoint_file = fullfile(context.run_dir,'checkpoint_latest.mat');
    if ~isfile(manifest_file) || ~isfile(checkpoint_file)
        error('AviationCCLCoupling:MissingResumeFiles', ...
            'The resume directory lacks run_manifest.mat or checkpoint_latest.mat.');
    end
    loaded_manifest = load(manifest_file,'run_manifest');
    loaded_checkpoint = load(checkpoint_file,'checkpoint');
    if ~isfield(loaded_manifest,'run_manifest') ...
            || ~isfield(loaded_checkpoint,'checkpoint')
        error('AviationCCLCoupling:InvalidResumeFiles', ...
            'Resume MAT files do not contain the required variables.');
    end
    manifest = loaded_manifest.run_manifest;
    validate_manifest(manifest,manifest.run_id);
    validate_resume_overrides(user_cfg,manifest.config);
    saved_cfg = manifest.config;
    saved_cfg.resume_run_dir = context.run_dir;
    if isfield(user_cfg,'n_workers')
        saved_cfg.n_workers = user_cfg.n_workers;
    end
    cfg = normalize_config(saved_cfg,this_dir);
    validate_checkpoint(loaded_checkpoint.checkpoint,cfg, ...
        manifest.ccl_params_hash);
    if ~strcmpi(hash_value(manifest.ccl_params), ...
            manifest.ccl_params_hash)
        error('AviationCCLCoupling:ManifestParamsHashMismatch', ...
            'The CCL params stored in run_manifest.mat fail their hash.');
    end
    checkpoint = loaded_checkpoint.checkpoint;
end
context.params = manifest.ccl_params;
context.params_hash = manifest.ccl_params_hash;
context.operating_condition = manifest.operating_condition;
context.operating_condition_hash = manifest.operating_condition_hash;
end

function params = build_ccl_params(cfg)
overrides = cfg.ccl_param_overrides;
if isfield(overrides,'boundary') && isfield(overrides.boundary,'mode') ...
        && ~strcmp(ccl_life_normalize_boundary_mode( ...
        overrides.boundary.mode),'H2Air')
    error('AviationCCLCoupling:InvalidCCLOverrides', ...
        'Coupled aviation degradation requires boundary.mode = H2Air.');
end
if isfield(overrides,'aviation')
    reject_conflicting_override(overrides.aviation,'n_missions', ...
        cfg.total_degradation_missions);
    reject_conflicting_override(overrides.aviation,'expected_duration_s', ...
        cfg.aviation_t_end_s);
    reject_conflicting_override(overrides.aviation,'expected_sample_dt_s', ...
        cfg.aviation_dt_s);
    reject_conflicting_override(overrides.aviation, ...
        'checkpoint_every_missions', ...
        cfg.ccl_checkpoint_interval_missions);
    if isfield(overrides.aviation,'repeat_mode') ...
            && ~strcmp(overrides.aviation.repeat_mode, ...
            'direct_end_to_start_concatenation')
        error('AviationCCLCoupling:InvalidCCLOverrides', ...
            'The first version requires direct end-to-start mission repetition.');
    end
else
    overrides.aviation = struct();
end
if ~isfield(overrides,'boundary')
    overrides.boundary = struct();
end
overrides.boundary.mode = 'H2Air';
overrides.aviation.n_missions = cfg.total_degradation_missions;
overrides.aviation.expected_duration_s = cfg.aviation_t_end_s;
overrides.aviation.expected_sample_dt_s = cfg.aviation_dt_s;
overrides.aviation.checkpoint_every_missions = ...
    cfg.ccl_checkpoint_interval_missions;
overrides.aviation.repeat_mode = 'direct_end_to_start_concatenation';
overrides.aviation.active = true;
params = ccl_life_default_params(overrides);
end

function reject_conflicting_override(s,name,expected)
if isfield(s,name) && ~isequaln(s.(name),expected)
    error('AviationCCLCoupling:InvalidCCLOverrides', ...
        'ccl_param_overrides.aviation.%s conflicts with coupled cfg.',name);
end
end

function context = create_run_context(cfg)
if ~exist(cfg.output_root,'dir')
    mkdir(cfg.output_root);
end
run_dir = fullfile(cfg.output_root,['aviation_ccl_' cfg.run_id]);
if exist(run_dir,'dir')
    error('AviationCCLCoupling:RunDirectoryExists', ...
        'Run directory already exists: %s.',run_dir);
end
mkdir(run_dir);
context = existing_run_context(run_dir);
points = coupling_points(cfg);
for i = 1:numel(points)
    mkdir(coupling_point_dir(context,points(i)));
end
end

function context = existing_run_context(run_dir)
if ~exist(run_dir,'dir')
    error('AviationCCLCoupling:MissingRunDirectory', ...
        'Run directory does not exist: %s.',run_dir);
end
context = struct();
context.run_dir = char(run_dir);
context.coupling_points_dir = fullfile(run_dir,'coupling_points');
context.batch_summaries_dir = fullfile(run_dir,'batch_summaries');
context.logs_dir = fullfile(run_dir,'logs');
context.history_file = fullfile(run_dir,'coupling_history.csv');
mkdir_if_missing(context.coupling_points_dir);
mkdir_if_missing(context.batch_summaries_dir);
mkdir_if_missing(context.logs_dir);
end

function manifest = build_run_manifest(cfg,params,this_dir)
operating_condition = aviation_ccl_operating_condition_v1( ...
    cfg.operating_condition_id);
operating_condition.Q_coolant_L_min=cfg.single_stack_coolant_L_min;
manifest = struct();
manifest.schema_version = 'aviation_ccl_coupled_run_v2';
manifest.run_id = cfg.run_id;
manifest.created_at = timestamp_now();
manifest.config = cfg;
manifest.config.resume_run_dir = '';
manifest.coupling_points = coupling_points(cfg);
manifest.ccl_params = params;
manifest.ccl_params_hash = hash_value(params);
manifest.operating_condition = operating_condition;
manifest.operating_condition_hash = hash_value(operating_condition);
manifest.source_manifest=ccl_coupling_source_manifest(this_dir);
manifest.performance_model='potential_field'; manifest.flow_topology='single_stack';
manifest.actual_single_stack_coolant_L_min=cfg.single_stack_coolant_L_min;
manifest.coolant_note='Actual single-stack flow; catalog default or explicit single_stack_coolant_L_min override.';
manifest.source_directory = '.';
manifest.source_directory_name = string(get_last_path_component(this_dir));
manifest.ecsa_semantics = 'absolute_GSA_over_mission0_GSA0';
manifest.aviation_initialization = ...
    'operating_condition_initial_state_reinitialized_at_every_coupling_point';
manifest.cycle_repeat_mode = 'direct_end_to_start_concatenation';
end

function points = coupling_points(cfg)
points = 0:cfg.coupling_interval_missions: ...
    cfg.total_degradation_missions;
if isempty(points) || points(end) ~= cfg.total_degradation_missions
    points(end+1) = cfg.total_degradation_missions;
end
end

function aviation_cfg = apply_operating_condition(aviation_cfg,condition)
fields = operating_condition_solver_fields();
for i = 1:numel(fields)
    aviation_cfg.(fields{i}) = condition.(fields{i});
end
end

function fields = operating_condition_solver_fields()
fields = {'Q_coolant_L_min','T_air_in_K','T_hyd_in_K', ...
    'T_coolant_in_K','T_initial_K','RH_cathode','RH_anode', ...
    'stoich_air','stoich_hyd','P_anode_initial_Pa', ...
    'P_cathode_initial_Pa','P_anode_cruise_Pa', ...
    'P_cathode_cruise_Pa'};
end

function checkpoint = initial_checkpoint(cfg,params_hash,params)
checkpoint = struct();
checkpoint.schema_version = 'aviation_ccl_coupled_checkpoint_v2';
checkpoint.run_id = cfg.run_id;
checkpoint.status = 'initialized';
checkpoint.last_completed_stage = 'initialized';
checkpoint.batch_index = 0;
checkpoint.completed_degradation_missions = 0;
initial=ccl_life_initialize(params);
checkpoint.current_health=ccl_life_health(repmat({initial},cfg.n_cell,1),params,1:cfg.n_cell,0);
[~,g,~,~,num]=pemfc_potential_parameters();
if isempty(num.x_c_m), edges=linspace(0,g.L_c_m,num.N_c+1); else, edges=num.x_c_m; end
ccl_coupling_layer_map(edges,params.geometry);
checkpoint.current_ECSA_factor_cell = checkpoint.current_health.ECSA_factor_cell;
checkpoint.latest_aviation_exchange_file = '';
checkpoint.latest_ccl_feedback_file = '';
checkpoint.latest_ccl_state_checkpoint_file = '';
checkpoint.current_forcing_hash = '';
checkpoint.ccl_params_hash = params_hash;
checkpoint.next_action = 'run_aviation';
checkpoint.updated_at = timestamp_now();
end

function [checkpoint,exchange] = perform_aviation_stage( ...
    context,cfg,checkpoint,is_final)
mission = checkpoint.completed_degradation_missions;
if is_final && mission ~= cfg.total_degradation_missions
    error('AviationCCLCoupling:InvalidFinalAviationMission', ...
        'Final aviation may run only at the total degradation mission.');
end
ecsa = checkpoint.current_ECSA_factor_cell;
point_dir = coupling_point_dir(context,mission);
mkdir_if_missing(point_dir);
exchange_file = fullfile(point_dir, ...
    sprintf('aviation_exchange_at_mission_%04d.mat',mission));
aviation_cfg = struct( ...
    't_end_s',cfg.aviation_t_end_s, ...
    'dt_s',cfg.aviation_dt_s, ...
    'n_cell',cfg.n_cell, ...
    'ccl_cell_ids',1:cfg.n_cell, ...
    'ECSA_factor_cell',ecsa, ...
    'health',checkpoint.current_health, ...
    'performance_model','potential_field','thermal_model','shared_mean3', ...
    'flow_topology','single_stack','inlet_mode','unified_composition', ...
    'coupling',struct('mode','voltage_fixed_point','voltage_tol_V',.001,'relaxation',1,'max_outer_iter',20), ...
    'coupling_point_mission',mission, ...
    'mission_id',sprintf('aviation_coupled_mission_%04d',mission), ...
    'output_prefix',sprintf('aviation_coupled_mission_%04d',mission), ...
    'save_results',false, ...
    'save_full_history',true, ...
    'save_full_network_state',cfg.aviation_save_full_network_state, ...
    'progress_interval_s',cfg.aviation_progress_interval_s);
aviation_cfg = apply_operating_condition( ...
    aviation_cfg,context.operating_condition);
aviation_cfg.Q_coolant_L_min=cfg.single_stack_coolant_L_min;
if isfile(exchange_file)
    % Recover the narrow window after a verified exchange was saved but
    % before the global aviation_complete checkpoint was promoted.
    loaded = load(exchange_file,'aviation_exchange');
    if ~isfield(loaded,'aviation_exchange')
        error('AviationCCLCoupling:InvalidSavedExchange', ...
            'Existing coupling-point MAT lacks aviation_exchange.');
    end
    exchange = loaded.aviation_exchange;
    forcing_hash = hash_forcing(exchange);
    validate_exchange(exchange,cfg,checkpoint.run_id,mission,forcing_hash, ...
        context.operating_condition_hash);
    assert_vector_matches(exchange.health_in.cathode_area_retention,checkpoint.current_health.cathode_area_retention, ...
        'AviationCCLCoupling:SavedLayerHealth','Saved forcing uses different layer health.');
    assert_vector_matches(exchange.ECSA_factor_cell_in,ecsa, ...
        'AviationCCLCoupling:SavedExchangeECSAMismatch', ...
        'Existing aviation exchange does not use the checkpoint ECSA.');
else
    log_file = fullfile(context.logs_dir, ...
        sprintf('aviation_mission_%04d.log',mission));
    diary(log_file);
    diary_cleanup = onCleanup(@() diary('off'));
    aviation_result = run_pemfc_transient_aviation_profile_v1(aviation_cfg);
    diary('off');
    exchange = build_aviation_exchange(aviation_result,cfg, ...
        checkpoint.run_id,mission,checkpoint.latest_ccl_feedback_file, ...
        context.operating_condition_hash);
    forcing_hash = hash_forcing(exchange);
    exchange.meta.forcing_hash = forcing_hash;
    validate_exchange(exchange,cfg,checkpoint.run_id,mission,forcing_hash, ...
        context.operating_condition_hash);
    validator = @(value) validate_exchange( ...
        value,cfg,checkpoint.run_id,mission,forcing_hash, ...
        context.operating_condition_hash);
    atomic_save_value(exchange_file,'aviation_exchange',exchange,validator);
end
atomic_write_table(fullfile(point_dir,'aviation_summary.csv'), ...
    aviation_summary_table(checkpoint.run_id,exchange));

if is_final
    stage = 'final_aviation_complete';
    next_action = 'finalize_summary';
else
    stage = 'aviation_complete';
    next_action = 'run_ccl_batch';
end
checkpoint.status = stage;
checkpoint.last_completed_stage = stage;
checkpoint.latest_aviation_exchange_file = ...
    relative_run_path(exchange_file,context.run_dir);
checkpoint.current_forcing_hash = forcing_hash;
checkpoint.next_action = next_action;
checkpoint.updated_at = timestamp_now();
record_aviation_history(context,checkpoint,exchange,is_final);
save_global_checkpoint(context,checkpoint,cfg);
end

function exchange = build_aviation_exchange( ...
    result,cfg,run_id,mission,source_ecsa_feedback_file,condition_hash)
ccl = result.hist.ccl;
exchange = struct();
exchange.meta = struct();
exchange.meta.schema_version = 'aviation_ccl_exchange_v2';
exchange.meta.run_id = run_id;
exchange.meta.operating_condition_id = cfg.operating_condition_id;
exchange.meta.operating_condition_hash = condition_hash;
exchange.meta.coupling_point_mission = mission;
exchange.meta.coupling_interval_missions = ...
    cfg.coupling_interval_missions;
exchange.meta.total_degradation_missions = ...
    cfg.total_degradation_missions;
exchange.meta.cycle_repeat_mode = ...
    'direct_end_to_start_concatenation';
exchange.meta.created_at = timestamp_now();
exchange.meta.performance_model=result.config.performance_model;
exchange.meta.execution_path=result.state.execution_path;
exchange.meta.thermal_model=result.config.thermal_model;
exchange.meta.potential_reference='RHE_pH0';
exchange.meta.interpolation='voltage_substep_left_linear_environment_outer_right';
exchange.meta.layer_order='membrane_to_gas';
exchange.meta.actual_single_stack_coolant_L_min=result.config.Q_coolant_L_min;
exchange.meta.source_ecsa_feedback_file = source_ecsa_feedback_file;
exchange.meta.n_cell = cfg.n_cell;
exchange.meta.n_time = round(cfg.aviation_t_end_s/cfg.aviation_dt_s)+1;
exchange.meta.dt_s = cfg.aviation_dt_s;
exchange.meta.units = struct( ...
    't_s','s','V_ccl_rhe_V','V_vs_RHE','T_ccl_K','K', ...
    'RH_ccl_frac','fraction','pO2_ccl_Pa','Pa', ...
    'pH2_acl_Pa','Pa','i_current_A_cm2','A_cm2', ...
    'V_cell_V','V','eta_ohm_V','V','eta_a_V','V', ...
    'eta_c_V','V','E_thermo_V','V','lambda_ccl','dimensionless', ...
    's_ccl','fraction','RH_ccl_unclipped_frac','dimensionless', ...
    'V_ccl_identity_residual_V','V', ...
    'ECSA_factor_cell_in','BOL_fraction');
exchange.cell_ids = ccl.cell_ids(:).';
exchange.t_s = result.hist.t(:);
exchange.flight_phase = result.stack_table.flight_phase;
exchange.i_current_A_cm2 = result.stack_table.i_current_A_cm2;
exchange.U_c_layers_RHE_V=ccl.U_c_layers_RHE_V;
exchange.ccl_layer_edges_m=result.config.health.ccl_layer_edges_m;
exchange.health_in=result.config.health;
exchange.model_parameters=result.state.stage1.params;
exchange.numerics=result.state.stage1.numerics;
exchange.source_manifest=ccl_coupling_source_manifest(fileparts(mfilename('fullpath')));
exchange.j_A_m2=1e4*exchange.i_current_A_cm2;
exchange.meta.units.U_c_layers_RHE_V='V_vs_RHE';
exchange.meta.units.ccl_layer_edges_m='m'; exchange.meta.units.j_A_m2='A_m2';
exchange.V_ccl_rhe_V = ccl.V_ccl_rhe_V;
exchange.T_ccl_K = ccl.T_ccl_K;
exchange.RH_ccl_frac = ccl.RH_ccl_frac;
exchange.pO2_ccl_Pa = ccl.pO2_ccl_Pa;
exchange.pH2_acl_Pa = ccl.pH2_acl_Pa;
exchange.V_cell_V = result.hist.V(:,ccl.cell_ids);
exchange.eta_ohm_V = ccl.eta_ohm_V;
exchange.eta_a_V = ccl.eta_a_V;
exchange.eta_c_V = ccl.eta_c_V;
exchange.E_thermo_V = ccl.E_thermo_V;
exchange.lambda_ccl = ccl.lambda_ccl;
exchange.s_ccl = ccl.s_ccl;
exchange.RH_ccl_unclipped_frac = ccl.RH_ccl_unclipped_frac;
exchange.V_ccl_identity_residual_V = ...
    ccl.V_ccl_identity_residual_V;
exchange.stack_table = result.stack_table;
exchange.summary = result.summary;
exchange.ECSA_factor_cell_in = result.config.ECSA_factor_cell;
end

function validate_exchange(exchange,cfg,run_id,mission,expected_hash,expected_condition_hash)
exchange=ccl_coupling_validate_exchange(exchange);
assert(strcmp(exchange.meta.run_id,run_id)&&exchange.meta.coupling_point_mission==mission && ...
    strcmp(exchange.meta.operating_condition_hash,expected_condition_hash) && ...
    strcmp(exchange.meta.execution_path,'stage1') && numel(exchange.cell_ids)==cfg.n_cell, ...
    'AviationCCLCoupling:ExchangeIdentity','Wrong run/mission/path/cell identity.');
expected=(0:round(cfg.aviation_t_end_s/cfg.aviation_dt_s)).'*cfg.aviation_dt_s;
assert(isequal(size(exchange.t_s),size(expected)) && ...
    max(abs(exchange.t_s-expected))<=time_tolerance(cfg.aviation_t_end_s), ...
    'AviationCCLCoupling:ExchangeTime','Unexpected profile time grid.');
assert(strcmpi(ccl_coupling_hash_exchange(exchange),expected_hash), ...
    'AviationCCLCoupling:ExchangeHashMismatch','Forcing content hash mismatch.');
end

function checkpoint = perform_ccl_stage(context,cfg,checkpoint)
start_mission = checkpoint.completed_degradation_missions+1;
n_this_batch = min(cfg.coupling_interval_missions, ...
    cfg.total_degradation_missions ...
    - checkpoint.completed_degradation_missions);
end_mission = start_mission+n_this_batch-1;
batch_index = checkpoint.batch_index+1;
exchange_file = resolve_run_path( ...
    checkpoint.latest_aviation_exchange_file,context.run_dir);
loaded = load(exchange_file,'aviation_exchange');
if ~isfield(loaded,'aviation_exchange')
    error('AviationCCLCoupling:MissingAviationExchange', ...
        'Saved aviation exchange variable is missing.');
end
exchange = loaded.aviation_exchange;
validate_exchange(exchange,cfg,checkpoint.run_id, ...
    checkpoint.completed_degradation_missions, ...
    checkpoint.current_forcing_hash,context.operating_condition_hash);

states_before = load_prior_ccl_states(context,checkpoint,cfg);
point_dir = coupling_point_dir(context,end_mission);
mkdir_if_missing(point_dir);
request = struct( ...
    'run_id',checkpoint.run_id, ...
    'batch_index',batch_index, ...
    'start_mission',start_mission, ...
    'end_mission',end_mission, ...
    'n_missions_in_batch',n_this_batch, ...
    'checkpoint_interval_missions', ...
        cfg.ccl_checkpoint_interval_missions, ...
    'checkpoint_dir',point_dir, ...
    'forcing_hash',checkpoint.current_forcing_hash);
request.observation=cfg.observation;
request.observation_dir=fullfile(context.run_dir,'observations');
ensure_parallel_pool(cfg);
log_file = fullfile(context.logs_dir,sprintf( ...
    'ccl_missions_%04d_%04d.log',start_mission,end_mission));
diary(log_file);
diary_cleanup = onCleanup(@() diary('off'));
[states_after,feedback,batch_diagnostics] = ...
    ccl_life_run_coupled_batch( ...
    exchange,states_before,context.params,request);
diary('off');

final_state_file = batch_diagnostics.final_checkpoint_file;
final_state_relative = relative_run_path(final_state_file,context.run_dir);
feedback.meta.source_aviation_exchange_file = ...
    checkpoint.latest_aviation_exchange_file;
feedback.ccl_state_checkpoint_file = final_state_relative;
feedback.ccl_state_checkpoint_hash = ...
    batch_diagnostics.final_state_hash;
validate_feedback(feedback,exchange,request);
feedback_file = fullfile(point_dir,sprintf( ...
    'ccl_feedback_after_mission_%04d.mat',end_mission));
feedback_validator = @(value) validate_feedback(value,exchange,request);
atomic_save_value(feedback_file,'ccl_feedback',feedback,feedback_validator);
mission_csv = fullfile(context.batch_summaries_dir,sprintf( ...
    'ccl_missions_%04d_%04d.csv',start_mission,end_mission));
atomic_write_table(mission_csv,batch_diagnostics.mission_summary);
diagnostics_file = fullfile(context.batch_summaries_dir,sprintf( ...
    'ccl_batch_diagnostics_%04d_%04d.mat',start_mission,end_mission));
diagnostics_validator = @(value) validate_batch_diagnostics( ...
    value,request,cfg.n_cell);
atomic_save_value(diagnostics_file,'batch_diagnostics', ...
    batch_diagnostics,diagnostics_validator);

% The feedback is already absolute GSA/GSA0. Replace, never multiply.
checkpoint.current_health=feedback.health_after;
checkpoint.current_ECSA_factor_cell = ...
    feedback.ECSA_factor_cell_after(:);
checkpoint.completed_degradation_missions = end_mission;
checkpoint.batch_index = batch_index;
checkpoint.status = 'ccl_batch_complete';
checkpoint.last_completed_stage = 'ccl_batch_complete';
checkpoint.latest_ccl_feedback_file = ...
    relative_run_path(feedback_file,context.run_dir);
checkpoint.latest_ccl_state_checkpoint_file = final_state_relative;
checkpoint.next_action = 'run_aviation';
checkpoint.updated_at = timestamp_now();
record_ccl_history(context,cfg,checkpoint,feedback, ...
    batch_diagnostics,start_mission-1);
save_global_checkpoint(context,checkpoint,cfg);

% Keep the returned state live only through validation; the checkpoint is
% the restart authority between batches.
if numel(states_after) ~= cfg.n_cell
    error('AviationCCLCoupling:InvalidReturnedStateCount', ...
        'CCL batch did not return one state per cell.');
end
end

function states = load_prior_ccl_states(context,checkpoint,cfg)
if checkpoint.completed_degradation_missions == 0
    states = [];
    return;
end
path = resolve_run_path( ...
    checkpoint.latest_ccl_state_checkpoint_file,context.run_dir);
loaded = load(path,'ccl_checkpoint');
if ~isfield(loaded,'ccl_checkpoint')
    error('AviationCCLCoupling:InvalidPriorCCLCheckpoint', ...
        'Prior CCL checkpoint variable is missing.');
end
ccl_checkpoint = loaded.ccl_checkpoint;
required = {'schema_version','run_id','completed_mission','cell_ids', ...
    'ccl_states','state_hash','params_hash'};
assert_required_fields(ccl_checkpoint,required,'prior ccl_checkpoint');
valid = strcmp(ccl_checkpoint.schema_version,'ccl_coupled_state_v2') ...
    && strcmp(ccl_checkpoint.run_id,checkpoint.run_id) ...
    && ccl_checkpoint.completed_mission ...
        == checkpoint.completed_degradation_missions ...
    && isequal(ccl_checkpoint.cell_ids(:).',1:cfg.n_cell) ...
    && numel(ccl_checkpoint.ccl_states) == cfg.n_cell ...
    && strcmpi(ccl_checkpoint.params_hash,context.params_hash) ...
    && strcmpi(ccl_checkpoint.state_hash, ...
        hash_value(ccl_checkpoint.ccl_states));
if ~valid
    error('AviationCCLCoupling:InvalidPriorCCLCheckpoint', ...
        'Prior CCL state checkpoint fails schema, mission, dimensions, or hash.');
end
states = ccl_checkpoint.ccl_states;
end

function validate_feedback(feedback,exchange,request)
required = {'meta','cell_ids','ECSA_factor_cell_before', ...
    'ECSA_factor_cell_after','delta_ECSA_batch','cell_summary', ...
    'mission_summary','ccl_state_checkpoint_file', ...
    'ccl_state_checkpoint_hash'};
assert_required_fields(feedback,required,'ccl_feedback');
assert_required_fields(feedback.meta,{'schema_version','run_id', ...
    'batch_index','start_mission','end_mission', ...
    'n_missions_in_batch','forcing_hash'},'ccl_feedback.meta');
n_cell = numel(exchange.cell_ids);
after_health=pemfc_stage1_health(feedback.health_after,n_cell,exchange.ccl_layer_edges_m);
assert_vector_matches(feedback.health_before.cathode_area_retention,exchange.health_in.cathode_area_retention, ...
    'AviationCCLCoupling:FeedbackLayerBefore','Feedback input health differs.');
assert_vector_matches(after_health.ECSA_factor_cell,feedback.ECSA_factor_cell_after, ...
    'AviationCCLCoupling:FeedbackLayerAfter','Layer and total reports disagree.');
valid_meta = strcmp(feedback.meta.schema_version, ...
    'ccl_coupled_feedback_v2') ...
    && strcmp(feedback.meta.run_id,request.run_id) ...
    && feedback.meta.batch_index == request.batch_index ...
    && feedback.meta.start_mission == request.start_mission ...
    && feedback.meta.end_mission == request.end_mission ...
    && feedback.meta.n_missions_in_batch == request.n_missions_in_batch ...
    && strcmpi(feedback.meta.forcing_hash,request.forcing_hash) ...
    && isfield(feedback.meta,'source_aviation_exchange_file');
if ~valid_meta || ~isequal(feedback.cell_ids(:).',exchange.cell_ids) ...
        || numel(feedback.ECSA_factor_cell_after) ~= n_cell
    error('AviationCCLCoupling:InvalidCCLFeedback', ...
        'CCL feedback metadata or cell dimensions are invalid.');
end
assert_vector_matches(feedback.ECSA_factor_cell_before, ...
    exchange.ECSA_factor_cell_in, ...
    'AviationCCLCoupling:FeedbackBeforeMismatch', ...
    'CCL feedback before-vector does not match the aviation ECSA input.');
after = feedback.ECSA_factor_cell_after(:);
if ~isreal(after) || any(~isfinite(after)) || any(after <= 0) ...
        || any(after > ecsa_upper_limit())
    error('AviationCCLCoupling:InvalidCCLFeedbackECSA', ...
        'CCL feedback contains invalid absolute ECSA retention.');
end
assert_vector_matches(feedback.delta_ECSA_batch, ...
    after-feedback.ECSA_factor_cell_before(:), ...
    'AviationCCLCoupling:FeedbackDeltaMismatch', ...
    'delta_ECSA_batch is inconsistent with before and after vectors.');
if ~istable(feedback.cell_summary) ...
        || height(feedback.cell_summary) ~= n_cell ...
        || ~istable(feedback.mission_summary) ...
        || height(feedback.mission_summary) ~= request.n_missions_in_batch ...
        || feedback.mission_summary.mission(1) ~= request.start_mission ...
        || feedback.mission_summary.mission(end) ~= request.end_mission
    error('AviationCCLCoupling:InvalidCCLFeedbackSummary', ...
        'CCL cell or mission summary dimensions are invalid.');
end
end

function validate_batch_diagnostics(value,request,n_cell)
required = {'schema_version','run_id','batch_index','start_mission', ...
    'end_mission','forcing_hash','final_state_hash', ...
    'final_checkpoint_file','mission_summary','cell_summary'};
assert_required_fields(value,required,'batch_diagnostics');
valid = strcmp(value.schema_version, ...
    'ccl_coupled_batch_diagnostics_v2') ...
    && strcmp(value.run_id,request.run_id) ...
    && value.batch_index == request.batch_index ...
    && value.start_mission == request.start_mission ...
    && value.end_mission == request.end_mission ...
    && strcmpi(value.forcing_hash,request.forcing_hash) ...
    && istable(value.mission_summary) ...
    && height(value.mission_summary) == request.n_missions_in_batch ...
    && istable(value.cell_summary) ...
    && height(value.cell_summary) == n_cell;
if ~valid
    error('AviationCCLCoupling:InvalidBatchDiagnostics', ...
        'Saved CCL batch diagnostics are inconsistent with the request.');
end
end

function ensure_parallel_pool(cfg)
if ~license('test','Distrib_Computing_Toolbox')
    error('AviationCCLCoupling:ParallelToolboxRequired', ...
        'Parallel Computing Toolbox is required for the CCL batch.');
end
pool = gcp('nocreate');
if isempty(pool)
    if isempty(cfg.n_workers)
        parpool('local');
    else
        parpool('local',cfg.n_workers);
    end
elseif ~isempty(cfg.n_workers) && pool.NumWorkers ~= cfg.n_workers
    warning('AviationCCLCoupling:ExistingPoolSize', ...
        ['Reusing the existing %d-worker pool; cfg requested %d. ', ...
        'The pool is not restarted between batches.'], ...
        pool.NumWorkers,cfg.n_workers);
end
end

function checkpoint = finalize_run(context,cfg,checkpoint)
history = read_coupling_history(context);
final_exchange_file = resolve_run_path( ...
    checkpoint.latest_aviation_exchange_file,context.run_dir);
loaded = load(final_exchange_file,'aviation_exchange');
if ~isfield(loaded,'aviation_exchange')
    error('AviationCCLCoupling:MissingFinalExchange', ...
        'Final aviation exchange is missing.');
end
exchange = loaded.aviation_exchange;
validate_exchange(exchange,cfg,checkpoint.run_id, ...
    cfg.total_degradation_missions,checkpoint.current_forcing_hash, ...
    context.operating_condition_hash);
assert(isfield(checkpoint,'current_health'),'AviationCCLCoupling:OldCheckpoint','Layer checkpoint required.');
h=pemfc_stage1_health(checkpoint.current_health,cfg.n_cell,checkpoint.current_health.ccl_layer_edges_m);
assert_vector_matches(h.ECSA_factor_cell,checkpoint.current_ECSA_factor_cell, ...
    'AviationCCLCoupling:CheckpointHealth','Checkpoint health reports disagree.');
ecsa = checkpoint.current_ECSA_factor_cell(:);
summary = struct();
summary.schema_version = 'aviation_ccl_coupled_summary_v2';
summary.run_id = checkpoint.run_id;
summary.operating_condition_id = cfg.operating_condition_id;
summary.operating_condition_hash = context.operating_condition_hash;
summary.completed_degradation_missions = ...
    checkpoint.completed_degradation_missions;
summary.n_aviation_coupling_points = height(history);
summary.n_ccl_batches = checkpoint.batch_index;
summary.mean_ECSA = mean(ecsa);
summary.min_ECSA = min(ecsa);
summary.max_ECSA = max(ecsa);
summary.CV_ECSA = std(ecsa,1)/mean(ecsa);
summary.final_gross_energy_kWh = exchange.summary.gross_energy_kWh;
summary.final_net_energy_kWh = exchange.summary.net_energy_kWh;
summary.final_min_cell_voltage_V = exchange.summary.min_cell_voltage_V;
summary.final_max_CV_V_pct = exchange.summary.max_CV_V_pct;
summary.final_aviation_exchange_file = ...
    checkpoint.latest_aviation_exchange_file;
summary.created_at = timestamp_now();
validator = @(value) validate_run_summary(value,cfg,checkpoint.run_id, ...
    context.operating_condition_hash);
atomic_save_value(fullfile(context.run_dir,'run_summary.mat'), ...
    'run_summary',summary,validator);
atomic_write_table(fullfile(context.run_dir,'run_summary.csv'), ...
    run_summary_table(summary));

checkpoint.status = 'complete';
checkpoint.last_completed_stage = 'complete';
checkpoint.next_action = 'none';
checkpoint.updated_at = timestamp_now();
record_final_history_complete(context,cfg);
save_global_checkpoint(context,checkpoint,cfg);
end

function validate_run_summary(summary,cfg,run_id,expected_condition_hash)
required = {'schema_version','run_id','operating_condition_id', ...
    'operating_condition_hash','completed_degradation_missions', ...
    'n_aviation_coupling_points','n_ccl_batches','mean_ECSA', ...
    'min_ECSA','max_ECSA','CV_ECSA','final_aviation_exchange_file'};
assert_required_fields(summary,required,'run_summary');
if ~strcmp(summary.schema_version,'aviation_ccl_coupled_summary_v2') ...
        || ~strcmp(summary.run_id,run_id) ...
        || ~strcmp(summary.operating_condition_id, ...
        cfg.operating_condition_id) ...
        || ~strcmpi(summary.operating_condition_hash, ...
        expected_condition_hash) ...
        || summary.completed_degradation_missions ...
        ~= cfg.total_degradation_missions ...
        || summary.n_aviation_coupling_points ...
        ~= numel(coupling_points(cfg)) ...
        || summary.n_ccl_batches ...
        ~= ceil(cfg.total_degradation_missions ...
        /cfg.coupling_interval_missions)
    error('AviationCCLCoupling:InvalidRunSummary', ...
        'Final run summary is inconsistent with the configured run.');
end
end

function summary = load_run_summary(run_dir)
path = fullfile(run_dir,'run_summary.mat');
if ~isfile(path)
    error('AviationCCLCoupling:MissingRunSummary', ...
        'Complete checkpoint exists but run_summary.mat is missing.');
end
loaded = load(path,'run_summary');
summary = loaded.run_summary;
end

function save_global_checkpoint(context,checkpoint,cfg)
validator = @(value) validate_checkpoint( ...
    value,cfg,checkpoint.ccl_params_hash);
atomic_save_value(fullfile(context.run_dir,'checkpoint_latest.mat'), ...
    'checkpoint',checkpoint,validator);
end

function validate_checkpoint(checkpoint,cfg,params_hash)
required = {'schema_version','run_id','status','last_completed_stage', ...
    'batch_index','completed_degradation_missions', ...
    'current_ECSA_factor_cell','latest_aviation_exchange_file', ...
    'latest_ccl_feedback_file','latest_ccl_state_checkpoint_file', ...
    'current_forcing_hash','ccl_params_hash','next_action','updated_at'};
assert_required_fields(checkpoint,required,'checkpoint');
stages = {'initialized','aviation_complete','ccl_batch_complete', ...
    'final_aviation_complete','complete'};
assert(isfield(checkpoint,'current_health'),'AviationCCLCoupling:OldCheckpoint','Layer checkpoint required.');
h=pemfc_stage1_health(checkpoint.current_health,cfg.n_cell,checkpoint.current_health.ccl_layer_edges_m);
assert(isequal(h.cell_ids,(1:cfg.n_cell).'),'AviationCCLCoupling:CheckpointCells','Health IDs differ.');
assert_vector_matches(h.ECSA_factor_cell,checkpoint.current_ECSA_factor_cell, ...
    'AviationCCLCoupling:CheckpointHealth','Checkpoint health reports disagree.');
ecsa = checkpoint.current_ECSA_factor_cell(:);
valid = strcmp(checkpoint.schema_version, ...
    'aviation_ccl_coupled_checkpoint_v2') ...
    && strcmp(checkpoint.run_id,cfg.run_id) ...
    && ismember(checkpoint.last_completed_stage,stages) ...
    && strcmp(checkpoint.status,checkpoint.last_completed_stage) ...
    && checkpoint.batch_index >= 0 ...
    && checkpoint.batch_index == round(checkpoint.batch_index) ...
    && checkpoint.completed_degradation_missions >= 0 ...
    && checkpoint.completed_degradation_missions ...
        <= cfg.total_degradation_missions ...
    && numel(ecsa) == cfg.n_cell && isreal(ecsa) ...
    && all(isfinite(ecsa)) && all(ecsa > 0) ...
    && all(ecsa <= ecsa_upper_limit()) ...
    && strcmpi(checkpoint.ccl_params_hash,params_hash);
if ~valid
    error('AviationCCLCoupling:InvalidGlobalCheckpoint', ...
        'Global checkpoint schema, state, dimensions, or hashes are invalid.');
end
if ismember(checkpoint.last_completed_stage, ...
        {'final_aviation_complete','complete'}) ...
        && checkpoint.completed_degradation_missions ...
        ~= cfg.total_degradation_missions
    error('AviationCCLCoupling:InvalidGlobalCheckpoint', ...
        'Final stages require all degradation missions to be complete.');
end
switch checkpoint.last_completed_stage
    case 'initialized'
        stage_valid = checkpoint.batch_index == 0 ...
            && checkpoint.completed_degradation_missions == 0;
    case 'aviation_complete'
        stage_valid = checkpoint.completed_degradation_missions ...
            < cfg.total_degradation_missions ...
            && ~isempty(checkpoint.latest_aviation_exchange_file) ...
            && ~isempty(checkpoint.current_forcing_hash);
    case 'ccl_batch_complete'
        stage_valid = checkpoint.batch_index >= 1 ...
            && checkpoint.completed_degradation_missions >= 1 ...
            && ~isempty(checkpoint.latest_ccl_state_checkpoint_file) ...
            && ~isempty(checkpoint.latest_ccl_feedback_file);
    case {'final_aviation_complete','complete'}
        stage_valid = ~isempty(checkpoint.latest_aviation_exchange_file) ...
            && ~isempty(checkpoint.current_forcing_hash);
end
if ~stage_valid
    error('AviationCCLCoupling:InvalidGlobalCheckpointStage', ...
        'Global checkpoint fields are inconsistent with its state-machine stage.');
end
end

function validate_manifest(manifest,run_id)
required = {'schema_version','run_id','config','coupling_points', ...
    'ccl_params','ccl_params_hash','ecsa_semantics', ...
    'operating_condition','operating_condition_hash', ...
    'aviation_initialization','cycle_repeat_mode'};
assert_required_fields(manifest,required,'run_manifest');
assert_required_fields(manifest.config,{'operating_condition_id'}, ...
    'run_manifest.config');
validate_operating_condition_snapshot(manifest.operating_condition, ...
    manifest.operating_condition_hash, ...
    manifest.config.operating_condition_id);
if ~strcmp(manifest.schema_version,'aviation_ccl_coupled_run_v2') ...
        || ~strcmp(manifest.run_id,run_id) ...
        || ~strcmpi(hash_value(manifest.ccl_params), ...
        manifest.ccl_params_hash) ...
        || ~strcmp(manifest.ecsa_semantics, ...
        'absolute_GSA_over_mission0_GSA0') ...
        || ~strcmp(manifest.cycle_repeat_mode, ...
        'direct_end_to_start_concatenation')
    error('AviationCCLCoupling:InvalidManifest', ...
        'run_manifest schema or coupled semantics are invalid.');
end
end

function validate_operating_condition_snapshot(condition,condition_hash, ...
    condition_id)
if ~isstruct(condition) || ~isscalar(condition)
    error('AviationCCLCoupling:InvalidOperatingCondition', ...
        'The operating-condition snapshot must be a scalar struct.');
end
required = [{'schema_version','case_id','temperature_level', ...
    'pressure_level'},operating_condition_solver_fields()];
assert_required_fields(condition,required,'run_manifest.operating_condition');
if ~strcmp(condition.schema_version, ...
        'aviation_ccl_operating_condition_v1') ...
        || ~strcmp(condition.case_id,condition_id) ...
        || ~strcmpi(hash_value(condition),condition_hash)
    error('AviationCCLCoupling:InvalidOperatingCondition', ...
        'The operating-condition identity or content hash is invalid.');
end
numeric_fields = operating_condition_solver_fields();
for i = 1:numel(numeric_fields)
    value = condition.(numeric_fields{i});
    if ~(isnumeric(value) && isscalar(value) && isreal(value) ...
            && isfinite(value) && value > 0)
        error('AviationCCLCoupling:InvalidOperatingCondition', ...
            'Operating-condition field %s must be positive and finite.', ...
            numeric_fields{i});
    end
end
if condition.RH_cathode > 1 || condition.RH_anode > 1 ...
        || abs((condition.P_anode_initial_Pa ...
        - condition.P_cathode_initial_Pa)-20e3) > 1e-9 ...
        || abs((condition.P_anode_cruise_Pa ...
        - condition.P_cathode_cruise_Pa)-20e3) > 1e-9 ...
        || abs((condition.P_anode_initial_Pa ...
        - condition.P_anode_cruise_Pa)-60e3) > 1e-9 ...
        || abs((condition.P_cathode_initial_Pa ...
        - condition.P_cathode_cruise_Pa)-60e3) > 1e-9
    error('AviationCCLCoupling:InvalidOperatingCondition', ...
        'Operating-condition humidity or pressure invariants are invalid.');
end
end

function validate_resume_overrides(user_cfg,saved_cfg)
names = fieldnames(user_cfg);
mutable = {'resume_run_dir','n_workers'};
for i = 1:numel(names)
    name = names{i};
    if ismember(name,mutable)
        continue;
    end
    if ~isfield(saved_cfg,name) || ~isequaln(user_cfg.(name),saved_cfg.(name))
        error('AviationCCLCoupling:ResumeConfigMismatch', ...
            'Resume cfg field %s differs from run_manifest.mat.',name);
    end
end
end

function record_aviation_history(context,checkpoint,exchange,is_final)
history = read_coupling_history(context);
mission = exchange.meta.coupling_point_mission;
if is_final
    batch_index = NaN;
else
    batch_index = checkpoint.batch_index+1;
end
row = coupling_history_row();
row.run_id = string(checkpoint.run_id);
row.coupling_point_mission = mission;
row.batch_index = batch_index;
row.aviation_elapsed_s = exchange.summary.elapsed_s;
row.mean_ECSA = exchange.summary.ECSA_factor_mean;
row.min_ECSA = exchange.summary.ECSA_factor_min;
row.max_ECSA = exchange.summary.ECSA_factor_max;
row.CV_ECSA_pct = exchange.summary.CV_ECSA_pct;
row.gross_energy_kWh = exchange.summary.gross_energy_kWh;
row.max_CV_V_pct = exchange.summary.max_CV_V_pct;
row.min_cell_voltage_V = exchange.summary.min_cell_voltage_V;
row.aviation_exchange_file = string( ...
    checkpoint.latest_aviation_exchange_file);
row.status = string(checkpoint.last_completed_stage);
history = upsert_history(history,row);
atomic_write_table(context.history_file,history);
end

function record_ccl_history(context,~,checkpoint,feedback,diagnostics, ...
    source_mission)
history = read_coupling_history(context);
match = history.coupling_point_mission == source_mission;
if nnz(match) ~= 1
    error('AviationCCLCoupling:MissingHistorySourcePoint', ...
        'Cannot associate the CCL batch with its aviation coupling point.');
end
history.ccl_batch_elapsed_s(match) = ...
    diagnostics.total_recorded_elapsed_s;
history.ccl_feedback_file(match) = string( ...
    checkpoint.latest_ccl_feedback_file);
history.ccl_checkpoint_file(match) = string( ...
    checkpoint.latest_ccl_state_checkpoint_file);
history.status(match) = "ccl_batch_complete";
history.batch_index(match) = feedback.meta.batch_index;
atomic_write_table(context.history_file,history);
end

function record_final_history_complete(context,cfg)
history = read_coupling_history(context);
match = history.coupling_point_mission ...
    == cfg.total_degradation_missions;
if nnz(match) == 1
    history.status(match) = "complete";
    atomic_write_table(context.history_file,history);
end
end

function history = read_coupling_history(context)
if ~isfile(context.history_file)
    history = empty_coupling_history();
else
    history = readtable(context.history_file,'TextType','string');
    expected = empty_coupling_history();
    if ~isequal(history.Properties.VariableNames, ...
            expected.Properties.VariableNames)
        error('AviationCCLCoupling:InvalidCouplingHistory', ...
            'coupling_history.csv has an unexpected schema.');
    end
end
end

function history = upsert_history(history,row)
match = history.coupling_point_mission == row.coupling_point_mission;
if any(match)
    old = history(match,:);
    if strlength(row.ccl_feedback_file) == 0
        row.ccl_batch_elapsed_s = old.ccl_batch_elapsed_s;
        row.ccl_feedback_file = old.ccl_feedback_file;
        row.ccl_checkpoint_file = old.ccl_checkpoint_file;
    end
    history(match,:) = row;
else
    history = [history;row];
end
history = sortrows(history,'coupling_point_mission');
end

function table_value = empty_coupling_history()
types = {'string','double','double','double','double','double', ...
    'double','double','double','double','double','double','string', ...
    'string','string','string'};
names = {'run_id','coupling_point_mission','batch_index', ...
    'aviation_elapsed_s','ccl_batch_elapsed_s','mean_ECSA', ...
    'min_ECSA','max_ECSA','CV_ECSA_pct','gross_energy_kWh', ...
    'max_CV_V_pct','min_cell_voltage_V','aviation_exchange_file', ...
    'ccl_feedback_file','ccl_checkpoint_file','status'};
table_value = table('Size',[0,numel(names)], ...
    'VariableTypes',types,'VariableNames',names);
end

function row = coupling_history_row()
template = empty_coupling_history();
row = table(string(missing),NaN,NaN,NaN,NaN,NaN,NaN,NaN, ...
    NaN,NaN,NaN,NaN,string(missing),string(missing), ...
    string(missing),string(missing), ...
    'VariableNames',template.Properties.VariableNames);
row.run_id = "";
row.aviation_exchange_file = "";
row.ccl_feedback_file = "";
row.ccl_checkpoint_file = "";
row.status = "";
end

function table_value = aviation_summary_table(run_id,exchange)
s = exchange.summary;
table_value = table(string(run_id), ...
    string(exchange.meta.operating_condition_id), ...
    exchange.meta.coupling_point_mission,s.is_BOL,s.elapsed_s, ...
    s.ECSA_factor_mean,s.ECSA_factor_min,s.ECSA_factor_max, ...
    s.CV_ECSA_pct,s.gross_energy_kWh,s.net_energy_kWh, ...
    s.min_cell_voltage_V,s.max_CV_V_pct, ...
    s.max_abs_V_ccl_identity_residual_V,s.min_pO2_ccl_Pa, ...
    s.min_pH2_acl_Pa, ...
    'VariableNames',{'run_id','operating_condition_id', ...
    'coupling_point_mission','is_BOL', ...
    'elapsed_s','mean_ECSA','min_ECSA','max_ECSA','CV_ECSA_pct', ...
    'gross_energy_kWh','net_energy_kWh','min_cell_voltage_V', ...
    'max_CV_V_pct','max_abs_V_ccl_identity_residual_V', ...
    'min_pO2_ccl_Pa','min_pH2_acl_Pa'});
end

function table_value = run_summary_table(s)
table_value = table(string(s.run_id),string(s.operating_condition_id), ...
    string(s.operating_condition_hash), ...
    s.completed_degradation_missions, ...
    s.n_aviation_coupling_points,s.n_ccl_batches,s.mean_ECSA, ...
    s.min_ECSA,s.max_ECSA,s.CV_ECSA,s.final_gross_energy_kWh, ...
    s.final_net_energy_kWh,s.final_min_cell_voltage_V, ...
    s.final_max_CV_V_pct,string(s.final_aviation_exchange_file), ...
    'VariableNames',{'run_id','operating_condition_id', ...
    'operating_condition_hash','completed_degradation_missions', ...
    'n_aviation_coupling_points','n_ccl_batches','mean_ECSA', ...
    'min_ECSA','max_ECSA','CV_ECSA','final_gross_energy_kWh', ...
    'final_net_energy_kWh','final_min_cell_voltage_V', ...
    'final_max_CV_V_pct','final_aviation_exchange_file'});
end

function atomic_write_table(path,table_value)
parent = fileparts(path);
mkdir_if_missing(parent);
temp_path = [tempname(parent) '.tmp.csv'];
cleanup = onCleanup(@() delete_if_file(temp_path));
writetable(table_value,temp_path);
if ~isfile(temp_path)
    error('AviationCCLCoupling:CSVWriteFailed', ...
        'Temporary CSV file was not created.');
end
if height(table_value) > 0
    verified = readtable(temp_path,'TextType','string');
    if height(verified) ~= height(table_value) ...
            || ~isequal(verified.Properties.VariableNames, ...
            table_value.Properties.VariableNames)
        error('AviationCCLCoupling:CSVVerificationFailed', ...
            'Temporary CSV file failed row-count or schema verification.');
    end
else
    file_info = dir(temp_path);
    if isempty(file_info) || file_info.bytes == 0
        error('AviationCCLCoupling:CSVVerificationFailed', ...
            'Temporary empty CSV file does not contain a schema header.');
    end
end
[ok,message] = movefile(temp_path,path,'f');
if ~ok
    error('AviationCCLCoupling:CSVPromotionFailed','%s',message);
end
end

function atomic_save_value(path,variable_name,value,validator)
parent = fileparts(path);
mkdir_if_missing(parent);
temp_path = [tempname(parent) '.tmp.mat'];
cleanup = onCleanup(@() delete_if_file(temp_path));
container = struct();
container.(variable_name) = value;
save(temp_path,'-struct','container','-v7.3');
loaded = load(temp_path,variable_name);
if ~isfield(loaded,variable_name)
    error('AviationCCLCoupling:MATVerificationFailed', ...
        'Temporary MAT file is missing %s.',variable_name);
end
validator(loaded.(variable_name));
[ok,message] = movefile(temp_path,path,'f');
if ~ok
    error('AviationCCLCoupling:MATPromotionFailed','%s',message);
end
end

function hash = hash_forcing(exchange)
hash=ccl_coupling_hash_exchange(exchange);
end

function hash = hash_value(value)
bytes = getByteStreamFromArray(value);
digest_engine = javaMethod('getInstance', ...
    'java.security.MessageDigest','SHA-256');
digest_engine.update(typecast(uint8(bytes),'int8'));
digest = typecast(digest_engine.digest(),'uint8');
hash = lower(reshape(dec2hex(digest,2).',1,[]));
end

function path = coupling_point_dir(context,mission)
path = fullfile(context.coupling_points_dir, ...
    sprintf('mission_%04d',mission));
end

function relative = relative_run_path(path,run_dir)
prefix = [char(run_dir) filesep];
if ~startsWith(char(path),prefix,'IgnoreCase',ispc)
    error('AviationCCLCoupling:PathOutsideRunDirectory', ...
        'Intermediate path is outside the coupled run directory.');
end
relative = char(path);
relative = relative(numel(prefix)+1:end);
relative = strrep(relative,'\','/');
end

function path = resolve_run_path(relative,run_dir)
if isempty(relative)
    error('AviationCCLCoupling:MissingRelativePath', ...
        'Checkpoint does not contain the required relative path.');
end
normalized = strrep(char(relative),'\','/');
parts = strsplit(normalized,'/');
if isempty(normalized) || any(strcmp(parts,'..')) ...
        || startsWith(normalized,'/') ...
        || ~isempty(regexp(normalized,'^[A-Za-z]:','once'))
    error('AviationCCLCoupling:UnsafeRelativePath', ...
        'Checkpoint path is not a safe run-relative path.');
end
relative = strrep(normalized,'/',filesep);
path = fullfile(run_dir,relative);
prefix = [char(run_dir) filesep];
if ~startsWith(path,prefix,'IgnoreCase',ispc)
    error('AviationCCLCoupling:UnsafeRelativePath', ...
        'Checkpoint relative path escapes the run directory.');
end
end

function assert_required_fields(value,names,label)
if ~isstruct(value) || ~isscalar(value)
    error('AviationCCLCoupling:InvalidStruct', ...
        '%s must be a scalar struct.',label);
end
for i = 1:numel(names)
    if ~isfield(value,names{i})
        error('AviationCCLCoupling:MissingField', ...
            '%s is missing field %s.',label,names{i});
    end
end
end

function assert_vector_matches(actual,expected,identifier,message)
actual = actual(:);
expected = expected(:);
if numel(actual) ~= numel(expected)
    error(identifier,'%s',message);
end
tol = 100*eps(max([abs(actual);abs(expected);1]));
if any(abs(actual-expected) > tol)
    error(identifier,'%s',message);
end
end

function mkdir_if_missing(path)
if ~exist(path,'dir')
    mkdir(path);
end
end

function delete_if_file(path)
if isfile(path)
    delete(path);
end
end

function name = get_last_path_component(path)
[~,name] = fileparts(path);
end

function value = ecsa_upper_limit()
value = 2.0;
end

function tol = time_tolerance(value)
tol = 100*eps(max(abs(value),1));
end

function value = timestamp_now()
value = char(datetime('now','TimeZone','UTC', ...
    'Format','yyyy-MM-dd''T''HH:mm:ss.SSSXXX'));
end
