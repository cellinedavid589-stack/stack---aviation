function [ccl_states_after,ccl_feedback,batch_diagnostics] = ...
    ccl_life_run_coupled_batch( ...
    aviation_exchange,ccl_states_before,params,batch_request)
%CCL_LIFE_RUN_COUPLED_BATCH Run one recoverable mission-level CCL batch.
%
% exchange: v2 complete profile, Nt x Nc x Nl local RHE potentials (V),
% membrane-to-gas order; states: Nc complete life structs or [] initially.
% params: SI life parameters; request: mission limits, hash and output paths.
% The caller owns the parallel pool. Order: mission -> common observation
% interval -> cell PARFOR -> unchanged time steps. Returns complete states,
% v2 layer feedback and diagnostics. Only mission ends are restart points.
% This peripheral runner owns snapshot/checkpoint I/O; failures propagate.

validate_batch_request(batch_request);
[aviation_exchange,forcing_hash] = validate_aviation_exchange( ...
    aviation_exchange,params,batch_request.forcing_hash);
params_hash = hash_value(params);
params_runtime = prepare_runtime_params(params,aviation_exchange);
cell_ids = aviation_exchange.cell_ids(:).';
n_cell = numel(cell_ids);

if ~exist(batch_request.checkpoint_dir,'dir')
    mkdir(batch_request.checkpoint_dir);
end
pool = gcp('nocreate');
if isempty(pool)
    error('CCLCoupling:ParallelPoolRequired', ...
        ['A parallel pool must be created by the coupled scheduler before ', ...
        'calling ccl_life_run_coupled_batch.']);
end

[states,current_mission,mission_summary,resumed] = ...
    initialize_or_resume_states(ccl_states_before,params_runtime, ...
    batch_request,cell_ids,forcing_hash,params_hash);
validate_stack_states(states,params_runtime,current_mission, ...
    aviation_exchange);
ecsa_before = aviation_exchange.ECSA_factor_cell_in;
if current_mission==batch_request.start_mission-1
    h0=ccl_life_health(states,params_runtime,cell_ids,current_mission);
    assert_vector_matches(h0.cathode_area_retention,aviation_exchange.health_in.cathode_area_retention, ...
        'CCLCoupling:LayerHealthBefore','Initial layer health disagrees with forcing.');
    assert_vector_matches(h0.initial_gsa_weights,aviation_exchange.health_in.initial_gsa_weights, ...
        'CCLCoupling:LayerBaselineBefore','Initial layer GSA weights disagree with forcing.');
end
if current_mission == batch_request.start_mission-1
    state_ecsa_before = state_metric_vector( ...
        states,params_runtime,'ECSA_retention');
    assert_vector_matches(state_ecsa_before,ecsa_before, ...
        'CCLCoupling:ECSABeforeMismatch', ...
        ['CCL absolute ECSA at the batch boundary must match ', ...
        'aviation_exchange.ECSA_factor_cell_in.']);
end

map=ccl_coupling_layer_map(aviation_exchange.ccl_layer_edges_m,params.geometry);
t_s=aviation_exchange.t_s;
forcing=cell(n_cell,1);
for i=1:n_cell
    forcing{i}=struct('t_s',t_s, ...
        'U_RHE_V',reshape(aviation_exchange.U_c_layers_RHE_V(:,i,map.performance_to_life),numel(t_s),params.geometry.N), ...
        'T_K',aviation_exchange.T_ccl_K(:,i),'RH',aviation_exchange.RH_ccl_frac(:,i), ...
        'pO2_Pa',aviation_exchange.pO2_ccl_Pa(:,i),'pH2_Pa',aviation_exchange.pH2_acl_Pa(:,i));
end
obs=struct(); if isfield(batch_request,'observation'), obs=batch_request.observation; end
[obs,observation_indices]=ccl_life_observation_options(obs,t_s,cell_ids);
obs_dir=fullfile(batch_request.checkpoint_dir,'observations');
if isfield(batch_request,'observation_dir'), obs_dir=batch_request.observation_dir; end
batch_timer = tic;
executed_missions = zeros(0,1);
cell_mission_diagnostics = cell(0,n_cell);

for mission = current_mission + 1:batch_request.end_mission
    mission_timer = tic;
    diagnostics_candidate = cell(n_cell,1);
    selected=obs.enabled && (isempty(obs.mission_selection)||ismember(mission,obs.mission_selection));
    indices=observation_indices; if ~selected, indices=[1;numel(t_s)]; end
    ctx=struct('run_id',batch_request.run_id,'batch_index',batch_request.batch_index, ...
        'attempt_id',char(java.util.UUID.randomUUID()),'mission_index',mission, ...
        'mission_start_life_time_s',(mission-1)*t_s(end), ...
        'end_mission',batch_request.end_mission,'mission_time_s',0,'sample_index',1);
    if selected
        snap=ccl_life_make_snapshot(states,params_runtime,aviation_exchange,ctx,obs);
        ccl_life_write_observation(obs_dir,snap);
    end
    for segment=1:numel(indices)-1
        steps=indices(segment):indices(segment+1)-1;
        states_candidate=cell(n_cell,1); part=cell(n_cell,1); states_current=states;
        parfor cell_index=1:n_cell
            [states_candidate{cell_index},part{cell_index}]=ccl_life_run_segment( ...
                states_current{cell_index},forcing{cell_index},steps,params_runtime,ctx);
        end
        expected=ctx.mission_start_life_time_s+t_s(indices(segment+1));
        validate_stack_states(states_candidate,params_runtime,mission,aviation_exchange,expected);
        states=states_candidate;
        for cell_index=1:n_cell
            diagnostics_candidate{cell_index}=merge_segment_diagnostics(diagnostics_candidate{cell_index},part{cell_index});
        end
        if selected
            ctx.mission_time_s=t_s(indices(segment+1)); ctx.sample_index=indices(segment+1);
            snap=ccl_life_make_snapshot(states,params_runtime,aviation_exchange,ctx,obs);
            ccl_life_write_observation(obs_dir,snap);
        end
    end
    mission_elapsed_s = toc(mission_timer);
    mission_row = build_mission_summary_row( ...
        mission,states,diagnostics_candidate,params_runtime, ...
        mission_elapsed_s);
    mission_summary = upsert_mission_row(mission_summary,mission_row);
    executed_missions(end+1,1) = mission; %#ok<AGROW>
    cell_mission_diagnostics(end+1,:) = diagnostics_candidate.'; %#ok<AGROW>

    ccl_checkpoint = build_ccl_checkpoint(states,mission,mission_summary, ...
        batch_request,cell_ids,forcing_hash,params_hash);
    mission_checkpoint_file = fullfile(batch_request.checkpoint_dir, ...
        sprintf('ccl_state_checkpoint_mission_%04d.mat',mission));
    atomic_save_ccl_checkpoint(mission_checkpoint_file,ccl_checkpoint, ...
        batch_request,cell_ids,forcing_hash,params_hash);
    atomic_save_ccl_checkpoint(fullfile(batch_request.checkpoint_dir, ...
        'ccl_checkpoint_latest.mat'),ccl_checkpoint,batch_request, ...
        cell_ids,forcing_hash,params_hash);
end

ccl_states_after = states;
final_mission = batch_request.end_mission;
validate_stack_states(ccl_states_after,params_runtime,final_mission, ...
    aviation_exchange);
final_metrics = collect_state_metrics(ccl_states_after,params_runtime);
if any(final_metrics.ECSA_retention <= 0)
    error('CCLCoupling:ZeroECSA', ...
        'At least one cell reached zero ECSA; coupled advancement stops.');
end
if any(final_metrics.ECSA_retention > ecsa_upper_limit())
    error('CCLCoupling:ECSAAboveInterfaceLimit', ...
        'CCL ECSA feedback exceeds the coupled interface upper limit.');
end

final_checkpoint_file = fullfile(batch_request.checkpoint_dir, ...
    sprintf('ccl_state_checkpoint_mission_%04d.mat',final_mission));
if ~isfile(final_checkpoint_file)
    % This path is used when the scheduler resumes after the final mission
    % checkpoint was committed but before the global checkpoint advanced.
    latest = load(fullfile(batch_request.checkpoint_dir, ...
        'ccl_checkpoint_latest.mat'),'ccl_checkpoint');
    validate_ccl_checkpoint(latest.ccl_checkpoint,batch_request, ...
        cell_ids,forcing_hash,params_hash);
    atomic_save_ccl_checkpoint(final_checkpoint_file, ...
        latest.ccl_checkpoint,batch_request,cell_ids,forcing_hash, ...
        params_hash);
end

ccl_feedback = build_feedback(ecsa_before,final_metrics,mission_summary, ...
    batch_request,cell_ids,forcing_hash);
ccl_feedback.health_before=aviation_exchange.health_in;
ccl_feedback.health_after=ccl_life_health(states,params_runtime,cell_ids,final_mission);
ccl_feedback.area_retention_layers_before=ccl_feedback.health_before.cathode_area_retention;
ccl_feedback.area_retention_layers_after=ccl_feedback.health_after.cathode_area_retention;
batch_diagnostics = struct();
batch_diagnostics.schema_version = 'ccl_coupled_batch_diagnostics_v2';
batch_diagnostics.run_id = batch_request.run_id;
batch_diagnostics.batch_index = batch_request.batch_index;
batch_diagnostics.start_mission = batch_request.start_mission;
batch_diagnostics.end_mission = batch_request.end_mission;
batch_diagnostics.resumed_from_checkpoint = resumed;
batch_diagnostics.executed_missions_this_call = executed_missions;
batch_diagnostics.elapsed_s_this_call = toc(batch_timer);
batch_diagnostics.total_recorded_elapsed_s = ...
    sum(mission_summary.elapsed_s);
batch_diagnostics.forcing_hash = forcing_hash;
batch_diagnostics.params_hash = params_hash;
batch_diagnostics.final_state_hash = hash_value(ccl_states_after);
batch_diagnostics.final_checkpoint_file = final_checkpoint_file;
batch_diagnostics.mission_summary = mission_summary;
batch_diagnostics.cell_summary = ccl_feedback.cell_summary;
batch_diagnostics.cell_mission_diagnostics_this_call = ...
    cell_mission_diagnostics;
batch_diagnostics.mass_balance_error_cell = ...
    final_metrics.mass_balance_error;
end

function validate_batch_request(request)
required = {'run_id','batch_index','start_mission','end_mission', ...
    'n_missions_in_batch','checkpoint_interval_missions', ...
    'checkpoint_dir','forcing_hash'};
assert_required_fields(request,required,'batch_request');
if ~isstruct(request) || ~isscalar(request)
    error('CCLCoupling:InvalidBatchRequest', ...
        'batch_request must be a scalar struct.');
end
request.run_id = char(string(request.run_id));
request.checkpoint_dir = char(string(request.checkpoint_dir));
request.forcing_hash = char(string(request.forcing_hash));
if isempty(request.run_id) || isempty(request.checkpoint_dir) ...
        || isempty(request.forcing_hash)
    error('CCLCoupling:InvalidBatchRequest', ...
        'run_id, checkpoint_dir, and forcing_hash must not be empty.');
end
integer_fields = {'batch_index','start_mission','end_mission', ...
    'n_missions_in_batch','checkpoint_interval_missions'};
for i = 1:numel(integer_fields)
    value = request.(integer_fields{i});
    if ~(isnumeric(value) && isscalar(value) && isfinite(value) ...
            && value == round(value) && value >= 1)
        error('CCLCoupling:InvalidBatchRequest', ...
            '%s must be a positive integer.',integer_fields{i});
    end
end
if request.end_mission-request.start_mission+1 ...
        ~= request.n_missions_in_batch
    error('CCLCoupling:InvalidMissionRange', ...
        'The batch mission range does not match n_missions_in_batch.');
end
if request.checkpoint_interval_missions ~= 1
    error('CCLCoupling:InvalidCheckpointInterval', ...
        'The first coupled version requires a checkpoint every mission.');
end
end

function [exchange,forcing_hash] = validate_aviation_exchange(exchange,params,expected_hash)
exchange=ccl_coupling_validate_exchange(exchange);
ccl_coupling_layer_map(exchange.ccl_layer_edges_m,params.geometry);
t=exchange.t_s;
assert(max(abs(diff(t)-params.aviation.expected_sample_dt_s))<=100*eps(max(t(end),1)) && ...
    abs(t(end)-params.aviation.expected_duration_s)<=100*eps(max(t(end),1)), ...
    'CCLCoupling:TimeGrid','Profile duration/sample grid differs from configured experiment.');
forcing_hash=ccl_coupling_hash_exchange(exchange);
assert(strcmpi(forcing_hash,expected_hash),'CCLCoupling:ForcingHash','Forcing content hash mismatch.');
end

function params_runtime = prepare_runtime_params(params,exchange)
if ~isstruct(params) || ~isscalar(params)
    error('CCLCoupling:InvalidParams','params must be a scalar struct.');
end
required = {'geometry','psd','initial','numerics','transport', ...
    'boundary','aviation'};
assert_required_fields(params,required,'params');
if ~strcmp(ccl_life_normalize_boundary_mode(params.boundary.mode),'H2Air')
    error('CCLCoupling:InvalidBoundaryMode', ...
        'Coupled aviation degradation requires boundary.mode = H2Air.');
end
params_runtime = params;
params_runtime.boundary.mode = 'H2Air';
params_runtime.aviation.active = true;
params_runtime.aviation.mission_duration_s = exchange.t_s(end);
params_runtime.output.print_progress = false;
params_runtime.output.print_run_messages = false;
params_runtime.output.ui_update_every_steps = 0;
params_runtime.output.ui_update_every_substeps = 0;
end

function [states,current_mission,mission_summary,resumed] = ...
    initialize_or_resume_states(states_before,params,request,cell_ids, ...
    forcing_hash,params_hash)
latest_file = fullfile(request.checkpoint_dir,'ccl_checkpoint_latest.mat');
resumed = false;
mission_summary = empty_mission_summary();
if isfile(latest_file)
    loaded = load(latest_file,'ccl_checkpoint');
    if ~isfield(loaded,'ccl_checkpoint')
        error('CCLCoupling:InvalidCheckpoint', ...
            'ccl_checkpoint_latest.mat does not contain ccl_checkpoint.');
    end
    validate_ccl_checkpoint(loaded.ccl_checkpoint,request,cell_ids, ...
        forcing_hash,params_hash);
    states = loaded.ccl_checkpoint.ccl_states;
    current_mission = loaded.ccl_checkpoint.completed_mission;
    mission_summary = loaded.ccl_checkpoint.mission_summary;
    resumed = true;
    return;
end

states = normalize_state_container(states_before,numel(cell_ids));
if isempty(states)
    if request.start_mission ~= 1
        error('CCLCoupling:MissingPriorState', ...
            'Only the first degradation batch may initialize empty CCL states.');
    end
    states = cell(numel(cell_ids),1);
    for i = 1:numel(cell_ids)
        states{i} = ccl_life_initialize(params);
    end
end
current_mission = request.start_mission-1;
end

function states = normalize_state_container(states,n_cell)
if isempty(states)
    states = cell(0,1);
elseif iscell(states) && numel(states) == n_cell
    states = states(:);
elseif isstruct(states) && numel(states) == n_cell
    states = reshape(num2cell(states),[],1);
else
    error('CCLCoupling:InvalidStateContainer', ...
        'ccl_states_before must contain one complete state per cell.');
end
end

function total=merge_segment_diagnostics(total,part)
if isempty(total), total=part; return; end
for f={'elapsed_s','limiter_hits','removed_groups','released_mol_Pt'}
    total.(f{1})=total.(f{1})+part.(f{1});
end
for f=fieldnames(total.timing).'
    total.timing.(f{1})=total.timing.(f{1})+part.timing.(f{1});
end
for f={'ECSA_after','Pt_mass_retention','mean_diameter','mass_balance_error'}
    total.(f{1})=part.(f{1});
end
total.remove_events=[total.remove_events;part.remove_events];
end

function validate_stack_states(states,params,completed_mission,exchange,expected_t)
n_cell = numel(exchange.cell_ids);
if ~iscell(states) || numel(states) ~= n_cell
    error('CCLCoupling:InvalidStateCount', ...
        'A full-stack CCL state must contain %d cells.',n_cell);
end
if nargin<5, expected_t = completed_mission*exchange.t_s(end); end
N = params.geometry.N;
M = params.geometry.M;
for i = 1:n_cell
    state = states{i};
    assert_required_fields(state,{'t','ccl','initial'},'CCL state');
    assert_required_fields(state.ccl,{'d','Num','theta','cPt','active'}, ...
        'CCL state.ccl');
    assert_required_fields(state.initial,{'gsa0','gsa0_layers','pt_mol0'}, ...
        'CCL state.initial');
    if abs(state.t-expected_t) > time_tolerance(expected_t)
        error('CCLCoupling:StateTimeMismatch', ...
            'Cell %d CCL time does not match completed mission %d.', ...
            exchange.cell_ids(i),completed_mission);
    end
    matrix_names = {'d','Num','theta','active'};
    for j = 1:numel(matrix_names)
        if ~isequal(size(state.ccl.(matrix_names{j})),[N,M])
            error('CCLCoupling:InvalidStateShape', ...
                'Cell %d state.ccl.%s has an invalid size.', ...
                exchange.cell_ids(i),matrix_names{j});
        end
    end
    numeric_state = [state.ccl.d(:);state.ccl.Num(:); ...
        state.ccl.theta(:);state.ccl.cPt(:)];
    active_valid = islogical(state.ccl.active) ...
        || (isnumeric(state.ccl.active) ...
        && all(state.ccl.active(:) == 0 | state.ccl.active(:) == 1));
    if numel(state.ccl.cPt) ~= N || ~isreal(numeric_state) ...
            || any(~isfinite(numeric_state)) || any(state.ccl.d(:) < 0) ...
            || any(state.ccl.Num(:) < 0) || any(state.ccl.cPt(:) < 0) ...
            || any(state.ccl.theta(:) < 0 | state.ccl.theta(:) > 2) ...
            || ~active_valid || ~isreal(state.initial.gsa0) ...
            || ~isfinite(state.initial.gsa0) ...
            || ~isreal(state.initial.pt_mol0) ...
            || ~isfinite(state.initial.pt_mol0) ...
            || state.initial.gsa0 <= 0 || state.initial.pt_mol0 <= 0
        error('CCLCoupling:InvalidStateValues', ...
            'Cell %d CCL state contains invalid values.',exchange.cell_ids(i));
    end
    metrics = ccl_life_metrics(state,params);
    if ~(isfinite(metrics.ECSA_retention) && metrics.ECSA_retention > 0 ...
            && metrics.ECSA_retention <= ecsa_upper_limit())
        error('CCLCoupling:InvalidECSARetention', ...
            'Cell %d has invalid absolute ECSA retention.',exchange.cell_ids(i));
    end
end
end

function values = state_metric_vector(states,params,name)
metrics = collect_state_metrics(states,params);
values = metrics.(name);
end

function metrics = collect_state_metrics(states,params)
n_cell = numel(states);
names = {'ECSA_retention','Pt_mass_retention','mean_diameter', ...
    'min_diameter','active_fraction','mass_balance_error','GSA', ...
    'Pt_mol_solid','Pt_mol_solution','Pt_mol_total'};
metrics = struct();
for j = 1:numel(names)
    metrics.(names{j}) = zeros(n_cell,1);
end
for i = 1:n_cell
    item = ccl_life_metrics(states{i},params);
    for j = 1:numel(names)
        metrics.(names{j})(i) = item.(names{j});
    end
end
end

function row = build_mission_summary_row( ...
    mission,states,cell_diagnostics,params,elapsed_s)
metrics = collect_state_metrics(states,params);
ecsa = metrics.ECSA_retention;
template = empty_mission_summary();
row = table(mission,mean(ecsa),min(ecsa),max(ecsa), ...
    std(ecsa,1)/mean(ecsa),mean(metrics.Pt_mass_retention), ...
    min(metrics.Pt_mass_retention),mean(metrics.mean_diameter)*1e9, ...
    max(abs(metrics.mass_balance_error)),elapsed_s, ...
    sum(cellfun(@(x) x.limiter_hits,cell_diagnostics)), ...
    sum(cellfun(@(x) x.removed_groups,cell_diagnostics)), ...
    'VariableNames',template.Properties.VariableNames);
end

function summary = empty_mission_summary()
summary = table('Size',[0,12], ...
    'VariableTypes',repmat({'double'},1,12), ...
    'VariableNames',{'mission','mean_ECSA','min_ECSA','max_ECSA', ...
    'CV_ECSA','mean_Pt_mass_retention','min_Pt_mass_retention', ...
    'mean_particle_diameter_nm','max_abs_mass_balance_error', ...
    'elapsed_s','limiter_hits','removed_groups'});
end

function summary = upsert_mission_row(summary,row)
match = summary.mission == row.mission;
if any(match)
    summary(match,:) = row;
else
    summary = [summary;row];
    summary = sortrows(summary,'mission');
end
end

function checkpoint = build_ccl_checkpoint(states,mission,mission_summary, ...
    request,cell_ids,forcing_hash,params_hash)
checkpoint = struct();
checkpoint.schema_version = 'ccl_coupled_state_v2';
checkpoint.run_id = request.run_id;
checkpoint.batch_index = request.batch_index;
checkpoint.start_mission = request.start_mission;
checkpoint.end_mission = request.end_mission;
checkpoint.completed_mission = mission;
checkpoint.cell_ids = cell_ids;
checkpoint.forcing_hash = forcing_hash;
checkpoint.params_hash = params_hash;
checkpoint.ccl_states = states;
checkpoint.state_hash = hash_value(states);
checkpoint.mission_summary = mission_summary;
checkpoint.created_at = timestamp_now();
end

function validate_ccl_checkpoint(checkpoint,request,cell_ids, ...
    forcing_hash,params_hash)
required = {'schema_version','run_id','batch_index','start_mission', ...
    'end_mission','completed_mission','cell_ids','forcing_hash', ...
    'params_hash','ccl_states','state_hash','mission_summary'};
assert_required_fields(checkpoint,required,'ccl_checkpoint');
valid = strcmp(checkpoint.schema_version,'ccl_coupled_state_v2') ...
    && strcmp(checkpoint.run_id,request.run_id) ...
    && checkpoint.batch_index == request.batch_index ...
    && checkpoint.start_mission == request.start_mission ...
    && checkpoint.end_mission == request.end_mission ...
    && checkpoint.completed_mission >= request.start_mission ...
    && checkpoint.completed_mission <= request.end_mission ...
    && isequal(checkpoint.cell_ids(:).',cell_ids) ...
    && strcmpi(checkpoint.forcing_hash,forcing_hash) ...
    && strcmpi(checkpoint.params_hash,params_hash) ...
    && iscell(checkpoint.ccl_states) ...
    && numel(checkpoint.ccl_states) == numel(cell_ids) ...
    && strcmpi(checkpoint.state_hash,hash_value(checkpoint.ccl_states));
if ~valid
    error('CCLCoupling:InvalidCheckpoint', ...
        'The CCL checkpoint schema, identity, dimensions, or hash is invalid.');
end
end

function atomic_save_ccl_checkpoint(path,checkpoint,request,cell_ids, ...
    forcing_hash,params_hash)
validator = @(value) validate_ccl_checkpoint(value,request,cell_ids, ...
    forcing_hash,params_hash);
atomic_save_value(path,'ccl_checkpoint',checkpoint,validator);
end

function feedback = build_feedback(ecsa_before,metrics,mission_summary, ...
    request,cell_ids,forcing_hash)
ecsa_after = metrics.ECSA_retention;
feedback = struct();
feedback.meta = struct( ...
    'schema_version','ccl_coupled_feedback_v2', ...
    'run_id',request.run_id, ...
    'batch_index',request.batch_index, ...
    'start_mission',request.start_mission, ...
    'end_mission',request.end_mission, ...
    'n_missions_in_batch',request.n_missions_in_batch, ...
    'forcing_hash',forcing_hash, ...
    'created_at',timestamp_now());
feedback.cell_ids = cell_ids;
feedback.ECSA_factor_cell_before = ecsa_before;
feedback.ECSA_factor_cell_after = ecsa_after;
feedback.delta_ECSA_batch = ecsa_after-ecsa_before;
feedback.Pt_mass_retention_cell = metrics.Pt_mass_retention;
feedback.active_fraction_cell = metrics.active_fraction;
feedback.mean_particle_diameter_cell = metrics.mean_diameter;
feedback.min_particle_diameter_cell = metrics.min_diameter;
feedback.mass_balance_error_cell = metrics.mass_balance_error;
feedback.cell_summary = table(cell_ids(:),ecsa_before,ecsa_after, ...
    ecsa_after-ecsa_before,metrics.Pt_mass_retention, ...
    metrics.mean_diameter*1e9,metrics.min_diameter*1e9, ...
    metrics.active_fraction,metrics.mass_balance_error, ...
    'VariableNames',{'cell_id','ECSA_before','ECSA_after', ...
    'delta_ECSA_batch','Pt_mass_retention','mean_diameter_nm', ...
    'min_diameter_nm','active_fraction','mass_balance_error'});
feedback.mission_summary = mission_summary;
feedback.meta.source_aviation_exchange_file = '';
feedback.ccl_state_checkpoint_file = '';
feedback.ccl_state_checkpoint_hash = '';
end

function hash = hash_value(value)
bytes = getByteStreamFromArray(value);
digest_engine = javaMethod('getInstance', ...
    'java.security.MessageDigest','SHA-256');
digest_engine.update(typecast(uint8(bytes),'int8'));
digest = typecast(digest_engine.digest(),'uint8');
hash = lower(reshape(dec2hex(digest,2).',1,[]));
end

function atomic_save_value(path,variable_name,value,validator)
parent = fileparts(path);
if ~exist(parent,'dir')
    mkdir(parent);
end
temp_path = [tempname(parent) '.tmp.mat'];
cleanup = onCleanup(@() delete_if_file(temp_path));
container = struct();
container.(variable_name) = value;
save(temp_path,'-struct','container','-v7.3');
loaded = load(temp_path,variable_name);
if ~isfield(loaded,variable_name)
    error('CCLCoupling:AtomicSaveVerificationFailed', ...
        'Temporary MAT file is missing %s.',variable_name);
end
validator(loaded.(variable_name));
[ok,message] = movefile(temp_path,path,'f');
if ~ok
    error('CCLCoupling:AtomicSavePromotionFailed','%s',message);
end
end

function delete_if_file(path)
if isfile(path)
    delete(path);
end
end

function assert_required_fields(value,names,label)
if ~isstruct(value) || ~isscalar(value)
    error('CCLCoupling:InvalidStruct','%s must be a scalar struct.',label);
end
for i = 1:numel(names)
    if ~isfield(value,names{i})
        error('CCLCoupling:MissingField','%s is missing field %s.', ...
            label,names{i});
    end
end
end

function assert_vector_matches(actual,expected,identifier,message)
actual = actual(:);
expected = expected(:);
tol = 100*eps(max([abs(actual);abs(expected);1]));
if numel(actual) ~= numel(expected) || any(abs(actual-expected) > tol)
    error(identifier,'%s',message);
end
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
