function [state,hist,final] = pemfc_stage1_run(task,initial,health,params,numerics,inputs,options,observer,accept_observer)
%PEMFC_STAGE1_RUN Outer orchestration/recording for the confirmed aviation path.
% Explicit task/initial/health/params/numerics are SI; inputs/options are
% retained solely for legacy output compatibility. observer(event) receives
% attempted stages; accept_observer(sim,state,hist,sample) receives only an
% accepted snapshot. Empty callbacks disable observations. No globals/files.
% Outputs: original state/hist views plus final named state/context/caches.
% Electrochem on, steady_output_t or shared_mean3, compressor/post off;
% the external gateway retains other old configurations on the legacy path.
if ~options.enable_electrochem || options.enable_compressor || options.enable_post_output ...
        || ~ismember(lower(options.thermal_model),{'steady_output_t','shared_mean3'})
    error('PemfcStage1:UnsupportedPath','This stage1 runner implements the confirmed aviation branch only.');
end
[sim,sample,task] = pemfc_stage1_initialize(task,initial,health,params,numerics,options,observer);
state = pemfc_stage1_compat_state([],sim,sample,task,inputs,options,health,params);
hist = pemfc_stage1_initial_history(state); hist.metrics = state.metrics;
hist = record_stage1(hist,sample,sim,1);
if ~isempty(accept_observer), accept_observer(sim,state,hist,sample); end
for k = 1:round(task.t_end_s/task.dt_s)
    [candidate,sample] = pemfc_stage1_step(sim,task,health,params,numerics,observer);
    view = pemfc_stage1_compat_state(state,candidate,sample,task,inputs,options,health,params);
    metrics = view.metrics;
    candidate_hist = pemfc_stage1_append_history(hist,view,metrics,k+1);
    candidate_hist = record_stage1(candidate_hist,sample,candidate,k+1);
    sim = candidate; state = view; hist = candidate_hist;
    if ~isempty(accept_observer), accept_observer(sim,state,hist,sample); end
end
post = struct('context','Post_Output_V','valid',true,'hard_valid',true,'status','skipped');
state.diagnostics.post_output = post; hist.diagnostics_post_output = post;
final = sim;
final.run = struct('completed',true,'last_accepted_t_s',sim.t_s, ...
    'diagnostics_cumulative_valid',sim.diagnostics_cumulative_valid);
state.stage1 = struct('schema_version',1,'execution_path','stage1', ...
    'final',final,'params',params,'numerics',numerics);
end

function hist = record_stage1(hist,sample,sim,row)
hist.stage1.V_predict_V(row,:) = sample.V_predict_V(:).';
hist.stage1.accepted(row,1) = sample.accepted;
hist.stage1.diagnostics_current_valid(row,1) = sample.diagnostics.valid;
hist.stage1.diagnostics_cumulative_valid(row,1) = sim.diagnostics_cumulative_valid;
hist.stage1.exchange_correct{row,1} = sample.exchange_correct;
if isfield(sample,'coupling'), hist.coupling{row,1}=sample.coupling; end
if isfield(sample.thermal,'shared')
    hist.shared_mean3{row,1} = sample.thermal.shared;
end
if row == 1
    hist.stage1.exchange_predict{row,1} = [];
    hist.stage1.thermal_diagnostics{row,1} = struct('completed',false, ...
        'convergence_status','not_called_initial');
else
    hist.stage1.exchange_predict{row,1} = sample.exchange_predict;
    hist.stage1.thermal_diagnostics{row,1} = sample.thermal_diagnostics;
end
end
