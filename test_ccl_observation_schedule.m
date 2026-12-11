function report=test_ccl_observation_schedule(output_root)
%TEST_CCL_OBSERVATION_SCHEDULE Synthetic driving, real unchanged Pt rates.
% output_root optional fresh directory. Exercises segmented computation,
% observation on/off, mission-end resume, exact-time query and layer hash.
% No physical stack validation is implied by this three-cell driving fixture.
if nargin<1
    output_root=fullfile(fileparts(mfilename('fullpath')),'coupled_runs', ...
        ['observation_check_',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))]);
end
assert(~isfolder(output_root),'CCLTest:Exists','Use a new output directory.'); mkdir(output_root);
[o,idx]=ccl_life_observation_options(struct('sample_times_s',[1 3]),(0:4).',1:3);
assert(isempty(o.sample_dt_s)&&isequal(idx,[1;2;4;5]));
[again,idx_again]=ccl_life_observation_options(o,(0:4).',1:3);
assert(isequal(o,again)&&isequal(idx,idx_again));
rejected=false;
try
    ccl_life_observation_options(struct('sample_times_s',1,'sample_dt_s',1),(0:4).',1:3);
catch
    rejected=true;
end
assert(rejected,'Ambiguous observation sampling was accepted.');
p=ccl_life_default_params(struct('boundary',struct('mode','H2Air'), ...
    'aviation',struct('expected_duration_s',4,'expected_sample_dt_s',1), ...
    'output',struct('ui_update_every_substeps',0)));
nc=3; nl=p.geometry.N; nt=5; initial=ccl_life_initialize(p);
h=ccl_life_health(repmat({initial},nc,1),p,1:nc,0);
e=struct('cell_ids',1:nc,'t_s',(0:4).','ccl_layer_edges_m',h.ccl_layer_edges_m, ...
    'health_in',h,'ECSA_factor_cell_in',h.ECSA_factor_cell, ...
    'T_ccl_K',353.15*ones(nt,nc),'RH_ccl_frac',ones(nt,nc), ...
    'pO2_ccl_Pa',21500*ones(nt,nc),'pH2_acl_Pa',102600*ones(nt,nc), ...
    'V_ccl_identity_residual_V',nan(nt,nc),'model_parameters',struct('fixture',true), ...
    'numerics',p.numerics,'source_manifest',ccl_coupling_source_manifest(fileparts(mfilename('fullpath'))));
e.U_c_layers_RHE_V=repmat(reshape(linspace(.88,.94,nl),1,1,nl),nt,nc,1);
e.meta=struct('schema_version','aviation_ccl_exchange_v2','performance_model','potential_field', ...
    'potential_reference','RHE_pH0','interpolation','voltage_substep_left_linear_environment_outer_right');
e=ccl_coupling_validate_exchange(e); e.meta.forcing_hash=ccl_coupling_hash_exchange(e);
bad=e; bad.U_c_layers_RHE_V(1,1,1)=NaN;
rejected=false;
try
    ccl_coupling_validate_exchange(bad);
catch
    rejected=true;
end
assert(rejected,'Nonfinite forcing was accepted.');
bad=e; bad.U_c_layers_RHE_V(1,1,1)=bad.U_c_layers_RHE_V(1,1,1)+.001;
assert(~strcmp(ccl_coupling_hash_exchange(bad),e.meta.forcing_hash));
pool=gcp('nocreate'); if isempty(pool), parpool('local',2); end
request=struct('run_id','observation_check','batch_index',1,'start_mission',1,'end_mission',2, ...
    'n_missions_in_batch',2,'checkpoint_interval_missions',1,'checkpoint_dir',fullfile(output_root,'off'), ...
    'forcing_hash',e.meta.forcing_hash,'observation',struct('enabled',false));
[a,fa,da]=ccl_life_run_coupled_batch(e,[],p,request);
request.checkpoint_dir=fullfile(output_root,'on');
request.observation_dir=fullfile(output_root,'observations');
request.observation=struct('enabled',true,'sample_dt_s',1,'microstate_cell_ids',2,'microstate_times_s',[1 3]);
[b,fb,db]=ccl_life_run_coupled_batch(e,[],p,request);
assert(isequal(a,b),'Observation interval changed physical states.');
assert(isequal(fa.area_retention_layers_after,fb.area_retention_layers_after));
snap=view_ccl_life_progress(output_root,struct('mission_index',2,'mission_time_s',1,'cell_id',2,'make_plot',false));
assert(snap.life_time_s==5 && isequal(snap.microstate_cell_ids,2) && snap.complete);
% Restore an earlier committed checkpoint into a separate run attempt.
resume_dir=fullfile(output_root,'resume'); mkdir(resume_dir);
copyfile(fullfile(request.checkpoint_dir,'ccl_state_checkpoint_mission_0001.mat'), ...
    fullfile(resume_dir,'ccl_checkpoint_latest.mat'));
request.checkpoint_dir=resume_dir;
[c,fc,dc]=ccl_life_run_coupled_batch(e,[],p,request);
assert(isequal(b,c)&&isequal(fb.area_retention_layers_after,fc.area_retention_layers_after));
assert(dc.resumed_from_checkpoint && isequal(dc.executed_missions_this_call,2));
data=load(fullfile(output_root,'observations','index.mat'),'index');
entries=data.index.entries;
assert(isscalar(unique({entries([entries.mission_index]==2).attempt_id})));
% A completed batch resume must not execute another mission.
[again,~,completed]=ccl_life_run_coupled_batch(e,[],p,request);
assert(isequal(c,again)&&isempty(completed.executed_missions_this_call));
report=struct('output_root',output_root,'observation_state_difference',0, ...
    'resume_state_difference',0,'snapshot_life_time_s',snap.life_time_s, ...
    'snapshot_count',numel(entries),'off_elapsed_s',da.elapsed_s_this_call, ...
    'on_elapsed_s',db.elapsed_s_this_call);
save(fullfile(output_root,'report.mat'),'report'); disp(report);
end
