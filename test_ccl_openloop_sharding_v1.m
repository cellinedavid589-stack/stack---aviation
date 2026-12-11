function result=test_ccl_openloop_sharding_v1()
%TEST_CCL_OPENLOOP_SHARDING_V1 Real 350-cell, four-case, 2-s software probe.
% No input. Creates a unique test-only run, two continuous Pt missions and
% a two-process single-thread pool. Tests all 7 NTNP groups and group 1 of
% the other cases, serial reference, resume/idempotency, exact-time queries,
% partial/full coverage, locks and input/checkpoint rejection. Saves a test
% report. This is execution consistency, not a physical validation or timing
% estimate for full 1200-s/40-cycle missions. Requires PCT; throws on failure.
root=openloop_setup();
assert(isempty(gcp('nocreate')),'OpenLoop:TestPool','Run in a fresh MATLAB session.');
id=char(java.util.UUID.randomUUID());
run_dir=fullfile(root,'openloop_runs',['test_',char(datetime('now','Format','yyyyMMdd_HHmmss')),'_',id(1:8)]);
watch=tic;
export_aviation_openloop_profiles_v1(struct('run_dir',run_dir,'duration_s',2, ...
    'n_missions',2,'observation_dt_s',1,'test_mode',true,'progress_interval_s',1));
manifest=openloop_manifest(run_dir);
[bundle,im]=openloop_load_input(run_dir,1,manifest);
expect_error(@()run_ccl_openloop_shard_v1(run_dir,0,struct('n_workers',0)),'OpenLoop:TestInput');
[identity,folder]=openloop_shard_identity(run_dir,0,manifest,im);
mkdir(folder); guard=openloop_lock(fullfile(folder,'.writer.lock'));
expect_error(@()run_ccl_openloop_shard_v1(run_dir,0, ...
    struct('n_workers',0,'allow_test_input',true)),'OpenLoop:Busy');
clear guard;
jobs=fullfile(run_dir,'test_parallel_jobs'); mkdir(jobs);
cluster=parcluster('local'); cluster.JobStorageLocation=jobs; cluster.NumThreads=1;
pool=parpool(cluster,2); pool_cleanup=onCleanup(@()delete(pool));
cfg=struct('n_workers',2,'allow_test_input',true,'max_missions_this_call',1);
r=run_ccl_openloop_shard_v1(run_dir,0,cfg);
assert(strcmp(r.status,'partial')&&r.completed_missions==1);
cp1=openloop_read_checkpoint(folder,identity,bundle.life_parameters,bundle.initial_state);
assert(all(cellfun(@(s)s.t,cp1.states)==2));
partial=collect_ccl_openloop_results_v1(run_dir);
assert(~partial.all_complete && partial.case_summary.n_cells(1)==50);
v=read_ccl_openloop_observation_v1(run_dir,'NTNP',1,1);
assert(v.n_available==50 && all(v.available(identity.cell_ids)) && nnz(v.committed)==50);
assert(all(isnan(v.ECSA_retention(~v.available))));
r=run_ccl_openloop_shard_v1(run_dir,0,cfg);
assert(strcmp(r.status,'complete')&&r.completed_missions==2);
cp2=openloop_read_checkpoint(folder,identity,bundle.life_parameters,bundle.initial_state);
before=openloop_sha256(fullfile(folder,'checkpoint_mission_0002.mat'));
run_ccl_openloop_shard_v1(run_dir,0,cfg);
assert(strcmp(before,openloop_sha256(fullfile(folder,'checkpoint_mission_0002.mat'))));
assert(numel(cp2.endpoints)==3 && all(cellfun(@(s)s.t,cp2.states)==4));
e=bundle.aviation_exchange; p=bundle.life_parameters;
map=ccl_coupling_layer_map(e.ccl_layer_edges_m,p.geometry);
% Independent full-flight calls, with no group slicing or observation splits.
for k=[1,2,50]
    i=identity.cell_ids(k);
    f=struct('t_s',e.t_s,'U_RHE_V',reshape(e.U_c_layers_RHE_V(:,i,map.performance_to_life),3,10), ...
        'T_K',e.T_ccl_K(:,i),'RH',e.RH_ccl_frac(:,i),'pO2_Pa',e.pO2_ccl_Pa(:,i),'pH2_Pa',e.pH2_acl_Pa(:,i));
    state=bundle.initial_state;
    for mission=1:2
        state=ccl_life_run_segment(state,f,1:2,p, ...
            struct('mission_index',mission,'mission_start_life_time_s',2*(mission-1)));
        if mission==1, assert(isequaln(state,cp1.states{k})); end
    end
    assert(isequaln(state,cp2.states{k}),'OpenLoop:TestReference','Serial/group/resume states differ.');
end
cfg.max_missions_this_call=Inf;
for task=[4:4:24,1:3], run_ccl_openloop_shard_v1(run_dir,task,cfg); end
report=collect_ccl_openloop_results_v1(run_dir);
rows=report.case_summary;
assert(all(rows.n_cells(string(rows.case_alias)=='NTNP')==350));
assert(all(rows.n_cells(string(rows.case_alias)~='NTNP')==50));
assert(all(report.comparison.n_common_cells==50)&&~report.all_complete);
v=read_ccl_openloop_observation_v1(run_dir,'NTNP',2,1);
assert(v.full_stack&&all(v.committed));
v=read_ccl_openloop_observation_v1(run_dir,'HTLP',2,1);
assert(v.n_available==50&&isequal(find(v.available),identity.cell_ids.'));
expect_error(@()read_ccl_openloop_observation_v1(run_dir,'NTNP',1,.5),'OpenLoop:ObservationTime');
% A valid-looking checkpoint from another group must never trigger a reset.
bad_dir=fullfile(run_dir,'rejection_checks'); mkdir(bad_dir);
bad=cp1; bad.identity.cell_ids(2)=bad.identity.cell_ids(1);
openloop_atomic_save(fullfile(bad_dir,'checkpoint_mission_0001.mat'),struct('checkpoint',bad));
expect_error(@()openloop_read_checkpoint(bad_dir,identity,p,bundle.initial_state),'OpenLoop:CheckpointIdentity');
bad=cp1; bad.endpoints(2).cell_ids(2)=bad.endpoints(2).cell_ids(1);
openloop_atomic_save(fullfile(bad_dir,'checkpoint_mission_0001.mat'),struct('checkpoint',bad));
expect_error(@()openloop_read_checkpoint(bad_dir,identity,p,bundle.initial_state),'OpenLoop:EndpointCoverage');
bad_inputs=fullfile(bad_dir,'inputs','NTNP'); mkdir(bad_inputs);
copyfile(fullfile(run_dir,'inputs','NTNP','input_manifest.mat'),bad_inputs);
copyfile(fullfile(run_dir,'inputs','NTNP','forcing.mat'),bad_inputs);
fid=fopen(fullfile(bad_inputs,'forcing.mat'),'ab'); assert(fid>=0); fwrite(fid,uint8(0)); fclose(fid);
expect_error(@()openloop_load_input(bad_dir,1,manifest),'OpenLoop:InputHash');
result=struct('passed',true,'run_dir',run_dir,'elapsed_s',toc(watch), ...
    'performance_cases',4,'profile_duration_s',2,'n_cell',350,'missions',2, ...
    'completed_shards',10,'workers',2,'serial_reference_cell_ids',identity.cell_ids([1,2,50]), ...
    'serial_state_exact_match',true,'resume_exact_match',true,'completed_resume_idempotent',true, ...
    'NTNP_coverage',350,'other_case_coverage',50,'matched_case_coverage',50, ...
    'guard_checks',{{'test_input','single_writer','input_hash','checkpoint_identity','duplicate_cell_id','exact_time'}});
openloop_atomic_save(fullfile(run_dir,'test_report.mat'),struct('result',result));
fid=fopen(fullfile(run_dir,'test_report.json'),'w','n','UTF-8'); assert(fid>=0);
file_cleanup=onCleanup(@()fclose(fid)); fprintf(fid,'%s',jsonencode(result,PrettyPrint=true));
fprintf('OPENLOOP_TEST_PASSED %s wall=%.3f s\n',run_dir,result.elapsed_s);
end
function expect_error(f,id)
try
    f();
catch ME
    assert(strcmp(ME.identifier,id),'OpenLoop:WrongError','Expected %s, got %s: %s',id,ME.identifier,ME.message);
    return;
end
error('OpenLoop:MissingError','Expected %s',id);
end
