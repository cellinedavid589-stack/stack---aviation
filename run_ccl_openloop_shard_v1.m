function result=run_ccl_openloop_shard_v1(run_dir,task_id,cfg)
%RUN_CCL_OPENLOOP_SHARD_V1 Continuous fixed-profile Pt replay for 50 cells.
% run_dir: transferred experiment directory; task_id integer 0..27 selects
% case=mod(id,4)+1 and group=floor(id/4)+1, global cells group:7:350.
% cfg: n_workers=50 (0 serial), max_missions_this_call=Inf (positive integer
% to stop at a recoverable mission boundary), allow_test_input=false.
% Full Pt state advances across missions; forcing never receives feedback.
% Returns status/completed_missions/folder/checkpoint. Peripheral only:
% owns pool, 10-s-default progress, per-mission observations/checkpoints.
% Auto-resumes committed cycles; incompatible source/input/state or solver
% failure throws. A failed current mission is retried from the last commit.
if nargin<3, cfg=struct(); end
openloop_setup();
d=struct('n_workers',50,'max_missions_this_call',Inf,'allow_test_input',false);
assert(isstruct(cfg)&&isscalar(cfg),'OpenLoop:Config','Expected scalar cfg.');
for name=fieldnames(cfg).'
    assert(isfield(d,name{1}),'OpenLoop:Option','Unknown option %s',name{1});
    d.(name{1})=cfg.(name{1});
end
cfg=d; validateattributes(cfg.n_workers,{'numeric'},{'scalar','integer','nonnegative','<=',50});
validateattributes(cfg.allow_test_input,{'numeric','logical'},{'scalar','binary'});
validateattributes(cfg.max_missions_this_call,{'numeric'},{'scalar','real','positive'});
assert(isscalar(cfg.max_missions_this_call) && cfg.max_missions_this_call>0 && ...
    (isinf(cfg.max_missions_this_call)||cfg.max_missions_this_call==floor(cfg.max_missions_this_call)), ...
    'OpenLoop:Limit','Use a positive mission count or Inf.');
allocation=str2double(getenv('SLURM_CPUS_PER_TASK'));
assert(isnan(allocation)||max(1,cfg.n_workers+1)<=allocation, ...
    'OpenLoop:Allocation','Request at least workers + 1 Slurm CPUs.');
manifest=openloop_manifest(run_dir);
assert(~manifest.test_mode || cfg.allow_test_input,'OpenLoop:TestInput','Test input requires allow_test_input=true.');
assert(strcmp(openloop_source_identity(),manifest.source_sha256), ...
    'OpenLoop:SourceChanged','Use the source bundle frozen for this experiment.');
validateattributes(task_id,{'numeric'},{'scalar','integer','>=',0,'<=',27});
case_index=mod(task_id,4)+1;
[bundle,input_manifest]=openloop_load_input(run_dir,case_index,manifest);
[identity,folder]=openloop_shard_identity(run_dir,task_id,manifest,input_manifest);
if ~isfolder(folder), mkdir(folder); end
writer=openloop_lock(fullfile(folder,'.writer.lock'));
p=bundle.life_parameters; initial=bundle.initial_state; e=bundle.aviation_exchange;
checkpoint=openloop_read_checkpoint(folder,identity,p,initial);
if isempty(checkpoint)
    states=repmat({initial},numel(identity.cell_ids),1);
    first=openloop_snapshot(states,p,identity.cell_ids,0,0,identity.duration_s);
    checkpoint=struct('schema_version','ccl_openloop_checkpoint_v1','identity',identity, ...
        'completed_mission',0,'states',{states},'endpoints',first,'mission_wall_s',zeros(0,1));
    commit_checkpoint(folder,checkpoint);
end
if checkpoint.completed_mission==identity.target_missions
    result=finish(folder,checkpoint,[],cfg.n_workers); return;
end
map=ccl_coupling_layer_map(e.ccl_layer_edges_m,p.geometry);
nc=numel(identity.cell_ids); forcing=cell(nc,1);
for k=1:nc
    i=identity.cell_ids(k);
    forcing{k}=struct('t_s',e.t_s,'U_RHE_V',reshape(e.U_c_layers_RHE_V(:,i,map.performance_to_life),numel(e.t_s),p.geometry.N), ...
        'T_K',e.T_ccl_K(:,i),'RH',e.RH_ccl_frac(:,i),'pO2_Pa',e.pO2_ccl_Pa(:,i),'pH2_Pa',e.pH2_acl_Pa(:,i));
end
[~,indices]=ccl_life_observation_options(struct('sample_dt_s',identity.observation_dt_s),e.t_s,identity.cell_ids);
pool=[]; owned=false; pool_wall_s=0;
if cfg.n_workers>0
    pool=gcp('nocreate');
    if isempty(pool)
        id=char(java.util.UUID.randomUUID()); jobs=fullfile(folder,['parallel_jobs_',id]); mkdir(jobs);
        cluster=parcluster('local'); cluster.JobStorageLocation=jobs; cluster.NumThreads=1;
        watch=tic; pool=parpool(cluster,cfg.n_workers); pool_wall_s=toc(watch); owned=true;
    else
        assert(~isa(pool,'parallel.ThreadPool') && isa(pool.Cluster,'parallel.cluster.Local') && ...
            pool.NumWorkers==cfg.n_workers && pool.Cluster.NumThreads==1, ...
            'OpenLoop:Pool','Use a matching local process pool with single-thread workers.');
    end
end
pool_cleanup=onCleanup(@()close_pool(pool,owned));
execution=struct('matlab_release',version('-release'),'hostname',host_name(), ...
    'slurm_job_id',getenv('SLURM_JOB_ID'),'slurm_cpus_per_task',getenv('SLURM_CPUS_PER_TASK'), ...
    'workers',cfg.n_workers,'worker_threads',double(cfg.n_workers>0),'pool_start_s',pool_wall_s);
stop=min(identity.target_missions,checkpoint.completed_mission+cfg.max_missions_this_call);
states=checkpoint.states;
progress=make_progress(identity,checkpoint,checkpoint.endpoints(end),'running',execution);
try
    for mission=checkpoint.completed_mission+1:stop
        watch=tic; attempt=char(java.util.UUID.randomUUID());
        context=struct('mission_index',mission,'mission_start_life_time_s',(mission-1)*identity.duration_s);
        observations=cell(numel(indices),1); diagnostics=cell(nc,1);
        observations{1}=openloop_snapshot(states,p,identity.cell_ids,mission,0,identity.duration_s);
        progress=make_progress(identity,checkpoint,observations{1},'running',execution);
        openloop_atomic_save(fullfile(folder,'progress.mat'),struct('progress',progress));
        for segment=1:numel(indices)-1
            steps=indices(segment):indices(segment+1)-1;
            after=cell(nc,1); detail=cell(nc,1);
            if cfg.n_workers==0
                for i=1:nc
                    [after{i},detail{i}]=ccl_life_run_segment(states{i},forcing{i},steps,p,context);
                end
            else
                parfor i=1:nc
                    [after{i},detail{i}]=ccl_life_run_segment(states{i},forcing{i},steps,p,context);
                end
            end
            snapshot=openloop_snapshot(after,p,identity.cell_ids,mission,e.t_s(indices(segment+1)),identity.duration_s);
            states=after; observations{segment+1}=snapshot;
            for i=1:nc, diagnostics{i}=merge_diagnostics(diagnostics{i},detail{i}); end
            progress=make_progress(identity,checkpoint,snapshot,'running',execution);
            openloop_atomic_save(fullfile(folder,'progress.mat'),struct('progress',progress));
        end
        observation=struct('identity',identity,'mission_index',mission,'attempt_id',attempt, ...
            'snapshots',[observations{:}],'diagnostics',{diagnostics},'execution',execution);
        openloop_atomic_save(fullfile(folder,sprintf('observations_mission_%04d.mat',mission)),struct('observation',observation));
        candidate=checkpoint; candidate.completed_mission=mission; candidate.states=states;
        candidate.endpoints(end+1)=observations{end}; candidate.mission_wall_s(end+1,1)=toc(watch);
        candidate.last_execution=execution;
        commit_checkpoint(folder,candidate); checkpoint=candidate;
        status='partial'; if mission==identity.target_missions, status='complete'; end
        progress=make_progress(identity,checkpoint,observations{end},status,execution);
        openloop_atomic_save(fullfile(folder,'progress.mat'),struct('progress',progress));
        fprintf('OPENLOOP_CCL %s group=%d mission=%d/%d wall=%.3f s mean_ECSA=%.9g\n', ...
            identity.case_alias,identity.group_index,mission,identity.target_missions, ...
            candidate.mission_wall_s(end),mean(observations{end}.ECSA_retention));
    end
catch ME
    progress.status='failed'; progress.error_identifier=ME.identifier; progress.error_message=ME.message;
    progress.completed_mission=checkpoint.completed_mission;
    try
        openloop_atomic_save(fullfile(folder,'progress.mat'),struct('progress',progress));
    catch save_error
        warning('OpenLoop:FailureLog','Could not save failure progress: %s',save_error.message);
    end
    rethrow(ME);
end
result=finish(folder,checkpoint,execution,cfg.n_workers);
end
function commit_checkpoint(folder,c)
% Observation is published before this commit; readers trust only committed missions.
openloop_atomic_save(fullfile(folder,sprintf('checkpoint_mission_%04d.mat',c.completed_mission)),struct('checkpoint',c));
openloop_atomic_save(fullfile(folder,'checkpoint_latest.mat'),struct('checkpoint',c));
end
function result=finish(folder,c,execution,workers)
if isempty(execution)&&isfield(c,'last_execution'), execution=c.last_execution; end
status='partial'; if c.completed_mission==c.identity.target_missions, status='complete'; end
rows=openloop_endpoint_table(c.identity,c.endpoints);
tmp=[tempname(folder),'.csv']; writetable(rows,tmp);
[ok,msg]=movefile(tmp,fullfile(folder,'mission_summary.csv'),'f'); assert(ok,'OpenLoop:CSV','%s',msg);
progress=make_progress(c.identity,c,c.endpoints(end),status,execution);
openloop_atomic_save(fullfile(folder,'progress.mat'),struct('progress',progress));
result=struct('folder',folder,'status',status,'completed_missions',c.completed_mission, ...
    'target_missions',c.identity.target_missions,'cell_ids',c.identity.cell_ids,'requested_workers',workers);
end
function total=merge_diagnostics(total,part)
if isempty(total), total=part; return; end
for name={'elapsed_s','limiter_hits','removed_groups','released_mol_Pt'}
    total.(name{1})=total.(name{1})+part.(name{1});
end
for name=fieldnames(total.timing).'
    total.timing.(name{1})=total.timing.(name{1})+part.timing.(name{1});
end
for name={'ECSA_after','Pt_mass_retention','mean_diameter','mass_balance_error'}
    total.(name{1})=part.(name{1});
end
total.remove_events=[total.remove_events;part.remove_events];
end
function p=make_progress(identity,c,snapshot,status,execution)
p=struct('identity',identity,'status',status,'completed_mission',c.completed_mission, ...
    'snapshot',snapshot,'updated_utc',char(datetime('now','TimeZone','UTC')), ...
    'execution',execution);
end
function close_pool(pool,owned)
if owned&&~isempty(pool)&&isvalid(pool), delete(pool); end
end
function host=host_name()
[code,host]=system('hostname'); if code==0, host=strtrim(host); else, host='unavailable'; end
end
