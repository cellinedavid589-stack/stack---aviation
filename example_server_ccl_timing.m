function report=example_server_ccl_timing(cfg)
%EXAMPLE_SERVER_CCL_TIMING Independent short Pt replay, no performance solve.
% cfg optional struct: n_workers (default 4, 0 for serial), repeats (2),
% forcing_file (bundled numeric fixture), output_dir (fresh directory).
% Uses full 350-cell, 10-layer, 100-bin state and unchanged 100 substeps.
% Input fixture: time s, RHE potential V, T K, RH fraction, gas pressures Pa;
% exchange layers membrane-to-gas; converted to native gas-to-membrane.
% Each repetition starts from the same initial state (timing, not aging).
% Separates input load, pool startup, worker warmup, replay and report save.
% Only a pool created here is closed. Insufficient Slurm CPUs/mismatched
% existing pool, bad fixture or nonfinite states throw. Outputs CSV/MAT.
if nargin<1, cfg=struct(); end
root=fileparts(mfilename('fullpath'));
d=struct('n_workers',4,'repeats',2,'forcing_file', ...
    fullfile(root,'server_timing','fixtures','ccl_forcing_short.mat'),'output_dir','');
assert(isstruct(cfg)&&isscalar(cfg),'ServerTiming:Config','Expected scalar cfg.');
names=fieldnames(cfg);
for k=1:numel(names)
    assert(isfield(d,names{k}),'ServerTiming:Option','Unknown cfg field: %s',names{k});
    d.(names{k})=cfg.(names{k});
end
cfg=d;
validateattributes(cfg.n_workers,{'numeric'},{'scalar','integer','nonnegative'});
validateattributes(cfg.repeats,{'numeric'},{'scalar','integer','positive'});
allocation=str2double(getenv('SLURM_CPUS_PER_TASK'));
if ~isnan(allocation)
    assert(max(1,cfg.n_workers+1)<=allocation,'ServerTiming:Allocation', ...
        'Request at least n_workers+1 Slurm CPUs for workers plus the client.');
end
[out,environment]=server_timing_context('ccl',cfg.output_dir);
watch=tic; loaded=load(cfg.forcing_file,'fixture'); fixture=loaded.fixture; input_load_s=toc(watch);
assert(strcmp(fixture.schema_version,'server_ccl_forcing_v1') && fixture.n_cell==350 && ...
    strcmp(fixture.layer_order,'membrane_to_gas') && strcmp(fixture.potential_reference,'RHE_pH0'), ...
    'ServerTiming:Fixture','Unsupported forcing fixture.');
p=ccl_life_default_params(struct('boundary',struct('mode','H2Air'), ...
    'aviation',struct('active',true),'output',struct('print_progress',false, ...
    'print_run_messages',false,'ui_update_every_steps',0,'ui_update_every_substeps',0)));
forcing=cell(numel(fixture.cases),1);
for k=1:numel(fixture.cases), forcing{k}=prepare_forcing(fixture.cases(k),p); end
pool=[]; owned=false; pool_start_s=0; reused=false;
if cfg.n_workers>0
    pool=gcp('nocreate');
    if isempty(pool)
        job_dir=fullfile(out,'parallel_jobs'); mkdir(job_dir);
        cluster=parcluster('local'); cluster.JobStorageLocation=job_dir;
        cluster.NumThreads=1; % one computational thread per allocated worker
        watch=tic; pool=parpool(cluster,cfg.n_workers); pool_start_s=toc(watch); owned=true;
    else
        assert(pool.NumWorkers==cfg.n_workers,'ServerTiming:PoolSize','Existing pool has a different size.');
        assert(~isa(pool,'parallel.ThreadPool') && isa(pool.Cluster,'parallel.cluster.Local') && ...
            pool.Cluster.NumThreads==1,'ServerTiming:PoolType', ...
            'Use a local process pool with one computational thread per worker.');
        reused=true;
    end
end
cleanup=onCleanup(@() close_owned_pool(pool,owned));
before=repmat({ccl_life_initialize(p)},350,1);
ctx=struct('mission_index',1,'mission_start_life_time_s',0);
watch=tic; warm=replay(before,forcing{1},1,p,ctx,cfg.n_workers);
warmup_s=toc(watch);
assert(all(cellfun(@(s) s.t==1 && all(isfinite(s.ccl.cPt)),warm)));
clear warm;
report=struct('schema_version','server_ccl_timing_v1','environment',environment, ...
    'configuration',cfg,'output_dir',out,'input_load_s',input_load_s, ...
    'pool_start_s',pool_start_s,'pool_reused',reused,'warmup_s',warmup_s, ...
    'worker_computational_threads',double(cfg.n_workers>0), ...
    'pt_substeps',p.numerics.substeps,'fixture_origin',fixture.origin, ...
    'fixture_source_manifest',fixture.source_manifest,'runs',struct([]));
report.input_file_sha256=file_sha256(cfg.forcing_file);
row_index=0;
for k=1:numel(forcing)
    f=forcing{k}; steps=1:numel(f{1}.t_s)-1; duration=f{1}.t_s(end);
    for repetition=1:cfg.repeats
        watch=tic; [after,detail]=replay(before,f,steps,p,ctx,cfg.n_workers);
        wall=toc(watch);
        valid=all(cellfun(@(s) abs(s.t-duration)<=100*eps(max(1,duration)) && ...
            all(isfinite(s.ccl.cPt)) && all(isfinite(s.ccl.d),'all') && ...
            all(isfinite(s.ccl.theta),'all') && all(isfinite(s.ccl.Num),'all'),after));
        row_index=row_index+1;
        row=struct('case_name',fixture.cases(k).name, ...
            'profile_start_s',fixture.cases(k).original_start_s,'repetition',repetition, ...
            'physical_duration_s',duration,'n_workers',cfg.n_workers, ...
            'wall_s',wall,'wall_s_per_physical_s',wall/duration, ...
            'worker_compute_sum_s',sum(cellfun(@(x)x.elapsed_s,detail)),'valid',valid);
        if row_index==1, report.runs=row; else, report.runs(row_index)=row; end
        report.summary=struct2table(report.runs);
        watch=tic;
        save(fullfile(out,'ccl_report.mat'),'report','-v7');
        writetable(report.summary,fullfile(out,'ccl_timings.csv'));
        report.last_report_save_s=toc(watch);
        fprintf('CCL_DONE start=%.0f repeat=%d workers=%d wall=%.3f s rate=%.3f s/s valid=%d\n', ...
            fixture.cases(k).original_start_s,repetition,cfg.n_workers,wall,wall/duration,valid);
        assert(valid,'ServerTiming:InvalidState','Replay state invalid; inspect saved report.');
    end
end
report.source_manifest=ccl_coupling_source_manifest(root);
save(fullfile(out,'ccl_report.mat'),'report','-v7'); disp(report.summary);
end

function f=prepare_forcing(e,p)
t=e.t_s;
assert(iscolumn(t)&&numel(t)>=2&&t(1)==0&&all(isfinite(t))&&all(diff(t)==1), ...
    'ServerTiming:Time','Fixture must use the original 1-second grid.');
assert(isequal(e.cell_ids(:).',1:350),'ServerTiming:Cells','Expected all 350 cells.');
map=ccl_coupling_layer_map(e.ccl_layer_edges_m,p.geometry);
validateattributes(e.U_c_layers_RHE_V,{'numeric'},{'real','finite','size',[numel(t),350,p.geometry.N]});
for name={'T_ccl_K','RH_ccl_frac','pO2_ccl_Pa','pH2_acl_Pa'}
    validateattributes(e.(name{1}),{'numeric'},{'real','finite','size',[numel(t),350]});
end
assert(all(e.T_ccl_K>0,'all') && all(e.RH_ccl_frac>=0&e.RH_ccl_frac<=1,'all') && ...
    all(e.pO2_ccl_Pa>0,'all')&&all(e.pH2_acl_Pa>0,'all'),'ServerTiming:Environment','Invalid environment.');
f=cell(350,1);
for i=1:350
    f{i}=struct('t_s',t,'U_RHE_V',reshape(e.U_c_layers_RHE_V(:,i,map.performance_to_life),numel(t),p.geometry.N), ...
        'T_K',e.T_ccl_K(:,i),'RH',e.RH_ccl_frac(:,i),'pO2_Pa',e.pO2_ccl_Pa(:,i),'pH2_Pa',e.pH2_acl_Pa(:,i));
end
end

function [after,detail]=replay(before,f,steps,p,ctx,workers)
after=cell(350,1); detail=cell(350,1);
if workers==0
    for i=1:350
        [after{i},detail{i}]=ccl_life_run_segment(before{i},f{i},steps,p,ctx);
    end
else
    parfor i=1:350
        [after{i},detail{i}]=ccl_life_run_segment(before{i},f{i},steps,p,ctx);
    end
end
end
function close_owned_pool(pool,owned)
if owned && ~isempty(pool) && isvalid(pool), delete(pool); end
end
function value=file_sha256(path)
fid=fopen(path,'rb'); assert(fid>=0); cleanup=onCleanup(@()fclose(fid));
bytes=fread(fid,Inf,'*uint8'); md=java.security.MessageDigest.getInstance('SHA-256');
md.update(typecast(bytes,'int8')); value=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
