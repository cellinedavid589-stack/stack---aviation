function manifest=openloop_manifest(run_dir,settings)
%OPENLOOP_MANIFEST Read or initialize the immutable experiment contract.
% run_dir char path. Optional settings: duration_s, n_missions,
% observation_dt_s, test_mode. Production is 350 cells, 1200 s, 40 missions.
% Initialization is serialized, so independent case exporters can share a run.
path=fullfile(run_dir,'run_manifest.mat');
if nargin==1
    data=load(path,'manifest'); manifest=data.manifest;
else
    if ~isfolder(run_dir), mkdir(run_dir); end
    cleanup=openloop_lock(fullfile(run_dir,'.manifest.lock'),30);
    [source_hash,source]=openloop_source_identity();
    [~,run_id]=fileparts(run_dir);
    manifest=struct('schema_version','aviation_openloop_run_v1', ...
        'run_id',run_id,'mode','fixed_profile_replay','feedback_enabled',false, ...
        'cases',openloop_case_catalog(),'n_cell',350,'n_groups',7, ...
        'duration_s',settings.duration_s,'dt_s',1,'n_missions',settings.n_missions, ...
        'observation_dt_s',settings.observation_dt_s,'test_mode',logical(settings.test_mode), ...
        'source_sha256',source_hash,'source_manifest',source);
    if isfile(path)
        data=load(path,'manifest');
        assert(isequaln(data.manifest,manifest),'OpenLoop:RunConflict', ...
            'Run settings or source changed. Use a new run directory.');
    else
        openloop_atomic_save(path,struct('manifest',manifest));
        fid=fopen(fullfile(run_dir,'run_manifest.json'),'w','n','UTF-8');
        assert(fid>=0); file_cleanup=onCleanup(@()fclose(fid));
        fprintf(fid,'%s',jsonencode(manifest,PrettyPrint=true));
    end
end
assert(strcmp(manifest.schema_version,'aviation_openloop_run_v1') && ...
    strcmp(manifest.mode,'fixed_profile_replay') && ~manifest.feedback_enabled && ...
    manifest.n_cell==350 && manifest.n_groups==7 && manifest.dt_s==1, ...
    'OpenLoop:Manifest','Unsupported experiment contract.');
assert(manifest.test_mode || (manifest.duration_s==1200 && manifest.n_missions==40), ...
    'OpenLoop:Production','Production requires full 1200 s profiles and 40 missions.');
end
