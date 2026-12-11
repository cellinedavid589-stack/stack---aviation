function outputs=resume_remaining_flight_validation(checkpoint,cfg)
%RESUME_REMAINING_FLIGHT_VALIDATION Resume a case, then run later catalog cases.
% checkpoint: accepted run_combined_flight_validation MAT path. cfg optional:
% run_dir (new batch directory), water_parallel_workers (default 8),
% resume_certificate (default '', needed only for a reviewed source change).
% Continues the checkpoint case to 1200 s with unchanged physical settings,
% then starts later catalog cases from their own initial state. Earlier cases
% are neither rerun nor declared complete by this wrapper. Physical failure
% or STOP_REQUESTED stops the outer batch as well. Results remain on disk.
if nargin<2, cfg=struct(); end
root=fileparts(fileparts(mfilename('fullpath'))); addpath(root); openloop_setup();
defaults=struct('run_dir','','water_parallel_workers',8,'resume_certificate','');
for name=fieldnames(cfg).'
    assert(isfield(defaults,name{1}),'CombinedBatch:Option','Unknown option %s.',name{1});
    defaults.(name{1})=cfg.(name{1});
end
cfg=defaults;
z=load(checkpoint,'sim','result');
assert(~z.result.failed && z.sim.diagnostics_cumulative_valid, ...
    'CombinedBatch:Checkpoint','An accepted nonfailed checkpoint is required.');
cases=openloop_case_catalog(); first=find(strcmp({cases.id},z.result.case_id));
assert(isscalar(first),'CombinedBatch:Case','Checkpoint case is not in the catalog.');
if z.sim.t_s>=1200, first=first+1; end
assert(first<=numel(cases),'CombinedBatch:Finished','No later cases remain.');
if isempty(cfg.run_dir)
    stamp=char(datetime('now','TimeZone','Asia/Shanghai','Format','yyyyMMdd_HHmmss_SSS'));
    cfg.run_dir=fullfile(root,'calibration_results',['resumed_parallel_' stamp]);
end
assert(~isfolder(cfg.run_dir),'CombinedBatch:Output','Use a new batch directory.');
mkdir(cfg.run_dir); results=cell(numel(cases),1);
for k=first:numel(cases)
    one=struct('t_end_s',1200,'water_parallel_workers',cfg.water_parallel_workers, ...
        'output_dir',fullfile(cfg.run_dir,cases(k).alias));
    if k==first && z.sim.t_s<1200
        one.resume_from=checkpoint; one.resume_certificate=cfg.resume_certificate;
    else
        one.case_id=cases(k).id;
    end
    results{k}=run_combined_flight_validation(one);
    save(fullfile(cfg.run_dir,'test_results.mat'),'results','cases','cfg','checkpoint','-v7');
    if results{k}.failed || results{k}.stopped, break; end
end
outputs=struct('run_dir',cfg.run_dir,'first_catalog_index',first,'results',{results});
end
