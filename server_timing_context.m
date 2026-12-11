function [out,environment]=server_timing_context(kind,out)
%SERVER_TIMING_CONTEXT Paths and provenance for peripheral server examples.
% kind char label; out optional fresh output directory. Returns absolute
% output directory and machine/Slurm metadata. No solver/model changes.
root=fileparts(mfilename('fullpath'));
addpath(root,fullfile(root,'pemfc_potential'),fullfile(root,'thermal_shared_mean3'), ...
    fullfile(root,'thermal_reference_stage3'),fullfile(root,'thermal_reduction_stage4'));
if isempty(out)
    id=char(java.util.UUID.randomUUID());
    out=fullfile(root,'server_timing','results', ...
        [kind,'_',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS')),'_',id(1:8)]);
end
assert(~exist(out,'file') && ~isfolder(out),'ServerTiming:Exists','Use a fresh output directory: %s',out);
[ok,msg]=mkdir(out); assert(ok,'ServerTiming:Directory','%s',msg);
[ok,info]=fileattrib(out); assert(ok); out=info.Name;
host=getenv('HOSTNAME'); if isempty(host), host=getenv('COMPUTERNAME'); end
if isempty(host)
    [status,host]=system('hostname');
    if status==0, host=strtrim(host); else, host='unavailable'; end
end
environment=struct('created_utc',char(datetime('now','TimeZone','UTC')), ...
    'hostname',host,'platform',computer,'matlab_version',version, ...
    'matlab_release',version('-release'),'client_computational_threads',maxNumCompThreads, ...
    'slurm_job_id',getenv('SLURM_JOB_ID'),'slurm_cpus_per_task',getenv('SLURM_CPUS_PER_TASK'), ...
    'slurm_job_nodelist',getenv('SLURM_JOB_NODELIST'));
fprintf('SERVER_TIMING %s output: %s\n',kind,out);
end
