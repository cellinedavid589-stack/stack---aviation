function result = run_pemfc_short_ramp_baseline_v1(cfg,options,j_A_m2_fn)
%RUN_PEMFC_SHORT_RAMP_BASELINE_V1 Peripheral execution, log and raw MAT save.
% Inputs: scalar cfg/options from test_pemfc_transient_short_ramp_baseline_v1;
% j_A_m2_fn(t_s) returns current density in A/m2. All pressures are Pa(abs),
% temperatures K; Q_coolant_L_min deliberately follows the legacy interface.
% Output: scalar result with final state, time-by-space hist, runtime and
% export paths/tables. The core owns initialization, state and cache updates.
% A unique output directory prevents overwrites. Raw results are saved before
% export. On error, failure.mat/txt retain the stage, exception stack, last
% warning and available results; rethrow preserves the original failure.
% No partial state/hist is available if the existing core aborts internally.

addpath(fileparts(mfilename('fullpath')));
if ~exist(cfg.output_root,'dir'), mkdir(cfg.output_root); end
stamp = char(datetime('now','TimeZone','Asia/Shanghai', ...
    'Format','yyyyMMdd_HHmmss_SSS'));
output_dir = fullfile(cfg.output_root,['short_ramp_' stamp]);
assert(~exist(output_dir,'dir'),'Baseline output directory already exists.');
mkdir(output_dir);
diary(fullfile(output_dir,'run.log'));
log_cleanup = onCleanup(@() diary('off'));
runtime.started_at = char(datetime('now','TimeZone','Asia/Shanghai'));
runtime.matlab_version = version;
runtime.release = version('-release');
runtime.computer = computer;
runtime.matlab_root = matlabroot;
runtime.products = ver;
runtime.warning_settings = warning;
runtime.processor = getenv('PROCESSOR_IDENTIFIER');
runtime.logical_processors = getenv('NUMBER_OF_PROCESSORS');
runtime.status = 'started';
runtime.solver_elapsed_s = NaN;
result = struct('config',cfg,'options',options,'runtime',runtime, ...
    'output_dir',output_dir);
save(fullfile(output_dir,'configuration.mat'),'cfg','options', ...
    'j_A_m2_fn','runtime');
fprintf('Short ramp baseline: %d cells, dt=%g s, end=%g s\n', ...
    cfg.n_cell,cfg.dt_s,cfg.t_end_s);
fprintf('Output: %s\nMATLAB: %s\n',output_dir,version);
run_timer = tic;
stage = 'solver (initialization or time stepping; see exception/log context)';
lastwarn('');
try
    [~,~,~,~,~,~,~,state,hist] = Pemfc_process_transient_legacy_v1( ...
        j_A_m2_fn,cfg.P_cathode_Pa,cfg.P_anode_Pa, ...
        cfg.Q_coolant_L_min,cfg.RH_cathode,cfg.RH_anode, ...
        cfg.stoich_air,cfg.stoich_hyd,cfg.t_end_s,cfg.dt_s,options);
    result.runtime.solver_elapsed_s = toc(run_timer);
    result.runtime.status = 'solver_completed';
    [result.runtime.last_warning_message,result.runtime.last_warning_id] = lastwarn;
    result.state = state;
    result.hist = hist;
    result.j_A_m2 = j_A_m2_fn(hist.t(:));
    stage = 'raw MAT save';
    save(fullfile(output_dir,'baseline_raw.mat'),'result','-v7.3');
    stage = 'CSV and PNG export';
    result.exports = export_pemfc_short_ramp_baseline_v1(result);
    result.runtime.status = 'completed';
    result.runtime.finished_at = char(datetime('now','TimeZone','Asia/Shanghai'));
    result.runtime.elapsed_through_export_s = toc(run_timer);
    save(fullfile(output_dir,'baseline.mat'),'result','-v7.3');
    fprintf('Completed: solver %.3f s; through CSV/PNG export %.3f s.\n', ...
        result.runtime.solver_elapsed_s,result.runtime.elapsed_through_export_s);
    fprintf('Final MAT: %s\n',fullfile(output_dir,'baseline.mat'));
catch exception
    failure.stage = stage;
    failure.identifier = exception.identifier;
    failure.message = exception.message;
    failure.stack = exception.stack;
    failure.report = getReport(exception,'extended','hyperlinks','off');
    failure.elapsed_s = toc(run_timer);
    [failure.last_warning_message,failure.last_warning_id] = lastwarn;
    result.runtime.status = 'failed';
    save(fullfile(output_dir,'failure.mat'),'result','failure','-v7.3');
    fid = fopen(fullfile(output_dir,'failure.txt'),'w','n','UTF-8');
    if fid >= 0
        fprintf(fid,'Stage: %s\nElapsed: %.3f s\n%s\n', ...
            stage,failure.elapsed_s,failure.report);
        fclose(fid);
    end
    fprintf(2,'Failure retained in %s\n%s\n',output_dir,failure.report);
    rethrow(exception);
end
end
