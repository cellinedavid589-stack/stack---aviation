%% run_aviation_ccl_coupled_default_v1.m
% 默认正式航空工况—CCL衰退分批弱耦合执行脚本。
% 本脚本会启动 40 个 degradation mission 的完整计算。

clear; clc;

this_dir = fileparts(mfilename('fullpath'));
if ~isempty(this_dir)
    addpath(this_dir,'-begin');
end

cfg = struct();
cfg.total_degradation_missions = 40;
cfg.coupling_interval_missions = 10;
cfg.ccl_checkpoint_interval_missions = 1;
cfg.n_cell = 350;
cfg.aviation_t_end_s = 1200;
cfg.aviation_dt_s = 1;
cfg.aviation_progress_interval_s = 10;
cfg.aviation_save_full_network_state = false;
cfg.ccl_param_overrides = struct();
cfg.n_workers = [];
cfg.operating_condition_id = 'normal_temp_normal_pressure';
cfg.output_root = fullfile(this_dir,'coupled_runs');
cfg.run_id = '';
cfg.resume_run_dir = '';

fprintf('\n准备启动航空—CCL默认耦合运行：\n');
fprintf('  degradation missions: %d\n', ...
    cfg.total_degradation_missions);
fprintf('  coupling interval:    %d missions\n', ...
    cfg.coupling_interval_missions);
fprintf('  CCL checkpoint:       every %d mission\n', ...
    cfg.ccl_checkpoint_interval_missions);
fprintf('  cells:                %d\n',cfg.n_cell);
fprintf('  operating condition:  %s\n',cfg.operating_condition_id);
fprintf('  aviation mission:     %.0f s, dt = %.0f s\n', ...
    cfg.aviation_t_end_s,cfg.aviation_dt_s);
fprintf('  output root:          %s\n\n',cfg.output_root);

coupled_result = run_aviation_ccl_coupled_v1(cfg);

fprintf('\n航空—CCL耦合运行完成。\n');
fprintf('运行目录: %s\n',coupled_result.run_dir);
fprintf('完成 degradation missions: %d\n', ...
    coupled_result.checkpoint.completed_degradation_missions);
