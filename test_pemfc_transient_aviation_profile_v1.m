%% test_pemfc_transient_aviation_profile_v1.m
% 20 min航空飞行剖面BOL数据生成；不计算ECSA衰退。

clear; clc;

%% 全局仿真时间设置：修改这里即可缩短或延长本次运行
SIMULATION_END_TIME_S = 20 * 60;
SIMULATION_TIME_STEP_S = 1.0;

this_dir = fileparts(mfilename('fullpath'));
if ~isempty(this_dir)
    addpath(this_dir);
end

cfg = struct();
cfg.t_end_s = SIMULATION_END_TIME_S;
cfg.dt_s = SIMULATION_TIME_STEP_S;
cfg.output_dir = fullfile(this_dir,'aviation_profile_results');
cfg.save_results = true;
cfg.save_full_history = true;
cfg.save_full_network_state = true;
cfg.progress_interval_s = 10;
cfg.ccl_cell_ids = [1 40 80 120 160 175 220 265 310 350];

aviation_result = run_pemfc_transient_aviation_profile_v1(cfg);

fprintf('\n航空飞行剖面BOL仿真完成。\n');
fprintf('MAT: %s\n',aviation_result.paths.mat);
fprintf('功率/边界CSV: %s\n',aviation_result.paths.stack_csv);
fprintf('CCL CSV: %s\n',aviation_result.paths.ccl_csv);
