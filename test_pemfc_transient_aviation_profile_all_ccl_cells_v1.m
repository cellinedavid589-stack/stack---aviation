%% test_pemfc_transient_aviation_profile_all_ccl_cells_v1.m
% 生成350片单体逐时刻CCL退化输入；本脚本不计算ECSA衰退。
clear; clc;

%% 全局仿真设置
SIMULATION_END_TIME_S = 20 * 60;
SIMULATION_TIME_STEP_S = 1.0;
N_CELL = 350;
CCL_CELL_IDS = 1:N_CELL;

this_dir = fileparts(mfilename('fullpath'));
if ~isempty(this_dir)
    addpath(this_dir);
end

cfg = struct();
cfg.t_end_s = SIMULATION_END_TIME_S;
cfg.dt_s = SIMULATION_TIME_STEP_S;
cfg.n_cell = N_CELL;
cfg.ccl_cell_ids = CCL_CELL_IDS;
cfg.mission_id = 'aviation_BOL_all_CCL_cells_v1';
cfg.output_prefix = 'aviation_BOL_all_CCL_cells';
cfg.output_dir = fullfile(this_dir,'aviation_profile_results');
cfg.save_results = true;
cfg.save_full_history = true;
cfg.save_full_network_state = true;
cfg.progress_interval_s = 10;

expected_n_time = round(cfg.t_end_s/cfg.dt_s) + 1;
expected_n_ccl_row = expected_n_time*numel(cfg.ccl_cell_ids);
fprintf('\n准备生成全堆CCL输入：%d个时间点 × %d片 = %d行。\n', ...
    expected_n_time,numel(cfg.ccl_cell_ids),expected_n_ccl_row);

aviation_result = run_pemfc_transient_aviation_profile_v1(cfg);

assert(isequal(aviation_result.hist.ccl.cell_ids,CCL_CELL_IDS), ...
    '全堆CCL历史的单体编号不完整或顺序错误。');
assert(isequal(size(aviation_result.hist.ccl.V_ccl_rhe_V), ...
    [expected_n_time,N_CELL]), ...
    'hist.ccl.V_ccl_rhe_V的尺寸不是时间点数×350。');
assert(height(aviation_result.ccl_table) == expected_n_ccl_row, ...
    '全堆CCL长表行数不正确。');

fprintf('\n全堆航空BOL数据生成完成。\n');
fprintf('MAT: %s\n',aviation_result.paths.mat);
fprintf('功率/边界CSV: %s\n',aviation_result.paths.stack_csv);
fprintf('350片CCL长表CSV: %s\n',aviation_result.paths.ccl_csv);
