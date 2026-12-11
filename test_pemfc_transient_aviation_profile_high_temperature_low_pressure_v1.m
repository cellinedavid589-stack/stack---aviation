%% test_pemfc_transient_aviation_profile_high_temperature_low_pressure_v1.m
% 20 min航空飞行剖面高温低压极端工况；不计算ECSA衰退。

clear; clc;

%% 全局仿真时间设置
SIMULATION_END_TIME_S = 20 * 60;
SIMULATION_TIME_STEP_S = 1.0;

this_dir = fileparts(mfilename('fullpath'));
if ~isempty(this_dir)
    addpath(this_dir);
end

cfg = struct();
cfg.t_end_s = SIMULATION_END_TIME_S;
cfg.dt_s = SIMULATION_TIME_STEP_S;

% 高温低压极端工况：阳/阴极相对基准剖面均降低80 kPa，保持20 kPa压差。
cfg.P_anode_initial_Pa = 190e3;
cfg.P_cathode_initial_Pa = 170e3;
cfg.P_anode_cruise_Pa = 130e3;
cfg.P_cathode_cruise_Pa = 110e3;
cfg.T_air_in_K = 90 + 273.15;
cfg.T_hyd_in_K = 90 + 273.15;
cfg.T_initial_K = 90 + 273.15;
cfg.T_coolant_in_K = 85 + 273.15;
cfg.RH_cathode = 0.6;
cfg.RH_anode = 0.6;
cfg.stoich_air = 1.4;
cfg.stoich_hyd = 1.4;
cfg.Q_coolant_L_min = 900;

% 独立保存，避免与基准航空工况混淆。
cfg.mission_id = 'aviation_HTLP_BOL_v1';
cfg.output_prefix = 'aviation_HTLP_BOL';
cfg.output_dir = fullfile(this_dir,'aviation_profile_results', ...
    'high_temperature_low_pressure');
cfg.save_results = true;
cfg.save_full_history = true;
cfg.save_full_network_state = true;
cfg.progress_interval_s = 10;

aviation_result = run_pemfc_transient_aviation_profile_v1(cfg);

fprintf('\n航空飞行剖面高温低压极端工况仿真完成。\n');
fprintf('MAT: %s\n',aviation_result.paths.mat);
fprintf('功率/边界CSV: %s\n',aviation_result.paths.stack_csv);
fprintf('CCL CSV: %s\n',aviation_result.paths.ccl_csv);
