%% 四类温度-压力稳态工况矩阵测试
% 通过 selected_cases 选择任意一个或多个工况。测试脚本统一保存汇总结果，
% 因此 Pemfc_process 的旧 sensitivity_data_8000 保存功能在此处关闭。

clear;
clc;

%% 用户设置

% selected_cases = [
%     "normal_temp_normal_pressure"
%     "normal_temp_low_pressure"
%     "high_temp_normal_pressure"
%     "high_temp_low_pressure"
% ];

selected_cases = "high_temp_normal_pressure";
config = struct();
config.Q_coolant_L_min = 900;
config.voltage_tol = 8.0e-5;
config.min_outer_iter = 5;
config.max_outer_iter = 200;
config.flow_max_iterations = 30000;
config.use_warm_start_air = true;
config.use_warm_start_hydrogen = true;
config.reuse_coolant_solution = true;
config.residual_warning_limit = 1.0;
config.run_post_output = true;
config.run_compressor = true;
config.verbose_model = false;
config.show_progress = true;
config.hydrogen_progress_interval = 250;

script_path = mfilename('fullpath');
if isempty(script_path)
    stack_dir = pwd;
else
    stack_dir = fileparts(script_path);
end
project_root = fileparts(stack_dir);
addpath(stack_dir);
config.output_dir = fullfile(project_root,'steady_results','extreme_conditions');

%% 工况目录
case_id = [
    "normal_temp_normal_pressure"
    "normal_temp_low_pressure"
    "high_temp_normal_pressure"
    "high_temp_low_pressure"
];
%default
% T_in_C = [75;75;95;95];
% T_coolant_in_C = [75;75;92;92];
% T_initial_C = [80;80;95;95];
% P_cathode_kPa = [202.65;100;202.65;100];
% RH_cathode = repmat(0.6,4,1);
% RH_anode = repmat(0.6,4,1);
% Stoich_air = repmat(1.4,4,1);
% Stoich_hyd = repmat(1.4,4,1);

T_in_C = [75;75;90;90];
T_coolant_in_C = [75;75;88;88];
T_initial_C = [80;80;90;90];
P_cathode_kPa = [202.65;110;202.65;110];
RH_cathode = repmat(0.6,4,1);
RH_anode   = repmat(0.6,4,1);
Stoich_air = repmat(1.4,4,1);
Stoich_hyd = repmat(1.4,4,1);
I_A_m2 = [10000;6000;10000;6000];

case_catalog = table(case_id,I_A_m2,T_in_C,T_coolant_in_C,T_initial_C,P_cathode_kPa, ...
    RH_cathode,RH_anode,Stoich_air,Stoich_hyd);

selected_cases = strip(string(selected_cases(:)));
if isempty(selected_cases)
    error('PemfcSteadyTest:NoCasesSelected','selected_cases 至少需要包含一个工况。');
end
if numel(unique(selected_cases)) ~= numel(selected_cases)
    error('PemfcSteadyTest:DuplicateCases','selected_cases 中存在重复工况。');
end
[known_cases,case_rows] = ismember(selected_cases,case_catalog.case_id);
if any(~known_cases)
    error('PemfcSteadyTest:UnknownCase','未知工况: %s',char(strjoin(selected_cases(~known_cases),', ')));
end
selected_catalog = case_catalog(case_rows,:);

if ~exist(config.output_dir,'dir')
    mkdir(config.output_dir);
end

%% 逐工况运行
row_template = struct( ...
    'case_id',"", ...
    'I_A_m2',NaN, ...
    'T_in_C',NaN, ...
    'T_coolant_in_C',NaN, ...
    'T_initial_C',NaN, ...
    'P_cathode_kPa',NaN, ...
    'P_cathode_atm',NaN, ...
    'RH_cathode',NaN, ...
    'RH_anode',NaN, ...
    'Stoich_air',NaN, ...
    'Stoich_hyd',NaN, ...
    'status',"", ...
    'solver_status',"", ...
    'elapsed_s',NaN, ...
    'outer_iterations',NaN, ...
    'final_voltage_error',NaN, ...
    'air_iterations',NaN, ...
    'air_final_error',NaN, ...
    'air_stop_reason',"", ...
    'hydrogen_iterations',NaN, ...
    'hydrogen_final_error',NaN, ...
    'hydrogen_stop_reason',"", ...
    'coolant_iterations',NaN, ...
    'coolant_final_error',NaN, ...
    'coolant_stop_reason',"", ...
    'air_warm_started',false, ...
    'hydrogen_warm_started',false, ...
    'coolant_reused',false, ...
    'air_final_residual',NaN, ...
    'hydrogen_final_residual',NaN, ...
    'coolant_final_residual',NaN, ...
    'air_residual_warning',false, ...
    'hydrogen_residual_warning',false, ...
    'coolant_residual_warning',false, ...
    'air_fallback_to_cold',false, ...
    'hydrogen_fallback_to_cold',false, ...
    'air_total_iterations',0, ...
    'hydrogen_total_iterations',0, ...
    'coolant_total_iterations',0, ...
    'CV_V',NaN, ...
    'T_max_C',NaN, ...
    'Outpower_net_W',NaN, ...
    'Lamda_min',NaN, ...
    'S_max',NaN, ...
    'Q_cathode_in_kg_s',NaN, ...
    'eff_ac',NaN, ...
    'error_identifier',"", ...
    'error_message',"");

summary_rows = repmat(row_template,height(selected_catalog),1);
detail_template = struct('input',struct(),'outputs',struct(),'diagnostics',struct(),'error',struct());
case_details = repmat(detail_template,height(selected_catalog),1);

fprintf('开始稳态极端工况矩阵测试，共 %d 个工况。\n',height(selected_catalog));
for k = 1:height(selected_catalog)
    case_data = selected_catalog(k,:);
    case_name = case_data.case_id(1);
    P_cathode_atm = case_data.P_cathode_kPa(1)/101.325;

    row = row_template;
    row.case_id = case_name;
    row.I_A_m2 = case_data.I_A_m2(1);
    row.T_in_C = case_data.T_in_C(1);
    row.T_coolant_in_C = case_data.T_coolant_in_C(1);
    row.T_initial_C = case_data.T_initial_C(1);
    row.P_cathode_kPa = case_data.P_cathode_kPa(1);
    row.P_cathode_atm = P_cathode_atm;
    row.RH_cathode = case_data.RH_cathode(1);
    row.RH_anode = case_data.RH_anode(1);
    row.Stoich_air = case_data.Stoich_air(1);
    row.Stoich_hyd = case_data.Stoich_hyd(1);

    pemfc_options = struct();
    pemfc_options.T_air_in = case_data.T_in_C(1)+273.15;
    pemfc_options.T_hyd_in = case_data.T_in_C(1)+273.15;
    pemfc_options.T_coolant_in = case_data.T_coolant_in_C(1)+273.15;
    pemfc_options.T_initial = case_data.T_initial_C(1)+273.15;
    pemfc_options.RH_anode = case_data.RH_anode(1);
    pemfc_options.Stoich_hyd_in = case_data.Stoich_hyd(1);
    pemfc_options.voltage_tol = config.voltage_tol;
    pemfc_options.min_outer_iter = config.min_outer_iter;
    pemfc_options.max_outer_iter = config.max_outer_iter;
    pemfc_options.flow_options = struct( ...
        'max_iterations',config.flow_max_iterations, ...
        'verbose',config.verbose_model, ...
        'use_warm_start_air',config.use_warm_start_air, ...
        'use_warm_start_hydrogen',config.use_warm_start_hydrogen, ...
        'reuse_coolant_solution',config.reuse_coolant_solution, ...
        'residual_warning_limit',config.residual_warning_limit, ...
        'progress',config.show_progress, ...
        'progress_interval',config.hydrogen_progress_interval);
    pemfc_options.save_results = false;
    pemfc_options.case_tag = char(case_name);
    pemfc_options.enable_post_output = config.run_post_output;
    pemfc_options.enable_compressor = config.run_compressor;
    pemfc_options.on_nonconvergence = 'return';
    pemfc_options.verbose = config.verbose_model;
    pemfc_options.progress = config.show_progress;

    case_details(k).input = struct( ...
        'case_id',case_name, ...
        'I_A_m2',case_data.I_A_m2(1), ...
        'Q_coolant_L_min',config.Q_coolant_L_min, ...
        'RH_cathode',case_data.RH_cathode(1), ...
        'RH_anode',case_data.RH_anode(1), ...
        'Stoich_air',case_data.Stoich_air(1), ...
        'Stoich_hyd',case_data.Stoich_hyd(1), ...
        'T_in_C',case_data.T_in_C(1), ...
        'T_coolant_in_C',case_data.T_coolant_in_C(1), ...
        'T_initial_C',case_data.T_initial_C(1), ...
        'P_cathode_kPa',case_data.P_cathode_kPa(1), ...
        'P_cathode_atm',P_cathode_atm, ...
        'options',pemfc_options);

    fprintf(['[%d/%d] %s: I=%.0f A/m^2, T_gas_in=%.1f C, T_coolant_in=%.1f C, P_ca=%.2f kPa, ', ...
        'RH_ca=%.2f, RH_an=%.2f, Stoich_air=%.2f, Stoich_hyd=%.2f ...\n'], ...
        k,height(selected_catalog),char(case_name),case_data.I_A_m2(1),case_data.T_in_C(1),case_data.T_coolant_in_C(1),case_data.P_cathode_kPa(1), ...
        case_data.RH_cathode(1),case_data.RH_anode(1),case_data.Stoich_air(1),case_data.Stoich_hyd(1));
    case_timer = tic;
    try
        [CV_V,T_max,Outpower_net,Lamda_min,S_max,Q_cathode_in,eff_ac,diagnostics] = ...
            Pemfc_process(case_data.I_A_m2(1),P_cathode_atm,config.Q_coolant_L_min, ...
            case_data.RH_cathode(1),case_data.Stoich_air(1),pemfc_options);

        outputs = struct( ...
            'CV_V',CV_V, ...
            'T_max_C',T_max, ...
            'Outpower_net_W',Outpower_net, ...
            'Lamda_min',Lamda_min, ...
            'S_max',S_max, ...
            'Q_cathode_in_kg_s',Q_cathode_in, ...
            'eff_ac',eff_ac);
        case_details(k).outputs = outputs;
        case_details(k).diagnostics = diagnostics;

        row.solver_status = string(diagnostics.status);
        row.outer_iterations = diagnostics.outer_iterations;
        row.final_voltage_error = diagnostics.final_voltage_error;
        row = add_flow_summary(row,diagnostics);
        row.CV_V = CV_V;
        row.T_max_C = T_max;
        row.Outpower_net_W = Outpower_net;
        row.Lamda_min = Lamda_min;
        row.S_max = S_max;
        row.Q_cathode_in_kg_s = Q_cathode_in;
        row.eff_ac = eff_ac;

        output_vector = [CV_V,T_max,Outpower_net,Lamda_min,S_max,Q_cathode_in,eff_ac];
        if diagnostics.converged && diagnostics.valid_outputs && ...
                isreal(output_vector) && all(isfinite(output_vector))
            row.status = "PASS";
        elseif ~diagnostics.converged
            row.status = "NONCONVERGED";
        else
            row.status = "ERROR";
            row.error_identifier = "PemfcSteadyTest:InvalidOutputs";
            row.error_message = "稳态循环已收敛，但完整性能输出无效或相关后处理被关闭。";
        end
    catch ME
        row.status = "ERROR";
        row.solver_status = "exception";
        row.error_identifier = string(ME.identifier);
        row.error_message = string(ME.message);
        case_details(k).error = struct('identifier',ME.identifier,'message',ME.message,'stack',{ME.stack});
    end
    row.elapsed_s = toc(case_timer);
    summary_rows(k) = row;
    fprintf('      %s, %.2f s, solver_status=%s\n',char(row.status),row.elapsed_s,char(row.solver_status));
end

%% 保存和显示汇总
summary_table = struct2table(summary_rows);
timestamp = char(datetime('now','Format','yyyyMMdd_HHmmss'));
mat_path = fullfile(config.output_dir,['steady_extreme_conditions_',timestamp,'.mat']);
csv_path = fullfile(config.output_dir,['steady_extreme_conditions_',timestamp,'.csv']);
save(mat_path,'config','selected_cases','case_catalog','selected_catalog','summary_table','case_details');
writetable(summary_table,csv_path);
plot_pemfc_steady_extreme_conditions_v1();
fprintf('\n=== 四工况状态矩阵 ===\n');
for k = 1:height(case_catalog)
    result_index = find(summary_table.case_id == case_catalog.case_id(k),1);
    if isempty(result_index)
        case_status = "NOT_SELECTED";
    else
        case_status = summary_table.status(result_index);
    end
    fprintf('%-38s I=%6.0f A/m^2  %s\n',char(case_catalog.case_id(k)), ...
        case_catalog.I_A_m2(k),char(case_status));
end
fprintf('MAT: %s\n',mat_path);
fprintf('CSV: %s\n',csv_path);

function row = add_flow_summary(row,diagnostics)
row = copy_flow_info(row,diagnostics,'air');
row = copy_flow_info(row,diagnostics,'hydrogen');
row = copy_flow_info(row,diagnostics,'coolant');
end

function row = copy_flow_info(row,diagnostics,flow_name)
if ~isfield(diagnostics,'flow') || ~isfield(diagnostics.flow,flow_name) || isempty(diagnostics.flow.(flow_name))
    return
end
all_info = diagnostics.flow.(flow_name);
info = all_info(end);
row.([flow_name,'_iterations']) = info.iterations;
row.([flow_name,'_final_error']) = info.final_error;
row.([flow_name,'_stop_reason']) = string(info.stop_reason);
row.([flow_name,'_final_residual']) = info.final_residual;
row.([flow_name,'_residual_warning']) = info.residual_warning;
row.([flow_name,'_total_iterations']) = sum([all_info.iterations]);
if (strcmp(flow_name,'air') || strcmp(flow_name,'hydrogen')) && isfield(all_info,'fallback_to_cold')
    row.([flow_name,'_fallback_to_cold']) = any([all_info.fallback_to_cold]);
end
if strcmp(flow_name,'air') || strcmp(flow_name,'hydrogen')
    row.([flow_name,'_warm_started']) = any([all_info.warm_started]);
elseif strcmp(flow_name,'coolant') && isfield(all_info,'reused')
    row.coolant_reused = any([all_info.reused]);
end
end
