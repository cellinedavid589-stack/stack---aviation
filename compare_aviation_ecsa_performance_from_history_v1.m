function result = compare_aviation_ecsa_performance_from_history_v1( ...
    history_mat_file, ecsa_retention_factor, options)
%COMPARE_AVIATION_ECSA_PERFORMANCE_FROM_HISTORY_V1 离线映射ECSA衰退后的航空性能。
%
% 本函数不重新运行流动、热和水管理模型，而是冻结BOL历史状态，仅根据
% ECSA对阴极交换电流密度的影响，逐时、逐片修正阴极活化过电位：
%
%   delta_eta_c = R*T/(4*alpha_c*F) * log(f_ECSA_BOL/f_ECSA_aged)
%   V_cell_aged = V_cell_BOL - delta_eta_c
%
% 输入：
%   history_mat_file       航空BOL历史MAT文件。
%   ecsa_retention_factor  衰退后的ECSA保有率；可为标量或逐片向量。
%   options                可选标量结构体，支持字段：
%       output_dir         输出目录，默认位于历史文件旁的
%                          ecsa_performance_comparison文件夹。
%       output_prefix      输出文件名前缀，默认由历史文件名生成。
%       save_results       是否保存MAT/CSV，默认true。
%       make_figure        是否生成对比图，默认true。
%       figure_visible     图窗是否可见，默认false。
%
% 无输入调用时，使用当前20 min航空BOL历史和40任务后的ECSA保有率：
%   result = compare_aviation_ecsa_performance_from_history_v1();
%
% 指定输入示例：
%   result = compare_aviation_ecsa_performance_from_history_v1( ...
%       'aviation_profile_results/aviation_BOL_1200s_dt_1_20260811_071302.mat', ...
%       0.685221179543769);
%
% 说明：
%   1. ecsa_retention_factor是相对于BOL的无量纲保有率，不是绝对ECSA。
%   2. 本函数只计算ECSA的直接电化学影响，不包含温度、含水量、流量和
%      压力对电压变化的二次反馈。
%   3. 当前工作区间已用第175片保存的完整acosh公式进行误差校验。

this_dir = fileparts(mfilename('fullpath'));
if nargin < 1 || isempty(history_mat_file)
    history_mat_file = fullfile(this_dir,'aviation_profile_results', ...
        'aviation_BOL_1200s_dt_1_20260811_071302.mat');
end
if nargin < 2 || isempty(ecsa_retention_factor)
    ecsa_retention_factor = 0.685221179543769;
end
if nargin < 3 || isempty(options)
    options = struct();
end

history_mat_file = normalize_file_path(history_mat_file);
options = normalize_options(options,history_mat_file);

fprintf('\n=== Aviation ECSA offline performance mapping ===\n');
fprintf('History MAT: %s\n',history_mat_file);

data = load(history_mat_file,'hist','stack_table');
validate_history_payload(data,history_mat_file);

% 只保留离线映射需要的数组，避免在内存中长期保存完整流动网络历史。
t_s = data.hist.t(:);
V_cell_BOL_V = data.hist.V;
T_mea_K = data.hist.T_mea;
ccl_history = data.hist.ccl;
stack_table = data.stack_table;
clear data

[n_time,n_cell] = size(V_cell_BOL_V);
validate_history_dimensions(t_s,V_cell_BOL_V,T_mea_K,stack_table);
ecsa_factor_cell = normalize_ecsa_factor(ecsa_retention_factor,n_cell);

R_gas = 8.314;
Farad = 96487;
alpha_c = 0.5;

% 每片使用自身的历史温度；ECSA因子可以统一，也可以按片给定。
log_ecsa_ratio = log(1 ./ ecsa_factor_cell(:).');
delta_eta_c_V = R_gas .* T_mea_K ./ (4*alpha_c*Farad) .* ...
    repmat(log_ecsa_ratio,n_time,1);
V_cell_aged_V = V_cell_BOL_V - delta_eta_c_V;

I_system_A = required_table_column(stack_table,'I_system_A');
V_stack_BOL_V = sum(V_cell_BOL_V,2);
V_stack_aged_V = sum(V_cell_aged_V,2);
P_stack_BOL_W = required_table_column(stack_table,'P_stack_W');
P_stack_aged_W = I_system_A .* V_stack_aged_V;

P_coolant_pump_W = optional_table_column( ...
    stack_table,'P_coolant_pump_W',n_time,0);
P_compressor_W = optional_table_column( ...
    stack_table,'P_compressor_W',n_time,0);
P_net_BOL_W = optional_table_column( ...
    stack_table,'P_net_W',n_time, ...
    P_stack_BOL_W-P_coolant_pump_W-P_compressor_W);
P_net_aged_W = P_stack_aged_W-P_coolant_pump_W-P_compressor_W;

P_stack_loss_W = P_stack_BOL_W-P_stack_aged_W;
P_net_loss_W = P_net_BOL_W-P_net_aged_W;
P_stack_loss_pct = safe_percent(P_stack_loss_W,P_stack_BOL_W);
P_net_loss_pct = safe_percent(P_net_loss_W,P_net_BOL_W);

flight_phase = optional_phase_column(stack_table,n_time);
i_current_A_cm2 = optional_table_column( ...
    stack_table,'i_current_A_cm2',n_time,NaN);
comparison_table = table( ...
    t_s,flight_phase,i_current_A_cm2, ...
    V_stack_BOL_V,V_stack_aged_V,V_stack_BOL_V-V_stack_aged_V, ...
    mean(V_cell_BOL_V,2),mean(V_cell_aged_V,2), ...
    min(V_cell_BOL_V,[],2),min(V_cell_aged_V,[],2), ...
    max(V_cell_BOL_V,[],2),max(V_cell_aged_V,[],2), ...
    P_stack_BOL_W,P_stack_aged_W,P_stack_loss_W,P_stack_loss_pct, ...
    P_net_BOL_W,P_net_aged_W,P_net_loss_W,P_net_loss_pct, ...
    'VariableNames',{ ...
    't_s','flight_phase','i_current_A_cm2', ...
    'V_stack_BOL_V','V_stack_aged_V','V_stack_loss_V', ...
    'V_cell_mean_BOL_V','V_cell_mean_aged_V', ...
    'V_cell_min_BOL_V','V_cell_min_aged_V', ...
    'V_cell_max_BOL_V','V_cell_max_aged_V', ...
    'P_stack_BOL_W','P_stack_aged_W','P_stack_loss_W','P_stack_loss_pct', ...
    'P_net_BOL_W','P_net_aged_W','P_net_loss_W','P_net_loss_pct'});

validation = validate_tafel_mapping_against_saved_ccl( ...
    ccl_history,T_mea_K,delta_eta_c_V,ecsa_factor_cell, ...
    R_gas,Farad,alpha_c);
summary = build_summary(t_s,V_cell_BOL_V,V_cell_aged_V, ...
    delta_eta_c_V,comparison_table,ecsa_factor_cell,validation, ...
    I_system_A,V_stack_BOL_V,P_stack_BOL_W);

paths = build_output_paths(options,history_mat_file,ecsa_factor_cell);
result = struct( ...
    'source_history_mat',history_mat_file, ...
    'method','frozen_history_cellwise_tafel_ecsa_mapping', ...
    'ECSA_factor_cell',ecsa_factor_cell, ...
    't_s',t_s, ...
    'V_cell_BOL_V',V_cell_BOL_V, ...
    'delta_eta_c_V',delta_eta_c_V, ...
    'V_cell_aged_V',V_cell_aged_V, ...
    'comparison_table',comparison_table, ...
    'summary',summary, ...
    'paths',paths);

if options.save_results
    ensure_output_directory(options.output_dir);
    save(paths.mat,'result','-v7.3');
    writetable(comparison_table,paths.csv);
end
if options.make_figure
    create_power_comparison_figure( ...
        comparison_table,ecsa_factor_cell,summary,paths,options);
    create_power_loss_figure(comparison_table,summary,paths,options);
end

print_summary(summary,validation,paths,options);
end

function path_value = normalize_file_path(path_value)
if isstring(path_value) && isscalar(path_value)
    path_value = char(path_value);
end
if ~ischar(path_value) || isempty(path_value)
    error('PemfcECSACompare:InvalidHistoryPath', ...
        'history_mat_file must be a nonempty character vector or string scalar.');
end
if exist(path_value,'file') ~= 2
    error('PemfcECSACompare:HistoryNotFound', ...
        'History MAT file does not exist: %s',path_value);
end
path_value = char(java.io.File(path_value).getCanonicalPath());
end

function options = normalize_options(options,history_mat_file)
if ~isstruct(options) || ~isscalar(options)
    error('PemfcECSACompare:InvalidOptions','options must be a scalar struct.');
end
[history_dir,history_name] = fileparts(history_mat_file);
defaults = struct( ...
    'output_dir',fullfile(history_dir,'ecsa_performance_comparison'), ...
    'output_prefix',[history_name '_ECSA_compare'], ...
    'save_results',true, ...
    'make_figure',true, ...
    'figure_visible',false);
names = fieldnames(options);
for i = 1:numel(names)
    if ~isfield(defaults,names{i})
        error('PemfcECSACompare:UnknownOption', ...
            'Unknown options field: %s.',names{i});
    end
    defaults.(names{i}) = options.(names{i});
end
options = defaults;
options.output_dir = char(string(options.output_dir));
options.output_prefix = char(string(options.output_prefix));
options.save_results = validate_logical_scalar(options.save_results,'save_results');
options.make_figure = validate_logical_scalar(options.make_figure,'make_figure');
options.figure_visible = validate_logical_scalar( ...
    options.figure_visible,'figure_visible');
if isempty(options.output_dir) || isempty(options.output_prefix)
    error('PemfcECSACompare:InvalidOutput', ...
        'output_dir and output_prefix must be nonempty.');
end
end

function value = validate_logical_scalar(value,name)
if ~(islogical(value) || isnumeric(value)) || ~isscalar(value) || ...
        ~isreal(value) || ~isfinite(value)
    error('PemfcECSACompare:InvalidOption', ...
        'options.%s must be a logical scalar.',name);
end
value = logical(value);
end

function validate_history_payload(data,history_mat_file)
if ~isfield(data,'hist') || ~isstruct(data.hist)
    error('PemfcECSACompare:MissingHistory', ...
        'MAT file does not contain a valid hist struct: %s',history_mat_file);
end
required_hist = {'t','V','T_mea','ccl'};
for i = 1:numel(required_hist)
    if ~isfield(data.hist,required_hist{i})
        error('PemfcECSACompare:MissingHistoryField', ...
            'hist.%s is missing from %s.',required_hist{i},history_mat_file);
    end
end
if ~isfield(data,'stack_table') || ~istable(data.stack_table)
    error('PemfcECSACompare:MissingStackTable', ...
        'MAT file does not contain a valid stack_table.');
end
end

function validate_history_dimensions(t_s,V,T,stack_table)
[n_time,n_cell] = size(V);
if n_time < 2 || n_cell < 1 || numel(t_s) ~= n_time
    error('PemfcECSACompare:InvalidVoltageHistory', ...
        'hist.t and hist.V dimensions are inconsistent.');
end
if ~isequal(size(T),size(V))
    error('PemfcECSACompare:InvalidTemperatureHistory', ...
        'hist.T_mea must have the same dimensions as hist.V.');
end
if height(stack_table) ~= n_time
    error('PemfcECSACompare:InvalidStackTable', ...
        'stack_table height must equal the number of history time points.');
end
if any(~isfinite(t_s)) || any(diff(t_s) <= 0)
    error('PemfcECSACompare:InvalidTime', ...
        'History time must be finite and strictly increasing.');
end
if ~isreal(V) || any(~isfinite(V),'all')
    error('PemfcECSACompare:InvalidVoltageHistory', ...
        'hist.V must contain finite real values.');
end
if ~isreal(T) || any(~isfinite(T),'all') || any(T <= 0,'all')
    error('PemfcECSACompare:InvalidTemperatureHistory', ...
        'hist.T_mea must contain positive finite real values in kelvin.');
end
end

function factor = normalize_ecsa_factor(value,n_cell)
if isscalar(value)
    factor = repmat(value,n_cell,1);
elseif isnumeric(value) && numel(value) == n_cell
    factor = value(:);
else
    error('PemfcECSACompare:InvalidECSAFactor', ...
        'ECSA retention must be a scalar or contain one value per cell.');
end
if ~isnumeric(factor) || ~isreal(factor) || any(~isfinite(factor)) || ...
        any(factor <= 0) || any(factor > 1)
    error('PemfcECSACompare:InvalidECSAFactor', ...
        'ECSA retention values must be real, finite, and in the interval (0,1].');
end
end

function values = required_table_column(tbl,name)
if ~ismember(name,tbl.Properties.VariableNames)
    error('PemfcECSACompare:MissingStackColumn', ...
        'stack_table.%s is required.',name);
end
values = tbl.(name)(:);
if ~isnumeric(values) || any(~isfinite(values))
    error('PemfcECSACompare:InvalidStackColumn', ...
        'stack_table.%s must contain finite numeric values.',name);
end
end

function values = optional_table_column(tbl,name,n_time,default_value)
if ismember(name,tbl.Properties.VariableNames)
    values = tbl.(name)(:);
else
    if isscalar(default_value)
        values = repmat(default_value,n_time,1);
    else
        values = default_value(:);
    end
end
if numel(values) ~= n_time || ~isnumeric(values) || ...
        any(~isfinite(values) & ~isnan(values))
    error('PemfcECSACompare:InvalidStackColumn', ...
        'stack_table.%s has invalid values or dimensions.',name);
end
end

function phase = optional_phase_column(tbl,n_time)
if ismember('flight_phase',tbl.Properties.VariableNames)
    phase = tbl.flight_phase;
else
    phase = repmat("unknown",n_time,1);
end
if numel(phase) ~= n_time
    error('PemfcECSACompare:InvalidFlightPhase', ...
        'stack_table.flight_phase has an invalid length.');
end
end

function values = safe_percent(numerator,denominator)
values = NaN(size(numerator));
valid = abs(denominator) > eps(max(abs(denominator)));
values(valid) = 100 .* numerator(valid) ./ denominator(valid);
end

function validation = validate_tafel_mapping_against_saved_ccl( ...
    ccl,T_mea_K,delta_eta_c_V,ecsa_factor,R_gas,Farad,alpha_c)
validation = struct( ...
    'available',false, ...
    'cell_ids',[], ...
    'max_abs_error_V',NaN, ...
    'mean_abs_error_V',NaN, ...
    'max_relative_error_pct',NaN);
required = {'cell_ids','eta_c_V'};
if ~isstruct(ccl) || ~all(isfield(ccl,required))
    return;
end
cell_ids = ccl.cell_ids(:).';
eta_c_BOL = ccl.eta_c_V;
if size(eta_c_BOL,1) ~= size(T_mea_K,1) || ...
        size(eta_c_BOL,2) ~= numel(cell_ids) || ...
        any(cell_ids < 1) || any(cell_ids > size(T_mea_K,2))
    return;
end
K = R_gas .* T_mea_K(:,cell_ids) ./ (4*alpha_c*Farad);
x_BOL = cosh(eta_c_BOL ./ K)-1;
factor = repmat(ecsa_factor(cell_ids).',size(T_mea_K,1),1);
eta_c_aged_exact = K .* acosh(1+x_BOL./factor);
delta_exact = eta_c_aged_exact-eta_c_BOL;
delta_tafel = delta_eta_c_V(:,cell_ids);
abs_error = abs(delta_tafel-delta_exact);
relative_error = abs_error ./ max(abs(delta_exact),eps);
validation.available = true;
validation.cell_ids = cell_ids;
validation.max_abs_error_V = max(abs_error,[],'all');
validation.mean_abs_error_V = mean(abs_error,'all');
validation.max_relative_error_pct = 100*max(relative_error,[],'all');
end

function summary = build_summary(t_s,V_BOL,V_aged,delta_eta,tbl,ecsa, ...
    validation,I_system,V_stack_BOL,P_stack_BOL)
summary = struct();
summary.method = 'frozen_history_cellwise_tafel_ecsa_mapping';
summary.n_time = numel(t_s);
summary.n_cell = size(V_BOL,2);
summary.t_start_s = t_s(1);
summary.t_end_s = t_s(end);
summary.ECSA_factor_min = min(ecsa);
summary.ECSA_factor_mean = mean(ecsa);
summary.ECSA_factor_max = max(ecsa);
summary.delta_eta_c_min_mV = 1e3*min(delta_eta,[],'all');
summary.delta_eta_c_mean_mV = 1e3*mean(delta_eta,'all');
summary.delta_eta_c_max_mV = 1e3*max(delta_eta,[],'all');
summary.stack_voltage_loss_min_V = min(tbl.V_stack_loss_V);
summary.stack_voltage_loss_mean_V = mean(tbl.V_stack_loss_V);
summary.stack_voltage_loss_max_V = max(tbl.V_stack_loss_V);
summary.gross_energy_BOL_kWh = integrate_power_kWh(t_s,tbl.P_stack_BOL_W);
summary.gross_energy_aged_kWh = integrate_power_kWh(t_s,tbl.P_stack_aged_W);
summary.gross_energy_loss_kWh = ...
    summary.gross_energy_BOL_kWh-summary.gross_energy_aged_kWh;
summary.gross_energy_loss_pct = 100*summary.gross_energy_loss_kWh / ...
    summary.gross_energy_BOL_kWh;
summary.net_energy_BOL_kWh = integrate_power_kWh(t_s,tbl.P_net_BOL_W);
summary.net_energy_aged_kWh = integrate_power_kWh(t_s,tbl.P_net_aged_W);
summary.net_energy_loss_kWh = ...
    summary.net_energy_BOL_kWh-summary.net_energy_aged_kWh;
summary.net_energy_loss_pct = 100*summary.net_energy_loss_kWh / ...
    summary.net_energy_BOL_kWh;
summary.maximum_gross_power_loss_W = max(tbl.P_stack_loss_W);
summary.maximum_gross_power_loss_pct = max(tbl.P_stack_loss_pct);
summary.minimum_cell_voltage_BOL_V = min(V_BOL,[],'all');
summary.minimum_cell_voltage_aged_V = min(V_aged,[],'all');
summary.saved_CCL_validation = validation;
summary.max_stack_voltage_identity_residual_V = ...
    max(abs(sum(V_BOL,2)-V_stack_BOL));
summary.max_stack_power_identity_residual_W = ...
    max(abs(I_system.*V_stack_BOL-P_stack_BOL));
end

function energy_kWh = integrate_power_kWh(t_s,power_W)
energy_kWh = trapz(t_s,power_W)/3.6e6;
end

function paths = build_output_paths(options,history_mat_file,ecsa_factor)
[~,history_name] = fileparts(history_mat_file);
if max(ecsa_factor)-min(ecsa_factor) <= 10*eps(max(ecsa_factor))
    factor_label = strrep(sprintf('f%.6f',ecsa_factor(1)),'.','p');
else
    factor_label = 'f_cell_vector';
end
stamp = char(datetime('now','Format','yyyyMMdd_HHmmss'));
prefix = sprintf('%s_%s_%s',options.output_prefix,factor_label,stamp);
if isempty(options.output_prefix)
    prefix = sprintf('%s_ECSA_compare_%s_%s', ...
        history_name,factor_label,stamp);
end
paths = struct( ...
    'mat',fullfile(options.output_dir,[prefix '.mat']), ...
    'csv',fullfile(options.output_dir,[prefix '_timeseries.csv']), ...
    'png',fullfile(options.output_dir,[prefix '_power.png']), ...
    'fig',fullfile(options.output_dir,[prefix '_power.fig']), ...
    'power_loss_png',fullfile(options.output_dir,[prefix '_power_loss.png']), ...
    'power_loss_fig',fullfile(options.output_dir,[prefix '_power_loss.fig']));
end

function ensure_output_directory(output_dir)
if exist(output_dir,'dir') ~= 7
    [ok,message] = mkdir(output_dir);
    if ~ok
        error('PemfcECSACompare:OutputDirectory', ...
            'Cannot create output directory %s: %s',output_dir,message);
    end
end
end

function create_power_comparison_figure(tbl,ecsa,summary,paths,options)
if options.save_results
    ensure_output_directory(fileparts(paths.png));
end
visibility = 'off';
if options.figure_visible
    visibility = 'on';
end
fig = figure('Color','w','Visible',visibility, ...
    'Name','Aviation ECSA performance comparison', ...
    'Position',[100 100 1050 560]);
t_min = tbl.t_s/60;

plot(t_min,tbl.P_stack_BOL_W/1e3,'LineWidth',1.6); hold on;
plot(t_min,tbl.P_stack_aged_W/1e3,'LineWidth',1.6);
grid on; box on;
xlabel('Time (min)');
ylabel('Gross stack power (kW)');
legend('BOL','ECSA-aged','Location','best');
if max(ecsa)-min(ecsa) <= 10*eps(max(ecsa))
    ecsa_title = sprintf('Gross power, uniform ECSA retention %.6f',ecsa(1));
else
    ecsa_title = sprintf('Gross power, ECSA retention %.6f to %.6f', ...
        min(ecsa),max(ecsa));
end
energy_title = sprintf('Mission gross energy loss %.4f kWh (%.4f%%)', ...
    summary.gross_energy_loss_kWh,summary.gross_energy_loss_pct);
title({ecsa_title,energy_title});

if options.save_results
    try
        exportgraphics(fig,paths.png,'Resolution',200);
    catch
        print(fig,paths.png,'-dpng','-r200');
    end
    savefig(fig,paths.fig);
end
if ~options.figure_visible
    close(fig);
end
end

function create_power_loss_figure(tbl,summary,paths,options)
if options.save_results
    ensure_output_directory(fileparts(paths.power_loss_png));
end
visibility = 'off';
if options.figure_visible
    visibility = 'on';
end
fig = figure('Color','w','Visible',visibility, ...
    'Name','Aviation ECSA gross power loss', ...
    'Position',[100 100 1050 560]);
t_min = tbl.t_s/60;

yyaxis left;
plot(t_min,tbl.P_stack_loss_W/1e3,'LineWidth',1.7);
ylabel('Gross power loss (kW)');

yyaxis right;
plot(t_min,tbl.P_stack_loss_pct,'LineWidth',1.7);
ylabel('Gross power loss (%)');

grid on; box on;
xlabel('Time (min)');
title({ ...
    'ECSA-induced gross power loss', ...
    sprintf('Mission gross energy loss %.4f kWh (%.4f%%)', ...
    summary.gross_energy_loss_kWh,summary.gross_energy_loss_pct)});
legend('Absolute loss','Relative loss','Location','best');

if options.save_results
    try
        exportgraphics(fig,paths.power_loss_png,'Resolution',200);
    catch
        print(fig,paths.power_loss_png,'-dpng','-r200');
    end
    savefig(fig,paths.power_loss_fig);
end
if ~options.figure_visible
    close(fig);
end
end

function print_summary(summary,validation,paths,options)
fprintf('Cells/time points: %d / %d\n',summary.n_cell,summary.n_time);
fprintf('ECSA factor min/mean/max: %.9g / %.9g / %.9g\n', ...
    summary.ECSA_factor_min,summary.ECSA_factor_mean,summary.ECSA_factor_max);
fprintf('Cell activation increment min/mean/max: %.6f / %.6f / %.6f mV\n', ...
    summary.delta_eta_c_min_mV,summary.delta_eta_c_mean_mV, ...
    summary.delta_eta_c_max_mV);
fprintf('Stack voltage loss min/mean/max: %.6f / %.6f / %.6f V\n', ...
    summary.stack_voltage_loss_min_V,summary.stack_voltage_loss_mean_V, ...
    summary.stack_voltage_loss_max_V);
fprintf('Gross energy BOL/aged/loss: %.9f / %.9f / %.9f kWh (%.6f%%)\n', ...
    summary.gross_energy_BOL_kWh,summary.gross_energy_aged_kWh, ...
    summary.gross_energy_loss_kWh,summary.gross_energy_loss_pct);
fprintf('Net energy BOL/aged/loss: %.9f / %.9f / %.9f kWh (%.6f%%)\n', ...
    summary.net_energy_BOL_kWh,summary.net_energy_aged_kWh, ...
    summary.net_energy_loss_kWh,summary.net_energy_loss_pct);
if validation.available
    fprintf('Saved CCL exact-form validation cells: %s\n', ...
        mat2str(validation.cell_ids));
    fprintf('Tafel vs exact max error: %.6g V (%.6g%%)\n', ...
        validation.max_abs_error_V,validation.max_relative_error_pct);
end
if options.save_results
    fprintf('MAT: %s\n',paths.mat);
    fprintf('Timeseries CSV: %s\n',paths.csv);
end
if options.make_figure && options.save_results
    fprintf('Power plot: %s\n',paths.png);
    fprintf('Power-loss plot: %s\n',paths.power_loss_png);
end
end
