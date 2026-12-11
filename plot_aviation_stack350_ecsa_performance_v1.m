function result = plot_aviation_stack350_ecsa_performance_v1(options)
%PLOT_AVIATION_STACK350_ECSA_PERFORMANCE_V1 绘制350片逐片ECSA及毛功率结果。
%
% 默认输入：
%   1. aviation_profile_results/CCL_stack350_202608/parallel_run.mat
%   2. aviation_profile_results/
%      aviation_BOL_all_CCL_cells_1200s_dt_1_20260814_173832.mat
%
% 默认输出：
%   aviation_profile_results/CCL_stack350_202608/stack_analysis_figures
%
% 生成内容：
%   - 每隔10次mission一张逐片ECSA空间分布图，标题包含平均ECSA；
%   - BOL与逐片ECSA退化后的毛功率时间曲线对比图；
%   - BOL与逐片ECSA退化后的单体电压变异系数时间曲线对比图；
%   - mission统计CSV、功率对比CSV和完整分析MAT。
%
% 用法：
%   result = plot_aviation_stack350_ecsa_performance_v1();
%   result = plot_aviation_stack350_ecsa_performance_v1(struct( ...
%       'performance_mission',40,'figure_visible',true));

if nargin < 1 || isempty(options)
    options = struct();
end

this_dir = fileparts(mfilename('fullpath'));
options = normalize_options(options,this_dir);
ensure_directory(options.output_dir);

fprintf('\n=== Stack-350 ECSA and gross-power analysis ===\n');
fprintf('Degradation MAT: %s\n',options.degradation_mat_file);
fprintf('BOL history MAT: %s\n',options.bol_history_mat_file);

degradation = load(options.degradation_mat_file, ...
    'mission_summary','cell_ids','batch_meta');
[cell_ids,missions,ecsa_matrix,delta_ecsa_matrix] = ...
    build_and_validate_ecsa_matrix(degradation);

mission_stats = build_mission_statistics(missions,ecsa_matrix);
selected_missions = missions(mod(missions,options.mission_interval) == 0);
if isempty(selected_missions)
    error('PemfcStackECSAPlot:NoSelectedMission', ...
        'No missions are divisible by mission_interval=%g.', ...
        options.mission_interval);
end

if isempty(options.performance_mission)
    performance_mission = missions(end);
else
    performance_mission = options.performance_mission;
end
performance_col = find(missions == performance_mission,1);
if isempty(performance_col)
    error('PemfcStackECSAPlot:MissingPerformanceMission', ...
        'performance_mission=%g is not present in mission_summary.', ...
        performance_mission);
end
performance_ecsa_factor = ecsa_matrix(:,performance_col);

paths = initialize_output_paths(options,selected_missions,performance_mission);
distribution_paths = plot_ecsa_distributions( ...
    cell_ids,missions,ecsa_matrix,mission_stats,selected_missions, ...
    paths,options);

[performance,performance_table] = map_and_plot_gross_power( ...
    options.bol_history_mat_file,cell_ids,performance_mission, ...
    performance_ecsa_factor,paths,options);

paths.ecsa_distribution = distribution_paths;
result = struct( ...
    'source_degradation_mat',options.degradation_mat_file, ...
    'source_bol_history_mat',options.bol_history_mat_file, ...
    'cell_ids',cell_ids, ...
    'missions',missions, ...
    'ECSA_retention_matrix',ecsa_matrix, ...
    'delta_ECSA_mission_matrix',delta_ecsa_matrix, ...
    'mission_statistics',mission_stats, ...
    'performance',performance, ...
    'performance_table',performance_table, ...
    'paths',paths, ...
    'options',options);

if options.save_results
    writetable(mission_stats,paths.mission_stats_csv);
    writetable(performance_table,paths.performance_csv);
    save(paths.analysis_mat,'result','-v7.3');
end

print_summary(result,selected_missions);
end

function options = normalize_options(options,this_dir)
if ~isstruct(options) || ~isscalar(options)
    error('PemfcStackECSAPlot:InvalidOptions', ...
        'options must be a scalar struct.');
end

result_dir = fullfile(this_dir,'aviation_profile_results');
degradation_dir = fullfile(result_dir,'CCL_stack350_202608');
defaults = struct( ...
    'degradation_mat_file',fullfile(degradation_dir,'parallel_run.mat'), ...
    'bol_history_mat_file',fullfile(result_dir, ...
        'aviation_BOL_all_CCL_cells_1200s_dt_1_20260814_173832.mat'), ...
    'output_dir',fullfile(degradation_dir,'stack_analysis_figures'), ...
    'mission_interval',10, ...
    'performance_mission',[], ...
    'save_results',true, ...
    'figure_visible',false, ...
    'resolution_dpi',300);

names = fieldnames(options);
for i = 1:numel(names)
    if ~isfield(defaults,names{i})
        error('PemfcStackECSAPlot:UnknownOption', ...
            'Unknown options field: %s.',names{i});
    end
    defaults.(names{i}) = options.(names{i});
end
options = defaults;

options.degradation_mat_file = canonical_existing_file( ...
    options.degradation_mat_file,'degradation_mat_file');
options.bol_history_mat_file = canonical_existing_file( ...
    options.bol_history_mat_file,'bol_history_mat_file');
options.output_dir = char(string(options.output_dir));
if isempty(options.output_dir)
    error('PemfcStackECSAPlot:InvalidOutputDirectory', ...
        'output_dir must be nonempty.');
end
validateattributes(options.mission_interval,{'numeric'}, ...
    {'scalar','real','finite','integer','positive'});
if ~isempty(options.performance_mission)
    validateattributes(options.performance_mission,{'numeric'}, ...
        {'scalar','real','finite','integer','nonnegative'});
end
validateattributes(options.resolution_dpi,{'numeric'}, ...
    {'scalar','real','finite','positive'});
options.save_results = logical_scalar(options.save_results,'save_results');
options.figure_visible = logical_scalar( ...
    options.figure_visible,'figure_visible');
end

function value = logical_scalar(value,name)
if ~(islogical(value) || isnumeric(value)) || ~isscalar(value) ...
        || ~isfinite(value)
    error('PemfcStackECSAPlot:InvalidLogicalOption', ...
        'options.%s must be a logical scalar.',name);
end
value = logical(value);
end

function file_path = canonical_existing_file(file_path,name)
file_path = char(string(file_path));
if isempty(file_path) || exist(file_path,'file') ~= 2
    error('PemfcStackECSAPlot:FileNotFound', ...
        'options.%s does not exist: %s',name,file_path);
end
file_path = char(java.io.File(file_path).getCanonicalPath());
end

function ensure_directory(directory)
if exist(directory,'dir') ~= 7
    [ok,message] = mkdir(directory);
    if ~ok
        error('PemfcStackECSAPlot:CreateDirectory', ...
            'Cannot create directory %s: %s',directory,message);
    end
end
end

function [cell_ids,missions,ecsa_matrix,delta_matrix] = ...
    build_and_validate_ecsa_matrix(data)
if ~isfield(data,'mission_summary') || ~istable(data.mission_summary)
    error('PemfcStackECSAPlot:MissingMissionSummary', ...
        'parallel_run.mat does not contain mission_summary table.');
end
required = {'cell_id','mission','ECSA_retention','delta_ECSA_mission'};
missing = setdiff(required,data.mission_summary.Properties.VariableNames, ...
    'stable');
if ~isempty(missing)
    error('PemfcStackECSAPlot:MissingMissionFields', ...
        'mission_summary is missing: %s.',strjoin(missing,', '));
end

tbl = data.mission_summary;
cell_id_values = double(tbl.cell_id(:));
mission_values = double(tbl.mission(:));
ecsa_values = double(tbl.ECSA_retention(:));
delta_values = double(tbl.delta_ECSA_mission(:));

if any(~isfinite([cell_id_values;mission_values;ecsa_values;delta_values]))
    error('PemfcStackECSAPlot:NonfiniteMissionData', ...
        'Mission identifiers and ECSA fields must be finite.');
end
if any(ecsa_values <= 0) || any(ecsa_values > 1+1e-10)
    error('PemfcStackECSAPlot:InvalidECSA', ...
        'ECSA retention must remain in the interval (0,1].');
end

cell_ids = unique(cell_id_values,'sorted').';
missions = unique(mission_values,'sorted').';
if ~isequal(cell_ids,1:numel(cell_ids))
    error('PemfcStackECSAPlot:CellOrder', ...
        'This stack analysis requires physical cell IDs 1:n_cell.');
end
if missions(1) ~= 0 || any(diff(missions) ~= 1)
    error('PemfcStackECSAPlot:MissionSequence', ...
        'Mission identifiers must be the complete sequence 0:K.');
end

n_cell = numel(cell_ids);
n_mission = numel(missions);
expected_rows = n_cell*n_mission;
if height(tbl) ~= expected_rows
    error('PemfcStackECSAPlot:RowCount', ...
        'Expected %d rows (%d cells x %d missions), received %d.', ...
        expected_rows,n_cell,n_mission,height(tbl));
end
if size(unique([cell_id_values,mission_values],'rows'),1) ~= height(tbl)
    error('PemfcStackECSAPlot:DuplicateCellMission', ...
        'mission_summary contains duplicate cell_id/mission rows.');
end

ecsa_matrix = NaN(n_cell,n_mission);
delta_matrix = NaN(n_cell,n_mission);
for j = 1:n_mission
    mask = mission_values == missions(j);
    [ids,order] = sort(cell_id_values(mask));
    if ~isequal(ids(:).',cell_ids)
        error('PemfcStackECSAPlot:IncompleteMission', ...
            'Mission %g does not contain every cell exactly once.',missions(j));
    end
    mission_ecsa = ecsa_values(mask);
    mission_delta = delta_values(mask);
    ecsa_matrix(:,j) = mission_ecsa(order);
    delta_matrix(:,j) = mission_delta(order);
end

if max(abs(ecsa_matrix(:,1)-1)) > 1e-10 ...
        || max(abs(delta_matrix(:,1))) > 1e-10
    error('PemfcStackECSAPlot:InvalidInitialState', ...
        'Mission 0 must have ECSA retention 1 and zero ECSA increment.');
end
delta_error = delta_matrix(:,2:end)-diff(ecsa_matrix,1,2);
if max(abs(delta_error),[],'all') > 1e-10
    error('PemfcStackECSAPlot:DeltaMismatch', ...
        'delta_ECSA_mission is inconsistent with adjacent missions.');
end

if isfield(data,'cell_ids')
    saved_cell_ids = double(data.cell_ids(:).');
    if ~isequal(saved_cell_ids,cell_ids)
        error('PemfcStackECSAPlot:CellMetadataMismatch', ...
            'parallel_run.cell_ids is inconsistent with mission_summary.');
    end
end
if isfield(data,'batch_meta') && isfield(data.batch_meta,'n_cells') ...
        && data.batch_meta.n_cells ~= n_cell
    error('PemfcStackECSAPlot:BatchMetadataMismatch', ...
        'batch_meta.n_cells is inconsistent with mission_summary.');
end
end

function stats = build_mission_statistics(missions,ecsa)
mean_ecsa = mean(ecsa,1).';
std_ecsa_population = std(ecsa,1,1).';
cv_ecsa_pct = 100*std_ecsa_population./mean_ecsa;
min_ecsa = min(ecsa,[],1).';
max_ecsa = max(ecsa,[],1).';
stats = table(missions(:),mean_ecsa,std_ecsa_population,cv_ecsa_pct, ...
    min_ecsa,max_ecsa, ...
    'VariableNames',{'mission','mean_ECSA_retention', ...
    'std_ECSA_retention_population','CV_ECSA_pct', ...
    'min_ECSA_retention','max_ECSA_retention'});
end

function paths = initialize_output_paths(options,selected_missions, ...
    performance_mission)
paths = struct();
paths.output_dir = options.output_dir;
paths.voltage_cv_png = fullfile(options.output_dir,sprintf( ...
    'CV_V_BOL_vs_degraded_mission_%03d.png',performance_mission));
paths.voltage_cv_fig = fullfile(options.output_dir,sprintf( ...
    'CV_V_BOL_vs_degraded_mission_%03d.fig',performance_mission));
paths.power_png = fullfile(options.output_dir,sprintf( ...
    'gross_power_BOL_vs_degraded_mission_%03d.png',performance_mission));
paths.power_fig = fullfile(options.output_dir,sprintf( ...
    'gross_power_BOL_vs_degraded_mission_%03d.fig',performance_mission));
paths.mission_stats_csv = fullfile(options.output_dir, ...
    'stack350_ECSA_mission_statistics.csv');
paths.performance_csv = fullfile(options.output_dir,sprintf( ...
    'stack350_gross_power_comparison_mission_%03d.csv', ...
    performance_mission));
paths.analysis_mat = fullfile(options.output_dir, ...
    'stack350_ECSA_and_power_analysis.mat');
paths.distribution_filename_template = 'ECSA_distribution_mission_%03d';
paths.selected_missions = selected_missions;
end

function output_paths = plot_ecsa_distributions(cell_ids,missions,ecsa, ...
    stats,selected_missions,paths,options)
selected_columns = arrayfun(@(m) find(missions == m,1),selected_missions);

output_paths = repmat(struct('mission',NaN,'png','','fig',''), ...
    numel(selected_missions),1);
for k = 1:numel(selected_missions)
    mission = selected_missions(k);
    col = selected_columns(k);
    stat_row = stats.mission == mission;
    mean_pct = 100*stats.mean_ECSA_retention(stat_row);
    mission_ecsa_pct = 100*ecsa(:,col);
    data_span = max(mission_ecsa_pct)-min(mission_ecsa_pct);
    y_margin = max(0.08*data_span,0.25);
    y_min = max(0,min(mission_ecsa_pct)-y_margin);
    y_max = min(105,max(mission_ecsa_pct)+y_margin);
    if y_max-y_min < 1
        center = 0.5*(y_min+y_max);
        y_min = max(0,center-0.5);
        y_max = min(105,center+0.5);
    end

    fig = new_figure(options,sprintf('ECSA distribution mission %d',mission));
    plot(cell_ids,mission_ecsa_pct,'-','Color',[0.13 0.40 0.70], ...
        'LineWidth',1.4); hold on;
    yline(mean_pct,'--','Color',[0.18 0.18 0.18], ...
        'LineWidth',1.3,'Label',sprintf('Mean %.3f%%',mean_pct), ...
        'LabelHorizontalAlignment','left');
    grid on; box on;
    xlabel('Cell ID');
    ylabel('ECSA retention (%)');
    title({sprintf('ECSA retention distribution at mission %d',mission), ...
        sprintf('Mean ECSA retention = %.3f%%',mean_pct)});
    xlim([cell_ids(1),cell_ids(end)]);
    xticks(unique([cell_ids(1),50:50:cell_ids(end),cell_ids(end)]));
    ylim([y_min,y_max]);

    base_filename = sprintf(paths.distribution_filename_template,mission);
    base_path = fullfile(paths.output_dir,base_filename);
    png_path = [base_path '.png'];
    fig_path = [base_path '.fig'];
    export_figure(fig,png_path,fig_path,options);
    output_paths(k) = struct('mission',mission,'png',png_path,'fig',fig_path);
end
end

function [performance,comparison_table] = map_and_plot_gross_power( ...
    history_mat_file,cell_ids,mission,ecsa_factor,paths,options)
fprintf('Loading full BOL history for cell-resolved performance mapping...\n');
source = load(history_mat_file,'hist','stack_table');
validate_bol_history(source,numel(cell_ids));

t_s = double(source.hist.t(:));
V_cell_BOL_V = double(source.hist.V);
T_mea_K = double(source.hist.T_mea);
eta_c_saved = [];
ccl_cell_ids = [];
baseline_ecsa_saved = [];
if isfield(source.hist,'ccl') && isstruct(source.hist.ccl)
    if isfield(source.hist.ccl,'eta_c_V')
        eta_c_saved = double(source.hist.ccl.eta_c_V);
    end
    if isfield(source.hist.ccl,'cell_ids')
        ccl_cell_ids = double(source.hist.ccl.cell_ids(:).');
    end
    if isfield(source.hist.ccl,'ECSA_factor_cell')
        baseline_ecsa_saved = double(source.hist.ccl.ECSA_factor_cell);
    end
end
stack_table = source.stack_table;
clear source

[delta_eta_c_V,mapping_method] = calculate_cellwise_activation_increment( ...
    T_mea_K,eta_c_saved,ccl_cell_ids,baseline_ecsa_saved, ...
    ecsa_factor,cell_ids);
V_cell_aged_V = V_cell_BOL_V-delta_eta_c_V;

I_system_A = required_table_column(stack_table,'I_system_A');
P_stack_BOL_W = required_table_column(stack_table,'P_stack_W');
V_stack_BOL_V = sum(V_cell_BOL_V,2);
V_stack_aged_V = sum(V_cell_aged_V,2);
P_stack_aged_W = P_stack_BOL_W-I_system_A.*sum(delta_eta_c_V,2);
P_stack_loss_W = P_stack_BOL_W-P_stack_aged_W;
P_stack_loss_pct = safe_percent(P_stack_loss_W,P_stack_BOL_W);
CV_V_BOL_pct = cell_voltage_cv_percent(V_cell_BOL_V);
CV_V_aged_pct = cell_voltage_cv_percent(V_cell_aged_V);
delta_CV_V_pct = CV_V_aged_pct-CV_V_BOL_pct;

stored_t_s = required_table_column(stack_table,'t_s');
if max(abs(stored_t_s-t_s)) > 1e-10
    error('PemfcStackECSAPlot:TimeMismatch', ...
        'hist.t and stack_table.t_s are inconsistent.');
end
power_identity_residual_W = ...
    I_system_A.*V_stack_BOL_V-P_stack_BOL_W;
if max(abs(power_identity_residual_W)) > 1e-6*max(abs(P_stack_BOL_W))
    error('PemfcStackECSAPlot:PowerIdentity', ...
        'Stored BOL gross power is inconsistent with cell voltages.');
end
stored_CV_V_pct = required_table_column(stack_table,'CV_V_pct');
CV_V_identity_residual_pct = CV_V_BOL_pct-stored_CV_V_pct;
if max(abs(CV_V_identity_residual_pct)) > 1e-10
    error('PemfcStackECSAPlot:VoltageCVIdentity', ...
        'Reconstructed BOL CV_V is inconsistent with stack_table.CV_V_pct.');
end

energy_BOL_kWh = trapz(t_s,P_stack_BOL_W)/3.6e6;
energy_aged_kWh = trapz(t_s,P_stack_aged_W)/3.6e6;
energy_loss_kWh = energy_BOL_kWh-energy_aged_kWh;
energy_loss_pct = 100*energy_loss_kWh/energy_BOL_kWh;

flight_phase = optional_phase_column(stack_table,numel(t_s));
i_current_A_cm2 = optional_table_column( ...
    stack_table,'i_current_A_cm2',numel(t_s),NaN);
comparison_table = table(t_s,flight_phase,i_current_A_cm2, ...
    V_stack_BOL_V,V_stack_aged_V, ...
    P_stack_BOL_W,P_stack_aged_W,P_stack_loss_W,P_stack_loss_pct, ...
    CV_V_BOL_pct,CV_V_aged_pct,delta_CV_V_pct, ...
    'VariableNames',{'t_s','flight_phase','i_current_A_cm2', ...
    'V_stack_BOL_V','V_stack_aged_V', ...
    'P_stack_BOL_W','P_stack_aged_W', ...
    'P_stack_loss_W','P_stack_loss_pct', ...
    'CV_V_BOL_pct','CV_V_degraded_pct','delta_CV_V_pct'});

mean_ecsa_pct = 100*mean(ecsa_factor);
fig = new_figure(options,sprintf('Gross power mission %d',mission));
plot(t_s/60,P_stack_BOL_W/1e3,'-', ...
    'Color',[0.13 0.40 0.70],'LineWidth',1.7); hold on;
plot(t_s/60,P_stack_aged_W/1e3,'--', ...
    'Color',[0.85 0.33 0.10],'LineWidth',1.7);
grid on; box on;
xlabel('Time (min)');
ylabel('Gross stack power (kW)');
title({sprintf('Gross power with and without cell-resolved ECSA degradation'), ...
    sprintf(['Mission %d, mean ECSA %.3f%%, mission energy loss ' ...
    '%.4f kWh (%.4f%%)'], ...
    mission,mean_ecsa_pct,energy_loss_kWh,energy_loss_pct)});
legend('BOL','Cell-resolved ECSA degradation','Location','best');
xlim([t_s(1),t_s(end)]/60);
export_figure(fig,paths.power_png,paths.power_fig,options);

plot_voltage_cv_comparison(t_s,CV_V_BOL_pct,CV_V_aged_pct, ...
    mission,mean_ecsa_pct,paths,options);

performance = struct( ...
    'mission',mission, ...
    'mapping_method',mapping_method, ...
    'ECSA_factor_cell',ecsa_factor(:), ...
    'mean_ECSA_retention',mean(ecsa_factor), ...
    'CV_ECSA_pct',100*std(ecsa_factor,1)/mean(ecsa_factor), ...
    'delta_eta_c_V',delta_eta_c_V, ...
    'V_cell_aged_V',V_cell_aged_V, ...
    'CV_V_BOL_pct',CV_V_BOL_pct, ...
    'CV_V_degraded_pct',CV_V_aged_pct, ...
    'delta_CV_V_pct',delta_CV_V_pct, ...
    'gross_energy_BOL_kWh',energy_BOL_kWh, ...
    'gross_energy_aged_kWh',energy_aged_kWh, ...
    'gross_energy_loss_kWh',energy_loss_kWh, ...
    'gross_energy_loss_pct',energy_loss_pct, ...
    'maximum_gross_power_loss_W',max(P_stack_loss_W), ...
    'maximum_gross_power_loss_pct',max(P_stack_loss_pct), ...
    'maximum_CV_V_BOL_pct',max(CV_V_BOL_pct), ...
    'maximum_CV_V_degraded_pct',max(CV_V_aged_pct), ...
    'maximum_delta_CV_V_pct',max(delta_CV_V_pct), ...
    'max_power_identity_residual_W',max(abs(power_identity_residual_W)), ...
    'max_CV_V_identity_residual_pct', ...
    max(abs(CV_V_identity_residual_pct)));
end

function plot_voltage_cv_comparison(t_s,CV_V_BOL_pct,CV_V_aged_pct, ...
    mission,mean_ecsa_pct,paths,options)
fig = new_figure(options,sprintf('Cell-voltage CV mission %d',mission));
plot(t_s/60,CV_V_BOL_pct,'-', ...
    'Color',[0.13 0.40 0.70],'LineWidth',1.7); hold on;
plot(t_s/60,CV_V_aged_pct,'--', ...
    'Color',[0.85 0.33 0.10],'LineWidth',1.7);
grid on; box on;
xlabel('Time (min)');
ylabel('Cell-voltage coefficient of variation (%)');
title({'Cell-voltage coefficient of variation over one mission', ...
    sprintf(['Mission %d ECSA distribution, mean ECSA %.3f%%; ' ...
    'population standard deviation / mean across 350 cells'], ...
    mission,mean_ecsa_pct)});
legend('BOL','Cell-resolved ECSA degradation','Location','best');
xlim([t_s(1),t_s(end)]/60);
y_max = max([CV_V_BOL_pct;CV_V_aged_pct]);
if y_max <= 0
    y_max = 1;
end
ylim([0,1.08*y_max]);
export_figure(fig,paths.voltage_cv_png,paths.voltage_cv_fig,options);
end

function validate_bol_history(source,n_cell)
if ~isfield(source,'hist') || ~isstruct(source.hist) ...
        || ~isfield(source,'stack_table') || ~istable(source.stack_table)
    error('PemfcStackECSAPlot:InvalidBOLHistory', ...
        'BOL MAT must contain hist and stack_table.');
end
required = {'t','V','T_mea'};
if ~all(isfield(source.hist,required))
    error('PemfcStackECSAPlot:MissingBOLHistoryFields', ...
        'hist must contain t, V, and T_mea.');
end
if size(source.hist.V,2) ~= n_cell ...
        || ~isequal(size(source.hist.V),size(source.hist.T_mea)) ...
        || size(source.hist.V,1) ~= numel(source.hist.t)
    error('PemfcStackECSAPlot:InvalidBOLHistoryDimensions', ...
        'BOL voltage and temperature histories must be time x %d cells.', ...
        n_cell);
end
if height(source.stack_table) ~= numel(source.hist.t)
    error('PemfcStackECSAPlot:InvalidStackTableHeight', ...
        'stack_table height must match hist.t.');
end
end

function [delta_eta,method] = calculate_cellwise_activation_increment( ...
    T_mea,eta_c_saved,ccl_cell_ids,baseline_ecsa_saved, ...
    aged_ecsa,cell_ids)
R_gas = 8.314;
Farad = 96487;
alpha_c = 0.5;
[n_time,n_cell] = size(T_mea);
aged_factor = repmat(aged_ecsa(:).',n_time,1);
K = R_gas.*T_mea./(4*alpha_c*Farad);

exact_available = ~isempty(eta_c_saved) ...
    && size(eta_c_saved,1) == n_time ...
    && size(eta_c_saved,2) == n_cell ...
    && isequal(sort(ccl_cell_ids),cell_ids);
if exact_available
    eta_c_BOL = NaN(n_time,n_cell);
    eta_c_BOL(:,ccl_cell_ids) = eta_c_saved;
    if ~isempty(baseline_ecsa_saved)
        baseline_factor = NaN(n_time,n_cell);
        baseline_factor(:,ccl_cell_ids) = baseline_ecsa_saved;
        if max(abs(baseline_factor-1),[],'all') > 1e-10
            error('PemfcStackECSAPlot:NonBOLHistory', ...
                'BOL history contains a non-unit ECSA factor.');
        end
    end
    x_BOL = max(cosh(eta_c_BOL./K)-1,0);
    eta_c_aged = K.*acosh(1+x_BOL./aged_factor);
    delta_eta = eta_c_aged-eta_c_BOL;
    method = 'exact_acosh_from_saved_cellwise_eta_c';
else
    delta_eta = K.*log(1./aged_factor);
    method = 'cellwise_tafel_fallback';
    warning('PemfcStackECSAPlot:TafelFallback', ...
        ['Full cellwise eta_c history was unavailable; using the ' ...
        'cellwise Tafel ECSA mapping.']);
end

if ~isreal(delta_eta) || any(~isfinite(delta_eta),'all') ...
        || any(delta_eta < -1e-12,'all')
    error('PemfcStackECSAPlot:InvalidActivationIncrement', ...
        'Mapped cathode activation increments are invalid.');
end
delta_eta = max(delta_eta,0);
end

function values = required_table_column(tbl,name)
if ~ismember(name,tbl.Properties.VariableNames)
    error('PemfcStackECSAPlot:MissingTableColumn', ...
        'stack_table.%s is required.',name);
end
values = double(tbl.(name)(:));
if any(~isfinite(values))
    error('PemfcStackECSAPlot:InvalidTableColumn', ...
        'stack_table.%s must contain finite values.',name);
end
end

function values = optional_table_column(tbl,name,n_time,default_value)
if ismember(name,tbl.Properties.VariableNames)
    values = double(tbl.(name)(:));
else
    values = repmat(default_value,n_time,1);
end
if numel(values) ~= n_time
    error('PemfcStackECSAPlot:InvalidOptionalColumn', ...
        'stack_table.%s has an invalid length.',name);
end
end

function phase = optional_phase_column(tbl,n_time)
if ismember('flight_phase',tbl.Properties.VariableNames)
    phase = tbl.flight_phase;
else
    phase = repmat("unknown",n_time,1);
end
if numel(phase) ~= n_time
    error('PemfcStackECSAPlot:InvalidFlightPhase', ...
        'stack_table.flight_phase has an invalid length.');
end
end

function values = safe_percent(numerator,denominator)
values = NaN(size(numerator));
valid = abs(denominator) > eps(max(abs(denominator)));
values(valid) = 100*numerator(valid)./denominator(valid);
end

function CV_V_pct = cell_voltage_cv_percent(V_cell_V)
mean_voltage_V = mean(V_cell_V,2);
if any(~isfinite(V_cell_V),'all') || any(mean_voltage_V <= 0)
    error('PemfcStackECSAPlot:InvalidCellVoltage', ...
        'Cell voltages must be finite with a positive mean at every time.');
end
CV_V_pct = 100*std(V_cell_V,1,2)./mean_voltage_V;
end

function fig = new_figure(options,name)
visibility = 'off';
if options.figure_visible
    visibility = 'on';
end
fig = figure('Color','w','Visible',visibility, ...
    'Name',name,'Position',[100 100 1100 620]);
end

function export_figure(fig,png_path,fig_path,options)
if options.save_results
    try
        exportgraphics(fig,png_path,'Resolution',options.resolution_dpi);
    catch
        print(fig,png_path,'-dpng',sprintf('-r%g',options.resolution_dpi));
    end
    savefig(fig,fig_path);
end
if ~options.figure_visible
    close(fig);
end
end

function print_summary(result,selected_missions)
fprintf('Cells/missions: %d / %d (mission %g to %g).\n', ...
    numel(result.cell_ids),numel(result.missions), ...
    result.missions(1),result.missions(end));
fprintf('ECSA distribution figures: missions %s.\n', ...
    mat2str(selected_missions));
fprintf('Final mean ECSA retention: %.9f.\n', ...
    result.mission_statistics.mean_ECSA_retention(end));
fprintf('Final CV_ECSA: %.9f%% (population CV).\n', ...
    result.mission_statistics.CV_ECSA_pct(end));
fprintf('Performance mission: %d; mapping: %s.\n', ...
    result.performance.mission,result.performance.mapping_method);
fprintf('Gross mission energy BOL/aged/loss: %.9f / %.9f / %.9f kWh (%.6f%%).\n', ...
    result.performance.gross_energy_BOL_kWh, ...
    result.performance.gross_energy_aged_kWh, ...
    result.performance.gross_energy_loss_kWh, ...
    result.performance.gross_energy_loss_pct);
fprintf('Maximum CV_V BOL/aged: %.9f%% / %.9f%%.\n', ...
    result.performance.maximum_CV_V_BOL_pct, ...
    result.performance.maximum_CV_V_degraded_pct);
if result.options.save_results
    fprintf('Output directory: %s\n',result.paths.output_dir);
    fprintf('Cell-voltage CV plot: %s\n',result.paths.voltage_cv_png);
    fprintf('Gross-power plot: %s\n',result.paths.power_png);
    fprintf('Analysis MAT: %s\n',result.paths.analysis_mat);
end
end
