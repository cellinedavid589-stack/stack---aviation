function [generated_files,report] = plot_pemfc_steady_extreme_conditions_v1(mat_file,options)
%PLOT_PEMFC_STEADY_EXTREME_CONDITIONS_V1 绘制稳态极端工况的物理分布。
%   plot_pemfc_steady_extreme_conditions_v1() 自动读取
%   steady_results/extreme_conditions 下最新的结果 MAT。
%   plot_pemfc_steady_extreme_conditions_v1(mat_file) 绘制指定 MAT。
%
%   options.output_dir  绘图目录，默认是 MAT 所在目录下的 plots。
%   options.save_fig    是否同时保存 MATLAB FIG，默认 false。
%   options.visible     图窗可见性，默认 'off'。
%
% 局部反应物分压由 Pemfc_process 保存。其重建与
% Output_V/Post_Output_V 的 Get_concentration 一致：入口干气分压乘以
% (1-0.5/局部过量比)，氧气侧再乘空气中氧气摩尔分数 0.21。

% 调用方式
% mat_file = 'E:\DeskTop\主要科研\tFNM\steady_results\hzx_reference_conditions\hzx_four_reference_conditions_20260713_160352.mat';
% 
% plot_dir = 'E:/DeskTop/主要科研/tFNM/steady_results/extreme_conditions/plots/hzx_reference_20260713_160352';
% 
% plot_pemfc_steady_extreme_conditions_v1( ...
%     mat_file, struct('output_dir', plot_dir));

if nargin < 1 || isempty(mat_file)
    mat_file = find_latest_result_mat();
end
if nargin < 2 || isempty(options)
    options = struct();
end
options = normalize_plot_options(options,fileparts(char(mat_file)));
mat_file = char(mat_file);
if ~isfile(mat_file)
    error('PemfcSteadyPlot:MissingMatFile','结果 MAT 不存在: %s',mat_file);
end

data = load(mat_file);
if ~isfield(data,'case_details') || isempty(data.case_details)
    error('PemfcSteadyPlot:MissingCaseDetails','MAT 中缺少 case_details: %s',mat_file);
end
if ~exist(options.output_dir,'dir')
    mkdir(options.output_dir);
end

generated_files = strings(0,1);
report_template = struct('case_id',"",'status',"",'generated_files',strings(0,1), ...
    'missing_fields',strings(0,1),'log_file',"");
report = repmat(report_template,numel(data.case_details),1);

for k = 1:numel(data.case_details)
    detail = data.case_details(k);
    input_data = get_detail_input(detail,data,k);
    case_id = string(get_field(input_data,'case_id',sprintf('case_%d',k)));
    current_density = get_field(input_data,'I_A_m2',NaN);
    if isnumeric(current_density) && isscalar(current_density) && isfinite(current_density)
        plot_case_id = string(sprintf('%s | I=%.0f A/m^2',char(case_id),current_density));
    else
        plot_case_id = case_id;
    end
    status = get_case_status(data,detail,case_id,k);
    stem = make_case_stem(case_id,input_data);
    case_files = strings(0,1);
    missing = strings(0,1);
    diagnostics = get_field(detail,'diagnostics',struct());
    final_data = get_field(diagnostics,'final',struct());
    air = get_latest_distribution(diagnostics,'air');
    hydrogen = get_latest_distribution(diagnostics,'hydrogen');
    coolant = get_latest_distribution(diagnostics,'coolant');

    fprintf('[steady plot] %s (%s)\n',char(plot_case_id),char(status));

    [fig,group_missing] = create_flow_pressure_figure(air,hydrogen,coolant,plot_case_id,status,options.visible);
    missing = [missing;group_missing]; %#ok<AGROW>
    [path,ok] = save_figure_if_available(fig,options.output_dir,stem,'flow_pressure',options.save_fig);
    if ok, case_files(end+1,1) = string(path); end %#ok<AGROW>

    [fig,group_missing] = create_gas_velocity_figure(air,hydrogen,plot_case_id,status,options.visible);
    missing = [missing;group_missing]; %#ok<AGROW>
    [path,ok] = save_figure_if_available(fig,options.output_dir,stem,'gas_velocity_distribution',options.save_fig);
    if ok, case_files(end+1,1) = string(path); end %#ok<AGROW>

    [fig,group_missing] = create_pressure_components_figure(air,hydrogen,coolant,plot_case_id,status,options.visible);
    missing = [missing;group_missing]; %#ok<AGROW>
    [path,ok] = save_figure_if_available(fig,options.output_dir,stem,'pressure_loss_components',options.save_fig);
    if ok, case_files(end+1,1) = string(path); end %#ok<AGROW>

    [fig,group_missing] = create_gas_channel_dp_terms_figure(air,hydrogen,plot_case_id,status,options.visible);
    missing = [missing;group_missing]; %#ok<AGROW>
    [path,ok] = save_figure_if_available(fig,options.output_dir,stem,'gas_channel_pressure_drop_terms',options.save_fig);
    if ok, case_files(end+1,1) = string(path); end %#ok<AGROW>

    [fig,group_missing] = create_channel_manifold_figure(air,hydrogen,coolant,plot_case_id,status,options.visible);
    missing = [missing;group_missing]; %#ok<AGROW>
    [path,ok] = save_figure_if_available(fig,options.output_dir,stem,'channel_vs_manifold_pressure',options.save_fig);
    if ok, case_files(end+1,1) = string(path); end %#ok<AGROW>

    [fig,group_missing] = create_mea_temperature_figure(final_data,plot_case_id,status,options.visible);
    missing = [missing;group_missing]; %#ok<AGROW>
    [path,ok] = save_figure_if_available(fig,options.output_dir,stem,'mea_temperature_distribution',options.save_fig);
    if ok, case_files(end+1,1) = string(path); end %#ok<AGROW>

    if strcmpi(status,'PASS')
        [fig,group_missing] = create_electrochem_figure(final_data,plot_case_id,status,options.visible);
        missing = [missing;group_missing]; %#ok<AGROW>
        [path,ok] = save_figure_if_available(fig,options.output_dir,stem,'electrochem_distribution',options.save_fig);
        if ok, case_files(end+1,1) = string(path); end %#ok<AGROW>

        [fig,group_missing] = create_water_figure(final_data,plot_case_id,status,options.visible);
        missing = [missing;group_missing]; %#ok<AGROW>
        [path,ok] = save_figure_if_available(fig,options.output_dir,stem,'water_distribution',options.save_fig);
        if ok, case_files(end+1,1) = string(path); end %#ok<AGROW>
    else
        [fig,group_missing] = create_partial_pressure_figure(final_data,plot_case_id,status,options.visible);
        missing = [missing;group_missing]; %#ok<AGROW>
        [path,ok] = save_figure_if_available(fig,options.output_dir,stem,'reactant_partial_pressure',options.save_fig);
        if ok, case_files(end+1,1) = string(path); end %#ok<AGROW>
        missing(end+1,1) = "NONCONVERGED: skipped steady voltage, membrane-water and liquid-saturation plots."; %#ok<AGROW>
    end

    missing = unique(missing(strlength(missing)>0),'stable');
    log_path = fullfile(options.output_dir,[stem,'_plot_report.txt']);
    write_case_report(log_path,mat_file,case_id,status,case_files,missing);
    for j = 1:numel(missing)
        fprintf('  - %s\n',char(missing(j)));
    end
    report(k).case_id = case_id;
    report(k).status = status;
    report(k).generated_files = case_files;
    report(k).missing_fields = missing;
    report(k).log_file = string(log_path);
    generated_files = [generated_files;case_files]; %#ok<AGROW>
end
end

function options = normalize_plot_options(options,mat_dir)
defaults = struct('output_dir',fullfile(mat_dir,'plots'),'save_fig',false,'visible','off');
if ~isstruct(options) || ~isscalar(options)
    error('PemfcSteadyPlot:InvalidOptions','options 必须是标量 struct。');
end
names = fieldnames(options);
for i = 1:numel(names)
    if ~isfield(defaults,names{i})
        error('PemfcSteadyPlot:UnknownOption','未知 options 字段: %s',names{i});
    end
    defaults.(names{i}) = options.(names{i});
end
validateattributes(defaults.save_fig,{'logical','numeric'},{'scalar'});
defaults.save_fig = logical(defaults.save_fig);
defaults.output_dir = char(string(defaults.output_dir));
defaults.visible = char(validatestring(defaults.visible,{'on','off'}));
options = defaults;
end

function mat_file = find_latest_result_mat()
stack_dir = fileparts(mfilename('fullpath'));
result_dir = fullfile(fileparts(stack_dir),'steady_results','extreme_conditions');
files = dir(fullfile(result_dir,'steady_extreme_conditions_*.mat'));
if isempty(files)
    error('PemfcSteadyPlot:NoResultMat','未在 %s 找到稳态极端工况 MAT。',result_dir);
end
[~,index] = max([files.datenum]);
mat_file = fullfile(files(index).folder,files(index).name);
end

function input_data = get_detail_input(detail,data,index)
input_data = get_field(detail,'input',struct());
if isfield(data,'selected_catalog') && height(data.selected_catalog)>=index
    names = data.selected_catalog.Properties.VariableNames;
    for i = 1:numel(names)
        if ~isfield(input_data,names{i})
            value = data.selected_catalog.(names{i})(index,:);
            input_data.(names{i}) = value(1);
        end
    end
end
end

function status = get_case_status(data,detail,case_id,index)
status = "UNKNOWN";
if isfield(data,'summary_table') && height(data.summary_table)>=index
    table_index = index;
    if ismember('case_id',data.summary_table.Properties.VariableNames)
        ids = string(data.summary_table.case_id);
        matched = find(ids==case_id,1);
        if ~isempty(matched), table_index = matched; end
    end
    if ismember('status',data.summary_table.Properties.VariableNames)
        status = string(data.summary_table.status(table_index));
        return
    end
end
diagnostics = get_field(detail,'diagnostics',struct());
if isfield(diagnostics,'converged') && diagnostics.converged
    status = "PASS";
elseif isfield(diagnostics,'converged')
    status = "NONCONVERGED";
end
end

function distribution = get_latest_distribution(diagnostics,flow_name)
distribution = struct();
if ~isstruct(diagnostics) || ~isfield(diagnostics,'flow') || ~isfield(diagnostics.flow,flow_name)
    return
end
all_info = diagnostics.flow.(flow_name);
for i = numel(all_info):-1:1
    if isfield(all_info(i),'distribution') && isstruct(all_info(i).distribution) && ~isempty(fieldnames(all_info(i).distribution))
        distribution = all_info(i).distribution;
        return
    end
end
end

function [fig,missing] = create_flow_pressure_figure(air,hydrogen,coolant,case_id,status,visibility)
fig = [];
missing = strings(0,1);
has_pressure = has_data(air,'P_cell_inlet_Pa') || has_data(hydrogen,'P_cell_inlet_Pa') || has_data(coolant,'P_cell_inlet_gauge_Pa');
has_flow = has_data(air,'Q_cell_kg_s') || has_data(hydrogen,'Q_cell_kg_s') || has_data(coolant,'Q_cell_kg_s');
has_stoich = has_data(air,'Stoich_local') || has_data(hydrogen,'Stoich_local');
if ~(has_pressure || has_flow || has_stoich)
    missing(end+1,1) = "flow_pressure: diagnostics.flow.*.distribution is unavailable.";
    return
end
fig = figure('Visible',visibility,'Color','w','Position',[100 100 1200 820]);
subplot(2,2,1); hold on; grid on;
plot_if_present(air,'P_cell_inlet_Pa',1e-3,'Air inlet');
plot_if_present(air,'P_cell_outlet_Pa',1e-3,'Air outlet');
plot_if_present(hydrogen,'P_cell_inlet_Pa',1e-3,'Hydrogen inlet');
plot_if_present(hydrogen,'P_cell_outlet_Pa',1e-3,'Hydrogen outlet');
xlabel('Cell index'); ylabel('Absolute pressure (kPa)'); title('Gas-side node pressure'); show_legend();

subplot(2,2,2); hold on; grid on;
plot_if_present(coolant,'P_cell_inlet_gauge_Pa',1e-3,'Coolant inlet');
plot_if_present(coolant,'P_cell_outlet_gauge_Pa',1e-3,'Coolant outlet');
xlabel('Coolant segment index'); ylabel('Gauge pressure (kPa)'); title('Coolant node pressure'); show_legend();

subplot(2,2,3);
yyaxis left; hold on; grid on;
plot_if_present(air,'Q_cell_kg_s',1e3,'Air');
plot_if_present(hydrogen,'Q_cell_kg_s',1e3,'Hydrogen');
ylabel('Air / hydrogen inlet mass flow (g/s)');
yyaxis right; hold on;
plot_if_present(coolant,'Q_cell_kg_s',1e3,'Coolant');
ylabel('Coolant inlet mass flow (g/s)');
xlabel('Cell / coolant segment index'); title('Per-cell inlet flow'); show_legend();

subplot(2,2,4); hold on; grid on;
plot_if_present(air,'Stoich_local',1,'Air');
plot_if_present(hydrogen,'Stoich_local',1,'Hydrogen');
xlabel('Cell index'); ylabel('Local stoichiometric ratio (-)'); title('Local stoichiometry'); show_legend();
sgtitle(sprintf('%s | %s | flow and pressure',char(case_id),char(status)),'Interpreter','none');
end

function [fig,missing] = create_gas_velocity_figure(air,hydrogen,case_id,status,visibility)
fig = [];
missing = strings(0,1);
has_air = has_data(air,'u_cell_inlet_m_s') || has_data(air,'u_manifold_in_m_s');
has_hydrogen = has_data(hydrogen,'u_cell_inlet_m_s') || has_data(hydrogen,'u_manifold_in_m_s');
if ~(has_air || has_hydrogen)
    missing(end+1,1) = "gas_velocity_distribution: velocity fields are unavailable; rerun the flow solvers with the updated diagnostics.";
    return
end

fig = figure('Visible',visibility,'Color','w','Position',[100 100 1200 820]);
subplot(2,2,1); hold on; grid on;
plot_if_present(air,'u_cell_inlet_m_s',1,'Cell inlet');
plot_if_present(air,'u_cell_outlet_m_s',1,'Cell outlet');
plot_if_present(air,'u_cell_mean_m_s',1,'Cell mean');
xlabel('Cell index'); ylabel('Velocity (m/s)'); title('Air cell-channel velocity'); show_legend();

subplot(2,2,2); hold on; grid on;
plot_if_present(air,'u_manifold_in_m_s',1,'Inlet manifold');
plot_if_present(air,'u_manifold_out_m_s',1,'Outlet manifold (flow: n to 1)');
xlabel('Manifold segment index'); ylabel('Velocity (m/s)'); title('Air manifold velocity'); show_legend();

subplot(2,2,3); hold on; grid on;
plot_if_present(hydrogen,'u_cell_inlet_m_s',1,'Cell inlet');
plot_if_present(hydrogen,'u_cell_outlet_m_s',1,'Cell outlet');
plot_if_present(hydrogen,'u_cell_mean_m_s',1,'Cell mean');
xlabel('Cell index'); ylabel('Velocity (m/s)'); title('Hydrogen cell-channel velocity'); show_legend();

subplot(2,2,4); hold on; grid on;
plot_if_present(hydrogen,'u_manifold_in_m_s',1,'Inlet manifold');
plot_if_present(hydrogen,'u_manifold_out_m_s',1,'Outlet manifold (flow: n to 1)');
xlabel('Manifold segment index'); ylabel('Velocity (m/s)'); title('Hydrogen manifold velocity'); show_legend();

if ~has_air
    missing(end+1,1) = "gas_velocity_distribution: air velocity fields are unavailable.";
end
if ~has_hydrogen
    missing(end+1,1) = "gas_velocity_distribution: hydrogen velocity fields are unavailable.";
end
sgtitle(sprintf('%s | %s | air and hydrogen velocity distribution',char(case_id),char(status)),'Interpreter','none');
end

function [fig,missing] = create_pressure_components_figure(air,hydrogen,coolant,case_id,status,visibility)
fig = [];
missing = strings(0,1);
flows = {air,hydrogen,coolant};
labels = {'Air','Hydrogen','Coolant'};
if ~any(cellfun(@(x) has_data(x,'channel_dp_total_Pa'),flows))
    missing(end+1,1) = "pressure_loss_components: decomposed pressure-drop fields are unavailable.";
    return
end
fig = figure('Visible',visibility,'Color','w','Position',[100 100 1200 900]);
for i = 1:3
    subplot(3,1,i);
    yyaxis left; hold on; grid on;
    plot_if_present(flows{i},'manifold_in_dp_friction_Pa',1,'Inlet manifold friction');
    plot_if_present(flows{i},'manifold_in_dp_local_Pa',1,'Inlet manifold local');
    plot_if_present(flows{i},'manifold_out_dp_friction_Pa',1,'Outlet manifold friction');
    plot_if_present(flows{i},'manifold_out_dp_local_Pa',1,'Outlet manifold local');
    ylabel('Manifold segment pressure drop (Pa)');
    yyaxis right; hold on;
    plot_if_present(flows{i},'channel_dp_friction_Pa',1,'Channel friction');
    if has_data(flows{i},'channel_dp_inlet_local_Pa') || has_data(flows{i},'channel_dp_outlet_local_Pa')
        plot_if_present(flows{i},'channel_dp_fitting_local_Pa',1,'Channel fitted local');
        plot_if_present(flows{i},'channel_dp_inlet_local_Pa',1,'Channel inlet local');
        plot_if_present(flows{i},'channel_dp_outlet_local_Pa',1,'Channel outlet local');
    else
        plot_if_present(flows{i},'channel_dp_local_Pa',1,'Channel local (combined)');
    end
    plot_if_present(flows{i},'channel_dp_momentum_Pa',1,'Channel momentum');
    ylabel('Cell-channel pressure-drop component (Pa)');
    xlabel('Cell / coolant segment index'); title([labels{i},' pressure-loss components']); show_legend();
end
sgtitle(sprintf('%s | %s | pressure-loss composition',char(case_id),char(status)),'Interpreter','none');
end

function [fig,missing] = create_gas_channel_dp_terms_figure(air,hydrogen,case_id,status,visibility)
fig = [];
missing = strings(0,1);
has_fitted_local = has_data(air,'channel_dp_fitting_local_Pa') || ...
    has_data(hydrogen,'channel_dp_fitting_local_Pa');
has_friction = has_data(air,'channel_dp_friction_Pa') || ...
    has_data(hydrogen,'channel_dp_friction_Pa');
has_junction_local = has_sum_data(air,'channel_dp_inlet_local_Pa','channel_dp_outlet_local_Pa') || ...
    has_sum_data(hydrogen,'channel_dp_inlet_local_Pa','channel_dp_outlet_local_Pa');
if ~(has_fitted_local || has_friction || has_junction_local)
    missing(end+1,1) = "gas_channel_pressure_drop_terms: air/hydrogen channel pressure-drop terms are unavailable.";
    return
end

fig = figure('Visible',visibility,'Color','w','Position',[100 100 1200 900]);
subplot(3,1,1); hold on; grid on;
plot_if_present(air,'channel_dp_fitting_local_Pa',1,'Air');
plot_if_present(hydrogen,'channel_dp_fitting_local_Pa',1,'Hydrogen');
xlabel('Cell index'); ylabel('Pressure drop (Pa)');
title('Fitted flow-field local term: r_{x,l} u_x^2'); show_legend();

subplot(3,1,2); hold on; grid on;
plot_if_present(air,'channel_dp_friction_Pa',1,'Air');
plot_if_present(hydrogen,'channel_dp_friction_Pa',1,'Hydrogen');
xlabel('Cell index'); ylabel('Pressure drop (Pa)');
title('Flow-field friction term: r_{x,f} u_x'); show_legend();

subplot(3,1,3); hold on; grid on;
plot_sum_if_present(air,'channel_dp_inlet_local_Pa','channel_dp_outlet_local_Pa',1,'Air');
plot_sum_if_present(hydrogen,'channel_dp_inlet_local_Pa','channel_dp_outlet_local_Pa',1,'Hydrogen');
xlabel('Cell index'); ylabel('Pressure drop (Pa)');
title('Inlet/outlet local term: 0.5 rho_{mix}(r_{x,in}u_{x,in}^2 + r_{x,out}u_{x,out}^2)');
show_legend();
sgtitle(sprintf('%s | %s | gas-channel pressure-drop terms',char(case_id),char(status)),'Interpreter','none');

if ~has_fitted_local
    missing(end+1,1) = "gas_channel_pressure_drop_terms: fitted local term is unavailable.";
end
if ~has_friction
    missing(end+1,1) = "gas_channel_pressure_drop_terms: friction term is unavailable.";
end
if ~has_junction_local
    missing(end+1,1) = "gas_channel_pressure_drop_terms: inlet/outlet local term is unavailable.";
end
end

function [fig,missing] = create_channel_manifold_figure(air,hydrogen,coolant,case_id,status,visibility)
fig = [];
missing = strings(0,1);
flows = {air,hydrogen,coolant};
labels = {'Air','Hydrogen','Coolant'};
if ~any(cellfun(@(x) has_data(x,'channel_dp_total_Pa'),flows))
    missing(end+1,1) = "channel_vs_manifold_pressure: total pressure-drop fields are unavailable.";
    return
end
fig = figure('Visible',visibility,'Color','w','Position',[100 100 1200 900]);
for i = 1:3
    subplot(3,1,i);
    yyaxis left; hold on; grid on;
    plot_if_present(flows{i},'manifold_in_dp_total_Pa',1,'Inlet manifold segment');
    plot_if_present(flows{i},'manifold_out_dp_total_Pa',1,'Outlet manifold segment');
    ylabel('Manifold segment pressure drop (Pa)');
    yyaxis right; hold on;
    plot_if_present(flows{i},'channel_dp_total_Pa',1,'Cell channel');
    ylabel('Cell-channel pressure drop (Pa)');
    xlabel('Cell / coolant segment index'); title([labels{i},' channel vs manifold']); show_legend();
end
sgtitle(sprintf('%s | %s | channel and manifold pressure drop',char(case_id),char(status)),'Interpreter','none');
end

function [fig,missing] = create_electrochem_figure(final_data,case_id,status,visibility)
fig = [];
missing = strings(0,1);
if ~has_data(final_data,'V') && ~has_any_partial_pressure(final_data)
    missing(end+1,1) = "electrochem_distribution: voltage and reactant partial pressures are unavailable.";
    return
end
fig = figure('Visible',visibility,'Color','w','Position',[100 100 1200 850]);
subplot(3,1,1); hold on; grid on; plot_if_present(final_data,'V',1,'Cell voltage');
xlabel('Cell index'); ylabel('Voltage (V)'); title('Steady cell voltage'); show_legend();
subplot(3,1,2); hold on; grid on;
plot_if_present(final_data,'p_O2_inlet',1e-3,'Inlet p_{O2}');
plot_if_present(final_data,'p_O2_channel',1e-3,'Channel-average p_{O2}');
plot_if_present(final_data,'p_O2_catalyst',1e-3,'Catalyst-layer p_{O2}');
xlabel('Cell index'); ylabel('Oxygen partial pressure (kPa)'); title('Cathode reactant partial pressure'); show_legend();
subplot(3,1,3); hold on; grid on;
plot_if_present(final_data,'p_H2_inlet',1e-3,'Inlet p_{H2}');
plot_if_present(final_data,'p_H2_channel',1e-3,'Channel-average p_{H2}');
plot_if_present(final_data,'p_H2_catalyst',1e-3,'Catalyst-layer p_{H2}');
xlabel('Cell index'); ylabel('Hydrogen partial pressure (kPa)'); title('Anode reactant partial pressure'); show_legend();
sgtitle(sprintf('%s | %s | electrochemical distribution',char(case_id),char(status)),'Interpreter','none');
if ~has_data(final_data,'V'), missing(end+1,1) = "electrochem_distribution: V is unavailable."; end
missing = [missing;missing_partial_pressure_fields(final_data,"electrochem_distribution")];
end

function [fig,missing] = create_mea_temperature_figure(final_data,case_id,status,visibility)
fig = [];
missing = strings(0,1);
if ~has_data(final_data,'T_mea')
    missing(end+1,1) = "mea_temperature_distribution: T_mea is unavailable.";
    return
end

temperature = final_data.T_mea(:);
if ~isreal(temperature)
    missing(end+1,1) = "mea_temperature_distribution: T_mea contains nonreal values.";
    return
end
if any(~isfinite(temperature))
    missing(end+1,1) = "mea_temperature_distribution: nonfinite T_mea values were omitted.";
end

temperature_c = temperature-273.15;
cell_index = (1:numel(temperature_c)).';
fig = figure('Visible',visibility,'Color','w','Position',[100 100 1100 620]);
plot(cell_index,temperature_c,'LineWidth',1.35,'DisplayName','T_{mea}');
hold on; grid on;
mean_temperature = mean(temperature_c,'omitnan');
if isfinite(mean_temperature)
    yline(mean_temperature,'--','LineWidth',1.0, ...
        'DisplayName',sprintf('Mean %.2f ^\\circC',mean_temperature));
end
xlabel('Cell index');
ylabel('T_{mea} (^{\circ}C)');
title('MEA temperature distribution');
xlim([1,max(1,numel(temperature_c))]);
show_legend();
sgtitle(sprintf('%s | %s | T_{mea} distribution',char(case_id),char(status)),'Interpreter','none');
end

function [fig,missing] = create_partial_pressure_figure(final_data,case_id,status,visibility)
fig = [];
missing = strings(0,1);
if ~has_any_partial_pressure(final_data)
    missing(end+1,1) = "reactant_partial_pressure: no saved partial-pressure distribution is available.";
    return
end
fig = figure('Visible',visibility,'Color','w','Position',[100 100 1200 720]);
subplot(2,1,1); hold on; grid on;
plot_if_present(final_data,'p_O2_inlet',1e-3,'Inlet p_{O2}');
plot_if_present(final_data,'p_O2_channel',1e-3,'Channel-average p_{O2}');
plot_if_present(final_data,'p_O2_catalyst',1e-3,'Catalyst-layer p_{O2}');
xlabel('Cell index'); ylabel('Oxygen partial pressure (kPa)'); title('Cathode reactant partial pressure'); show_legend();
subplot(2,1,2); hold on; grid on;
plot_if_present(final_data,'p_H2_inlet',1e-3,'Inlet p_{H2}');
plot_if_present(final_data,'p_H2_channel',1e-3,'Channel-average p_{H2}');
plot_if_present(final_data,'p_H2_catalyst',1e-3,'Catalyst-layer p_{H2}');
xlabel('Cell index'); ylabel('Hydrogen partial pressure (kPa)'); title('Anode reactant partial pressure'); show_legend();
sgtitle(sprintf('%s | %s | available reactant partial pressures',char(case_id),char(status)),'Interpreter','none');
missing = missing_partial_pressure_fields(final_data,"reactant_partial_pressure");
end

function tf = has_any_partial_pressure(final_data)
fields = {'p_O2_inlet','p_O2_channel','p_O2_catalyst', ...
    'p_H2_inlet','p_H2_channel','p_H2_catalyst'};
tf = any(cellfun(@(name) has_data(final_data,name),fields));
end

function missing = missing_partial_pressure_fields(final_data,prefix)
fields = {'p_O2_inlet','p_O2_channel','p_O2_catalyst', ...
    'p_H2_inlet','p_H2_channel','p_H2_catalyst'};
missing = strings(0,1);
for i = 1:numel(fields)
    if ~has_data(final_data,fields{i})
        missing(end+1,1) = prefix+": "+string(fields{i})+" is unavailable."; %#ok<AGROW>
    end
end
end

function [fig,missing] = create_water_figure(final_data,case_id,status,visibility)
fig = [];
missing = strings(0,1);
has_lambda = has_data(final_data,'Lamda_matrix');
has_saturation = has_data(final_data,'S_matrix');
if ~(has_lambda || has_saturation)
    missing(end+1,1) = "water_distribution: Lamda_matrix and S_matrix are unavailable.";
    return
end
fig = figure('Visible',visibility,'Color','w','Position',[100 100 1250 850]);
subplot(2,2,1); hold on; grid on;
if has_lambda
    matrix = final_data.Lamda_matrix;
    plot(1:size(matrix,1),mean(matrix,2,'omitnan'),'LineWidth',1.2,'DisplayName','Mean');
    plot(1:size(matrix,1),min(matrix,[],2,'omitnan'),'LineWidth',1.2,'DisplayName','Minimum');
end
xlabel('Cell index'); ylabel('Membrane water content, \lambda (-)'); title('Membrane water content'); show_legend();
subplot(2,2,2);
if has_lambda, imagesc(final_data.Lamda_matrix'); axis xy; colorbar; else, axis off; end
xlabel('Cell index'); ylabel('Layer index'); title('\lambda heatmap');
subplot(2,2,3); hold on; grid on;
if has_saturation
    matrix = final_data.S_matrix;
    plot(1:size(matrix,1),mean(matrix,2,'omitnan'),'LineWidth',1.2,'DisplayName','Mean');
    plot(1:size(matrix,1),max(matrix,[],2,'omitnan'),'LineWidth',1.2,'DisplayName','Maximum');
end
xlabel('Cell index'); ylabel('Liquid saturation, S (-)'); title('Liquid-water saturation'); show_legend();
subplot(2,2,4);
if has_saturation, imagesc(final_data.S_matrix'); axis xy; colorbar; else, axis off; end
xlabel('Cell index'); ylabel('Layer/interface index'); title('S heatmap');
sgtitle(sprintf('%s | %s | water distribution',char(case_id),char(status)),'Interpreter','none');
if ~has_lambda, missing(end+1,1) = "water_distribution: Lamda_matrix is unavailable."; end
if ~has_saturation, missing(end+1,1) = "water_distribution: S_matrix is unavailable."; end
end

function plot_if_present(data,field_name,scale,label)
if has_data(data,field_name)
    values = data.(field_name);
    values = values(:)*scale;
    plot(1:numel(values),values,'LineWidth',1.15,'DisplayName',label);
end
end

function plot_sum_if_present(data,first_field,second_field,scale,label)
if has_sum_data(data,first_field,second_field)
    first_values = data.(first_field);
    second_values = data.(second_field);
    first_values = first_values(:);
    second_values = second_values(:);
    values = (first_values+second_values)*scale;
    plot(1:numel(values),values,'LineWidth',1.15,'DisplayName',label);
end
end

function tf = has_sum_data(data,first_field,second_field)
tf = has_data(data,first_field) && has_data(data,second_field) && ...
    numel(data.(first_field))==numel(data.(second_field));
end

function tf = has_data(data,field_name)
tf = isstruct(data) && isfield(data,field_name) && isnumeric(data.(field_name)) && ...
    ~isempty(data.(field_name)) && any(isfinite(data.(field_name)(:)));
end

function show_legend()
if ~isempty(findobj(gca,'Type','line'))
    legend('Location','best');
end
end

function [png_path,ok] = save_figure_if_available(fig,output_dir,stem,suffix,save_fig)
png_path = '';
ok = ~isempty(fig) && isgraphics(fig);
if ~ok, return, end
png_path = fullfile(output_dir,[stem,'_',suffix,'.png']);
try
    exportgraphics(fig,png_path,'Resolution',180);
catch
    saveas(fig,png_path);
end
if save_fig
    savefig(fig,fullfile(output_dir,[stem,'_',suffix,'.fig']));
end
close(fig);
end

function stem = make_case_stem(case_id,input_data)
temperature = get_field(input_data,'T_in_C',NaN);
pressure = get_field(input_data,'P_cathode_kPa',NaN);
current_density = get_field(input_data,'I_A_m2',NaN);
stoich_air = get_field(input_data,'Stoich_air',NaN);
stoich_hyd = get_field(input_data,'Stoich_hyd',NaN);
rh_cathode = get_field(input_data,'RH_cathode',NaN);
rh_anode = get_field(input_data,'RH_anode',NaN);
if ~(isnumeric(rh_anode) && isscalar(rh_anode) && isfinite(rh_anode)) && ...
        isstruct(input_data) && isfield(input_data,'options') && isstruct(input_data.options)
    rh_anode = get_field(input_data.options,'RH_anode',NaN);
end
stem = sprintf(['%s_temp_%sC_pressure_%skPa_current_%sA_m2_rh_cathode_%s_rh_anode_%s_', ...
    'stoich_air_%s_stoich_hyd_%s'], ...
    char(case_id),number_token(temperature),number_token(pressure), ...
    number_token(current_density), ...
    number_token(rh_cathode),number_token(rh_anode), ...
    number_token(stoich_air),number_token(stoich_hyd));
stem = regexprep(stem,'[^A-Za-z0-9_-]','_');
end

function token = number_token(value)
if ~(isnumeric(value) && isscalar(value) && isfinite(value))
    token = 'unknown';
    return
end
token = regexprep(sprintf('%.6g',value),'\.','p');
token = regexprep(token,'-','m');
end

function value = get_field(data,field_name,default_value)
value = default_value;
if isstruct(data) && isfield(data,field_name) && ~isempty(data.(field_name))
    value = data.(field_name);
end
end

function write_case_report(path,mat_file,case_id,status,files,missing)
fid = fopen(path,'w','n','UTF-8');
if fid<0
    warning('PemfcSteadyPlot:ReportWriteFailed','无法写入绘图报告: %s',path);
    return
end
cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'Source MAT: %s\n',mat_file);
fprintf(fid,'Case: %s\nStatus: %s\n',char(case_id),char(status));
fprintf(fid,'Generated files:\n');
for i = 1:numel(files), fprintf(fid,'  %s\n',char(files(i))); end
fprintf(fid,'Missing/skipped fields:\n');
if isempty(missing), fprintf(fid,'  none\n'); end
for i = 1:numel(missing), fprintf(fid,'  %s\n',char(missing(i))); end
end
