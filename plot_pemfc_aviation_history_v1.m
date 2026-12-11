function plot_paths = plot_pemfc_aviation_history_v1(history_mat_file,options)
%PLOT_PEMFC_AVIATION_HISTORY_V1 绘制20 min航空飞行剖面历史结果。
%
% 无输入调用：
%   plot_pemfc_aviation_history_v1();
%
% 指定文件调用：
%   plot_pemfc_aviation_history_v1('aviation_profile_results/example.mat');
%
% 批处理调用：
%   options = struct('figure_visible',false,'save_png',true);
%   paths = plot_pemfc_aviation_history_v1([],options);

this_dir = fileparts(mfilename('fullpath'));
if nargin < 1 || isempty(history_mat_file)
    history_mat_file = fullfile(this_dir,'aviation_profile_results', ...
        'aviation_BOL_1200s_dt_1_20260811_071302.mat');
end
if nargin < 2 || isempty(options)
    options = struct();
end

history_mat_file = char(string(history_mat_file));
if exist(history_mat_file,'file') ~= 2
    error('AviationPlot:FileNotFound', ...
        '找不到航空飞行剖面历史文件：%s',history_mat_file);
end

[mat_dir,mat_name] = fileparts(history_mat_file);
options = normalize_options(options,fullfile(mat_dir,[mat_name '_plots']));
if (options.save_png || options.save_fig) && exist(options.output_dir,'dir') ~= 7
    mkdir(options.output_dir);
end

fprintf('\n读取航空飞行剖面历史文件：\n  %s\n',history_mat_file);
data = load(history_mat_file,'stack_table','hist');
if ~isfield(data,'stack_table') || ~istable(data.stack_table)
    error('AviationPlot:MissingStackTable','MAT文件缺少 stack_table。');
end
if ~isfield(data,'hist') || ~isstruct(data.hist)
    error('AviationPlot:MissingHistory','MAT文件缺少 hist。');
end

stack_table = data.stack_table;
hist = data.hist;
clear data

required_table_fields = { ...
    't_s','i_current_A_cm2','P_inlet_air_Pa','P_inlet_h2_Pa', ...
    'T_inlet_air_K','T_inlet_h2_K','RH_in_air_frac','RH_in_h2_frac', ...
    'stoich_air_target','stoich_h2_target','Q_coolant_L_min', ...
    'V_stack_V','P_stack_W','P_net_W','V_cell_mean_V', ...
    'V_cell_min_V','V_cell_max_V','CV_V_pct','T_mea_mean_K', ...
    'T_mea_max_K','m_air_target_kg_s','m_air_actual_kg_s', ...
    'stoich_air_boundary_target','stoich_air_boundary_actual', ...
    'P_outlet_air_Pa','m_h2_target_kg_s','m_h2_actual_kg_s', ...
    'stoich_h2_boundary_target','stoich_h2_boundary_actual', ...
    'P_outlet_h2_Pa'};
require_table_fields(stack_table,required_table_fields);
required_hist_fields = {'t','V','T_mea','ccl','air','hyd','metrics'};
require_struct_fields(hist,required_hist_fields,'hist');

t_s = double(stack_table.t_s(:));
t_min = t_s/60;
n_time = numel(t_s);
if size(hist.V,1) ~= n_time || size(hist.T_mea,1) ~= n_time
    error('AviationPlot:HistorySizeMismatch', ...
        'hist.V、hist.T_mea 与 stack_table 的时间长度不一致。');
end
n_cell = size(hist.V,2);
% 3.5 min同时标记起飞阶段中“快速加载”与“峰值保持”的分界。
phase_boundaries_min = [3 3.5 4 16];
time_limits_min = [min(t_min),max(t_min)];

visible_value = on_off(options.figure_visible);
plot_paths = struct();

%% 图1：飞行工况和入口边界
fig = make_figure(visible_value,'航空飞行剖面工况',[80 50 1350 900]);
tl = tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');

ax = nexttile(tl,1);
plot(ax,t_min,stack_table.i_current_A_cm2,'LineWidth',1.8, ...
    'Color',[0.0000 0.4470 0.7410]);
ylabel(ax,'电流密度 (A/cm^2)');
title(ax,'负载变化');
decorate_time_axis(ax,time_limits_min,phase_boundaries_min);

ax = nexttile(tl,2);
plot(ax,t_min,stack_table.P_inlet_h2_Pa/1e3,'LineWidth',1.8, ...
    'Color',[0.8500 0.3250 0.0980]);
hold(ax,'on');
plot(ax,t_min,stack_table.P_inlet_air_Pa/1e3,'--','LineWidth',1.8, ...
    'Color',[0.4940 0.1840 0.5560]);
ylabel(ax,'入口绝对压力 (kPa)');
title(ax,'阴阳极入口压力');
legend(ax,{'阳极氢气','阴极空气'},'Location','best');
decorate_time_axis(ax,time_limits_min,phase_boundaries_min);

ax = nexttile(tl,3);
yyaxis(ax,'left');
plot(ax,t_min,stack_table.T_inlet_h2_K-273.15,'LineWidth',1.7);
hold(ax,'on');
plot(ax,t_min,stack_table.T_inlet_air_K-273.15,'--','LineWidth',1.7);
ylabel(ax,'入口温度 (°C)');
yyaxis(ax,'right');
plot(ax,t_min,stack_table.Q_coolant_L_min,'-.','LineWidth',1.7);
ylabel(ax,'冷却液流量 (L/min)');
title(ax,'入口温度与冷却液流量');
legend(ax,{'阳极入口温度','阴极入口温度','冷却液流量'}, ...
    'Location','best');
decorate_time_axis(ax,time_limits_min,phase_boundaries_min);

ax = nexttile(tl,4);
plot(ax,t_min,stack_table.RH_in_h2_frac,'LineWidth',1.7);
hold(ax,'on');
plot(ax,t_min,stack_table.RH_in_air_frac,'--','LineWidth',1.7);
plot(ax,t_min,stack_table.stoich_h2_target,'LineWidth',1.7);
plot(ax,t_min,stack_table.stoich_air_target,'--','LineWidth',1.7);
ylabel(ax,'无量纲');
title(ax,'入口相对湿度与目标过量比');
legend(ax,{'阳极RH','阴极RH','阳极过量比','阴极过量比'}, ...
    'Location','best');
decorate_time_axis(ax,time_limits_min,phase_boundaries_min);

xlabel_all(tl,'时间 (min)');
title(tl,'航空飞行剖面外部工况');
plot_paths.operating_conditions = finish_figure( ...
    fig,options,'01_aviation_operating_conditions');

%% 图2：混合边界跟踪
fig = make_figure(visible_value,'混合边界跟踪',[60 35 1450 930]);
tl = tiledlayout(fig,3,2,'TileSpacing','compact','Padding','compact');

ax = nexttile(tl,1);
plot_target_actual(ax,t_min,1e3*stack_table.m_air_target_kg_s, ...
    1e3*stack_table.m_air_actual_kg_s,'质量流量 (g/s)', ...
    '阴极空气入口质量流量');
decorate_time_axis(ax,time_limits_min,phase_boundaries_min);

ax = nexttile(tl,2);
plot_target_actual(ax,t_min,1e3*stack_table.m_h2_target_kg_s, ...
    1e3*stack_table.m_h2_actual_kg_s,'质量流量 (g/s)', ...
    '阳极氢气入口质量流量');
decorate_time_axis(ax,time_limits_min,phase_boundaries_min);

ax = nexttile(tl,3);
plot_target_actual(ax,t_min,stack_table.stoich_air_boundary_target, ...
    stack_table.stoich_air_boundary_actual,'过量比', ...
    '阴极过量比跟踪');
decorate_time_axis(ax,time_limits_min,phase_boundaries_min);

ax = nexttile(tl,4);
plot_target_actual(ax,t_min,stack_table.stoich_h2_boundary_target, ...
    stack_table.stoich_h2_boundary_actual,'过量比', ...
    '阳极过量比跟踪');
decorate_time_axis(ax,time_limits_min,phase_boundaries_min);

ax = nexttile(tl,5);
plot(ax,t_min,stack_table.P_inlet_air_Pa/1e3,'--','LineWidth',1.7);
hold(ax,'on');
plot(ax,t_min,stack_table.P_outlet_air_Pa/1e3,'LineWidth',1.7);
ylabel(ax,'绝对压力 (kPa)');
title(ax,'阴极求解出口压力');
legend(ax,{'入口','出口'},'Location','best');
decorate_time_axis(ax,time_limits_min,phase_boundaries_min);

ax = nexttile(tl,6);
plot(ax,t_min,stack_table.P_inlet_h2_Pa/1e3,'--','LineWidth',1.7);
hold(ax,'on');
plot(ax,t_min,stack_table.P_outlet_h2_Pa/1e3,'LineWidth',1.7);
ylabel(ax,'绝对压力 (kPa)');
title(ax,'阳极求解出口压力');
legend(ax,{'入口','出口'},'Location','best');
decorate_time_axis(ax,time_limits_min,phase_boundaries_min);

xlabel_all(tl,'时间 (min)');
title(tl,'混合边界模式：目标流量约束与求解出口压力');
plot_paths.mixed_boundary = finish_figure( ...
    fig,options,'02_mixed_boundary_tracking');

%% 图3：电堆性能
fig = make_figure(visible_value,'电堆性能响应',[80 50 1350 900]);
tl = tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');

ax = nexttile(tl,1);
plot(ax,t_min,stack_table.V_stack_V,'LineWidth',1.8);
ylabel(ax,'电堆电压 (V)');
title(ax,'电堆电压');
decorate_time_axis(ax,time_limits_min,phase_boundaries_min);

ax = nexttile(tl,2);
plot(ax,t_min,stack_table.P_stack_W/1e3,'LineWidth',1.8);
hold(ax,'on');
plot(ax,t_min,stack_table.P_net_W/1e3,'--','LineWidth',1.8);
ylabel(ax,'功率 (kW)');
title(ax,'总功率与净功率');
legend(ax,{'电堆总功率','系统净功率'},'Location','best');
decorate_time_axis(ax,time_limits_min,phase_boundaries_min);

ax = nexttile(tl,3);
plot_voltage_envelope(ax,t_min,stack_table.V_cell_min_V, ...
    stack_table.V_cell_mean_V,stack_table.V_cell_max_V);
ylabel(ax,'单电池电压 (V)');
title(ax,'350片单电池电压包络');
decorate_time_axis(ax,time_limits_min,phase_boundaries_min);

ax = nexttile(tl,4);
plot(ax,t_min,stack_table.CV_V_pct,'LineWidth',1.8);
ylabel(ax,'电压变异系数 (%)');
title(ax,'单电池电压一致性');
decorate_time_axis(ax,time_limits_min,phase_boundaries_min);

xlabel_all(tl,'时间 (min)');
title(tl,'航空飞行剖面下的电堆性能响应');
plot_paths.stack_performance = finish_figure( ...
    fig,options,'03_stack_performance');

%% 图4：单电池空间热图和典型时刻剖面
fig = make_figure(visible_value,'单电池空间分布',[40 25 1500 950]);
tl = tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');

ax = nexttile(tl,1);
imagesc(ax,t_min,1:n_cell,hist.V.');
set(ax,'YDir','normal');
xlabel(ax,'时间 (min)');
ylabel(ax,'单电池编号');
title(ax,'单电池电压时空分布 (V)');
colorbar(ax);
colormap(ax,turbo(256));
add_phase_lines(ax,phase_boundaries_min);

ax = nexttile(tl,2);
imagesc(ax,t_min,1:n_cell,hist.T_mea.'-273.15);
set(ax,'YDir','normal');
xlabel(ax,'时间 (min)');
ylabel(ax,'单电池编号');
title(ax,'MEA温度时空分布 (°C)');
colorbar(ax);
colormap(ax,turbo(256));
add_phase_lines(ax,phase_boundaries_min);

profile_times_min = [3 3.5 4 10 16 20];
[profile_rows,profile_labels] = nearest_profile_rows( ...
    t_min,profile_times_min);
colors = lines(numel(profile_rows));

ax = nexttile(tl,3);
hold(ax,'on');
for k = 1:numel(profile_rows)
    plot(ax,1:n_cell,hist.V(profile_rows(k),:), ...
        'LineWidth',1.35,'Color',colors(k,:));
end
xlabel(ax,'单电池编号');
ylabel(ax,'单电池电压 (V)');
title(ax,'典型时刻电压沿电堆分布');
legend(ax,profile_labels,'Location','best');
grid(ax,'on'); box(ax,'on');

ax = nexttile(tl,4);
hold(ax,'on');
for k = 1:numel(profile_rows)
    plot(ax,1:n_cell,hist.T_mea(profile_rows(k),:)-273.15, ...
        'LineWidth',1.35,'Color',colors(k,:));
end
xlabel(ax,'单电池编号');
ylabel(ax,'MEA温度 (°C)');
title(ax,'典型时刻温度沿电堆分布');
legend(ax,profile_labels,'Location','best');
grid(ax,'on'); box(ax,'on');

title(tl,'350片单电池电压与温度非均匀性');
plot_paths.cell_spatial = finish_figure( ...
    fig,options,'04_cell_voltage_temperature_spatial');

%% 图5：第175片CCL局部状态
ccl = hist.ccl;
required_ccl_fields = {'cell_ids','V_ccl_rhe_V','eta_ohm_V','eta_a_V', ...
    'eta_c_V','E_thermo_V','V_ccl_identity_residual_V','T_ccl_K', ...
    'RH_ccl_frac','pO2_ccl_Pa','pH2_acl_Pa','C_O2_ccl_mol_m3', ...
    'C_H2_acl_mol_m3','lambda_ccl','s_ccl'};
require_struct_fields(ccl,required_ccl_fields,'hist.ccl');
ccl_column = find(ccl.cell_ids == 175,1);
if isempty(ccl_column)
    ccl_column = 1;
end
ccl_cell_id = ccl.cell_ids(ccl_column);
if ccl_cell_id < 1 || ccl_cell_id > n_cell
    error('AviationPlot:InvalidCCLCell','CCL单电池编号超出范围。');
end

fig = make_figure(visible_value,sprintf('Cell %d CCL状态',ccl_cell_id), ...
    [45 25 1500 950]);
tl = tiledlayout(fig,3,2,'TileSpacing','compact','Padding','compact');

ax = nexttile(tl,1);
plot(ax,t_min,hist.V(:,ccl_cell_id),'LineWidth',1.6);
hold(ax,'on');
plot(ax,t_min,ccl.V_ccl_rhe_V(:,ccl_column),'LineWidth',1.6);
plot(ax,t_min,ccl.E_thermo_V(:,ccl_column),'--','LineWidth',1.6);
ylabel(ax,'电位 (V)');
title(ax,'单电池与CCL局部电位');
legend(ax,{'V_{cell}','V_{CCL,RHE}','E_{thermo}'},'Location','best');
decorate_time_axis(ax,time_limits_min,phase_boundaries_min);

ax = nexttile(tl,2);
plot(ax,t_min,ccl.eta_a_V(:,ccl_column),'LineWidth',1.6);
hold(ax,'on');
plot(ax,t_min,ccl.eta_ohm_V(:,ccl_column),'LineWidth',1.6);
plot(ax,t_min,ccl.eta_c_V(:,ccl_column),'LineWidth',1.6);
ylabel(ax,'过电位 (V)');
title(ax,'过电位分解');
legend(ax,{'阳极活化','欧姆','阴极活化'},'Location','best');
decorate_time_axis(ax,time_limits_min,phase_boundaries_min);

ax = nexttile(tl,3);
yyaxis(ax,'left');
plot(ax,t_min,ccl.T_ccl_K(:,ccl_column)-273.15,'LineWidth',1.6);
ylabel(ax,'CCL温度 (°C)');
yyaxis(ax,'right');
plot(ax,t_min,100*ccl.RH_ccl_frac(:,ccl_column),'--','LineWidth',1.6);
ylabel(ax,'CCL相对湿度 (%)');
title(ax,'CCL温湿度');
decorate_time_axis(ax,time_limits_min,phase_boundaries_min);

ax = nexttile(tl,4);
yyaxis(ax,'left');
plot(ax,t_min,ccl.lambda_ccl(:,ccl_column),'LineWidth',1.6);
ylabel(ax,'膜含水量 \lambda');
yyaxis(ax,'right');
plot(ax,t_min,100*ccl.s_ccl(:,ccl_column),'--','LineWidth',1.6);
ylabel(ax,'液态水饱和度 (%)');
title(ax,'CCL水状态');
decorate_time_axis(ax,time_limits_min,phase_boundaries_min);

ax = nexttile(tl,5);
plot(ax,t_min,ccl.pO2_ccl_Pa(:,ccl_column)/1e3,'LineWidth',1.6);
hold(ax,'on');
plot(ax,t_min,ccl.pH2_acl_Pa(:,ccl_column)/1e3,'--','LineWidth',1.6);
ylabel(ax,'局部分压 (kPa)');
title(ax,'CCL/ACL局部气体分压');
legend(ax,{'pO_2, CCL','pH_2, ACL'},'Location','best');
decorate_time_axis(ax,time_limits_min,phase_boundaries_min);

ax = nexttile(tl,6);
plot(ax,t_min,ccl.C_O2_ccl_mol_m3(:,ccl_column),'LineWidth',1.6);
hold(ax,'on');
plot(ax,t_min,ccl.C_H2_acl_mol_m3(:,ccl_column),'--','LineWidth',1.6);
ylabel(ax,'浓度 (mol/m^3)');
title(ax,'CCL/ACL局部气体浓度');
legend(ax,{'C_{O_2}, CCL','C_{H_2}, ACL'},'Location','best');
decorate_time_axis(ax,time_limits_min,phase_boundaries_min);

xlabel_all(tl,'时间 (min)');
title(tl,sprintf('第%d片单电池CCL退化模型输入状态',ccl_cell_id));
plot_paths.ccl_states = finish_figure( ...
    fig,options,sprintf('05_cell%03d_CCL_states',ccl_cell_id));

%% 图6：流量约束、质量守恒与反向流动诊断
air_flow_error_pct = safe_relative_percent( ...
    stack_table.m_air_actual_kg_s,stack_table.m_air_target_kg_s);
hyd_flow_error_pct = safe_relative_percent( ...
    stack_table.m_h2_actual_kg_s,stack_table.m_h2_target_kg_s);
air_mass_residual = metric_series(hist.metrics,'air_mass_residual',n_time);
hyd_mass_residual = metric_series(hist.metrics,'hyd_mass_residual',n_time);
air_q_min = min(hist.air.Q_entry,[],2);
hyd_q_min = min(hist.hyd.Q_entry,[],2);

fig = make_figure(visible_value,'求解与物理诊断',[55 30 1450 930]);
tl = tiledlayout(fig,3,2,'TileSpacing','compact','Padding','compact');

ax = nexttile(tl,1);
plot(ax,t_min,air_flow_error_pct,'LineWidth',1.6);
ylabel(ax,'相对残差 (%)');
title(ax,sprintf('阴极入口流量约束，max |r| = %.3g%%', ...
    max(abs(air_flow_error_pct),[],'omitnan')));
decorate_time_axis(ax,time_limits_min,phase_boundaries_min);

ax = nexttile(tl,2);
plot(ax,t_min,hyd_flow_error_pct,'LineWidth',1.6);
ylabel(ax,'相对残差 (%)');
title(ax,sprintf('阳极入口流量约束，max |r| = %.3g%%', ...
    max(abs(hyd_flow_error_pct),[],'omitnan')));
decorate_time_axis(ax,time_limits_min,phase_boundaries_min);

ax = nexttile(tl,3);
semilogy(ax,t_min,max(abs(air_mass_residual),realmin), ...
    'LineWidth',1.5);
hold(ax,'on');
semilogy(ax,t_min,max(abs(hyd_mass_residual),realmin),'--', ...
    'LineWidth',1.5);
ylabel(ax,'|质量守恒残差|');
title(ax,'流动网络质量守恒');
legend(ax,{'阴极空气','阳极氢气'},'Location','best');
decorate_time_axis(ax,time_limits_min,phase_boundaries_min);

ax = nexttile(tl,4);
plot(ax,t_min,(stack_table.P_inlet_air_Pa-stack_table.P_outlet_air_Pa)/1e3, ...
    'LineWidth',1.6);
hold(ax,'on');
plot(ax,t_min,(stack_table.P_inlet_h2_Pa-stack_table.P_outlet_h2_Pa)/1e3, ...
    '--','LineWidth',1.6);
ylabel(ax,'入口—出口压降 (kPa)');
title(ax,'求解得到的网络压降');
legend(ax,{'阴极空气','阳极氢气'},'Location','best');
decorate_time_axis(ax,time_limits_min,phase_boundaries_min);

ax = nexttile(tl,5);
plot(ax,t_min,1e3*air_q_min,'LineWidth',1.6);
hold(ax,'on');
plot(ax,t_min,1e3*hyd_q_min,'--','LineWidth',1.6);
yline(ax,0,'k:','HandleVisibility','off');
ylabel(ax,'最小单体入口流量 (g/s)');
title(ax,'反向流动检查：低于零表示反向流动');
legend(ax,{'阴极空气','阳极氢气'},'Location','best');
decorate_time_axis(ax,time_limits_min,phase_boundaries_min);

ax = nexttile(tl,6);
plot(ax,t_min,1e6*ccl.V_ccl_identity_residual_V(:,ccl_column), ...
    'LineWidth',1.6);
yline(ax,0,'k:','HandleVisibility','off');
ylabel(ax,'CCL电位重构残差 (\muV)');
title(ax,sprintf('第%d片CCL电位恒等式检查',ccl_cell_id));
decorate_time_axis(ax,time_limits_min,phase_boundaries_min);

xlabel_all(tl,'时间 (min)');
title(tl,'混合边界与CCL数据质量诊断');
plot_paths.diagnostics = finish_figure( ...
    fig,options,'06_solver_and_physical_diagnostics');

fprintf('\n航空飞行剖面绘图完成，共生成6组图。\n');
if options.save_png || options.save_fig
    fprintf('输出目录：%s\n',options.output_dir);
end
fprintf('时间点：%d；单电池数：%d；CCL代表单体：%d。\n', ...
    n_time,n_cell,ccl_cell_id);
end

function options = normalize_options(options,default_output_dir)
if ~isstruct(options) || ~isscalar(options)
    error('AviationPlot:InvalidOptions','options必须为标量结构体。');
end
defaults = struct( ...
    'output_dir',default_output_dir, ...
    'save_png',true, ...
    'save_fig',false, ...
    'figure_visible',true, ...
    'close_after_save',false, ...
    'resolution_dpi',300);
names = fieldnames(options);
for k = 1:numel(names)
    if ~isfield(defaults,names{k})
        error('AviationPlot:UnknownOption','未知options字段：%s',names{k});
    end
    defaults.(names{k}) = options.(names{k});
end
options = defaults;
options.output_dir = char(string(options.output_dir));
options.save_png = logical_scalar(options.save_png,'save_png');
options.save_fig = logical_scalar(options.save_fig,'save_fig');
options.figure_visible = logical_scalar( ...
    options.figure_visible,'figure_visible');
options.close_after_save = logical_scalar( ...
    options.close_after_save,'close_after_save');
if ~isnumeric(options.resolution_dpi) || ~isscalar(options.resolution_dpi) || ...
        ~isfinite(options.resolution_dpi) || options.resolution_dpi <= 0
    error('AviationPlot:InvalidResolution', ...
        'resolution_dpi必须为正的有限标量。');
end
end

function value = logical_scalar(value,name)
if ~(islogical(value) || isnumeric(value)) || ~isscalar(value) || ...
        ~isfinite(double(value))
    error('AviationPlot:InvalidLogical','%s必须为逻辑标量。',name);
end
value = logical(value);
end

function require_table_fields(tbl,names)
missing = names(~ismember(names,tbl.Properties.VariableNames));
if ~isempty(missing)
    error('AviationPlot:MissingTableFields', ...
        'stack_table缺少字段：%s',strjoin(missing,', '));
end
end

function require_struct_fields(value,names,label)
missing = names(~isfield(value,names));
if ~isempty(missing)
    error('AviationPlot:MissingStructFields', ...
        '%s缺少字段：%s',label,strjoin(missing,', '));
end
end

function fig = make_figure(visible_value,name,position)
fig = figure('Visible',visible_value,'Color','w','Name',name, ...
    'Position',position);
end

function value = on_off(flag)
if flag
    value = 'on';
else
    value = 'off';
end
end

function decorate_time_axis(ax,time_limits,phase_boundaries)
xlim(ax,time_limits);
grid(ax,'on');
box(ax,'on');
add_phase_lines(ax,phase_boundaries);
set(ax,'FontName','Microsoft YaHei','FontSize',10,'LineWidth',0.9);
end

function add_phase_lines(ax,phase_boundaries)
for k = 1:numel(phase_boundaries)
    xline(ax,phase_boundaries(k),':','Color',[0.35 0.35 0.35], ...
        'LineWidth',1.0,'HandleVisibility','off');
end
end

function xlabel_all(layout,label_text)
ax = findall(layout.Parent,'Type','axes');
for k = 1:numel(ax)
    if ~isempty(ax(k).Tag) && strcmp(ax(k).Tag,'Colorbar')
        continue;
    end
    xlabel(ax(k),label_text);
end
end

function plot_target_actual(ax,t,target,actual,y_label,title_text)
plot(ax,t,target,'k--','LineWidth',1.7);
hold(ax,'on');
plot(ax,t,actual,'LineWidth',1.7,'Color',[0.0000 0.4470 0.7410]);
ylabel(ax,y_label);
title(ax,title_text);
legend(ax,{'目标值','实际值'},'Location','best');
end

function plot_voltage_envelope(ax,t,v_min,v_mean,v_max)
fill(ax,[t;flipud(t)],[v_min;flipud(v_max)], ...
    [0.75 0.85 0.98],'FaceAlpha',0.55,'EdgeColor','none', ...
    'DisplayName','最小—最大范围');
hold(ax,'on');
plot(ax,t,v_min,'--','LineWidth',1.0,'Color',[0.2 0.45 0.75], ...
    'HandleVisibility','off');
plot(ax,t,v_max,'--','LineWidth',1.0,'Color',[0.2 0.45 0.75], ...
    'HandleVisibility','off');
plot(ax,t,v_mean,'LineWidth',1.8,'Color',[0.00 0.25 0.65], ...
    'DisplayName','平均电压');
legend(ax,'Location','best');
end

function [rows,labels] = nearest_profile_rows(t_min,requested_times)
rows = zeros(size(requested_times));
actual_times = zeros(size(requested_times));
for k = 1:numel(requested_times)
    [~,rows(k)] = min(abs(t_min-requested_times(k)));
    actual_times(k) = t_min(rows(k));
end
[rows,unique_idx] = unique(rows,'stable');
actual_times = actual_times(unique_idx);
labels = arrayfun(@(x) sprintf('%.1f min',x),actual_times, ...
    'UniformOutput',false);
end

function value = safe_relative_percent(actual,target)
actual = double(actual(:));
target = double(target(:));
value = nan(size(target));
mask = isfinite(actual) & isfinite(target) & abs(target) > realmin;
value(mask) = 100*(actual(mask)-target(mask))./target(mask);
end

function values = metric_series(metrics,field_name,n_time)
values = nan(n_time,1);
n = min(n_time,numel(metrics));
for k = 1:n
    if isfield(metrics(k),field_name)
        value = metrics(k).(field_name);
        if isnumeric(value) && isscalar(value)
            values(k) = double(value);
        end
    end
end
end

function paths = finish_figure(fig,options,base_name)
paths = struct('png','','fig','');
set(findall(fig,'Type','axes'),'FontName','Microsoft YaHei');
drawnow;
if options.save_png
    paths.png = fullfile(options.output_dir,[base_name '.png']);
    exportgraphics(fig,paths.png,'Resolution',options.resolution_dpi);
end
if options.save_fig
    paths.fig = fullfile(options.output_dir,[base_name '.fig']);
    savefig(fig,paths.fig);
end
if options.close_after_save || ~options.figure_visible
    close(fig);
end
end
