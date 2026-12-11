%% plot_pemfc_aviation_operating_profile_v1.m
% 单独绘制当前20 min航空工况，不运行PEMFC瞬态求解器。

clear; clc;

%% 时间设置
SIMULATION_END_TIME_S = 20 * 60;
SIMULATION_TIME_STEP_S = 1.0;

t_s = (0:SIMULATION_TIME_STEP_S:SIMULATION_END_TIME_S).';
t_min = t_s / 60;

%% 当前航空工况
i_current_A_cm2 = zeros(size(t_s));
P_anode_kPa = zeros(size(t_s));
P_cathode_kPa = zeros(size(t_s));

% 0-3 min：地面准备
mask = t_s < 3*60;
i_current_A_cm2(mask) = 1.0;
P_anode_kPa(mask) = 270;
P_cathode_kPa(mask) = 250;

% 3-3.5 min：起飞线性加载
mask = t_s >= 3*60 & t_s < 3.5*60;
i_current_A_cm2(mask) = 1.0 + (t_s(mask)-3*60)/60;
P_anode_kPa(mask) = 270;
P_cathode_kPa(mask) = 250;

% 3.5-4 min：起飞峰值保持
mask = t_s >= 3.5*60 & t_s < 4*60;
i_current_A_cm2(mask) = 1.5;
P_anode_kPa(mask) = 270;
P_cathode_kPa(mask) = 250;

% 4-16 min：爬升，压力和电流密度线性下降
mask = t_s >= 4*60 & t_s < 16*60;
i_current_A_cm2(mask) = 1.5 - 0.05*(t_s(mask)-4*60)/60;
P_anode_kPa(mask) = 270 - 5*(t_s(mask)-4*60)/60;
P_cathode_kPa(mask) = 250 - 5*(t_s(mask)-4*60)/60;

% 16-20 min：巡航保持
mask = t_s >= 16*60;
i_current_A_cm2(mask) = 0.9;
P_anode_kPa(mask) = 210;
P_cathode_kPa(mask) = 190;

%% 绘图
fig = figure('Color','w','Name','PEMFC航空工况设置', ...
    'Position',[100 100 1050 520]);
ax = axes(fig);
hold(ax,'on');

yyaxis(ax,'left');
h_current = plot(ax,t_min,i_current_A_cm2, ...
    'Color',[0.0000 0.4470 0.7410],'LineWidth',2.2);
ylabel(ax,'电流密度 (A/cm^2)');
ylim(ax,[0.8 1.6]);

yyaxis(ax,'right');
h_anode = plot(ax,t_min,P_anode_kPa, ...
    'Color',[0.8500 0.3250 0.0980],'LineWidth',2.2);
h_cathode = plot(ax,t_min,P_cathode_kPa,'--', ...
    'Color',[0.6350 0.0780 0.1840],'LineWidth',2.2);
ylabel(ax,'入口绝对压力 (kPa)');
ylim(ax,[180 280]);

phase_boundaries_min = [3 3.5 4 16];
for k = 1:numel(phase_boundaries_min)
    xline(ax,phase_boundaries_min(k),'--', ...
        'Color',[0.55 0.55 0.55],'LineWidth',1.0, ...
        'HandleVisibility','off');
end

phase_centers_min = [1.5 3.5 10 18];
phase_names = {'地面准备',sprintf('起飞\n（加载/保持）'),'爬升','巡航'};
for k = 1:numel(phase_names)
    text(ax,phase_centers_min(k),277,phase_names{k}, ...
        'HorizontalAlignment','center','VerticalAlignment','top', ...
        'FontSize',9,'Color',[0.2 0.2 0.2]);
end

xlabel(ax,'时间 (min)');
xlim(ax,[0 SIMULATION_END_TIME_S/60]);
xticks(ax,0:2:20);
grid(ax,'on');
box(ax,'on');
title(ax,'PEMFC航空飞行剖面工况');
legend(ax,[h_current h_anode h_cathode], ...
    {'电流密度','阳极入口压力','阴极入口压力'}, ...
    'Location','southwest');
set(ax,'FontName','Microsoft YaHei','FontSize',11,'LineWidth',1.0);

%% 保存图片
this_dir = fileparts(mfilename('fullpath'));
output_dir = fullfile(this_dir,'aviation_profile_results');
if ~exist(output_dir,'dir')
    mkdir(output_dir);
end

png_path = fullfile(output_dir,'aviation_operating_profile_v1.png');
fig_path = fullfile(output_dir,'aviation_operating_profile_v1.fig');
exportgraphics(fig,png_path,'Resolution',300);
savefig(fig,fig_path);

fprintf('航空工况图已保存：\n');
fprintf('  PNG: %s\n',png_path);
fprintf('  FIG: %s\n',fig_path);
