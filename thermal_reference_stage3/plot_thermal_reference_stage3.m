function figs = plot_thermal_reference_stage3(b)
%PLOT_THERMAL_REFERENCE_STAGE3 绘制已计算结果，不推进状态、不保存文件。
% 输入b为独立入口返回的bundle；输出figs为5x1 figure句柄。
% 图中温度用摄氏度显示，计算与保存数据仍为K；厚度轴仅含内部7层。
% 图窗不可见；调用方负责保存和关闭，避免关闭用户已有图窗。
figs = gobjects(5,1);
colors = [0.12 0.32 0.52;0.65 0.24 0.08;0.13 0.48 0.34;0.51 0.36 0.66];
figs(1) = make_figure('01_temperature_heat_coolant');
tiledlayout(figs(1),3,2,'TileSpacing','compact','Padding','compact');
for col = 1:2
    r = b.runs{col+1};
    ax = nexttile(col); hold(ax,'on');
    plot(ax,r.t_s,[r.T_internal_mean_K r.T_CCL_mean_K r.T_plate_K]-273.15,'LineWidth',1.6);
    colororder(ax,colors); ylabel(ax,'温度 / °C');
    if col==1, title(ax,'CCL 100 W 阶跃'); else, title(ax,'加热60 s后停止加热'); end
    legend(ax,{'内部热容平均','CCL平均','阳极侧板','阴极侧板'},'Location','southeast');
    style_axes(ax);
    ax = nexttile(2+col); hold(ax,'on');
    plot(ax,r.t_s,r.Q_to_plate_W,'LineWidth',1.6);
    plot(ax,r.t_s,r.Q_cool_W,'--','LineWidth',1.4);
    ylabel(ax,'热流 / W');
    legend(ax,{'内部→阳极板','内部→阴极板','阳极板→水','阴极板→水'},'Location','best');
    style_axes(ax);
    ax = nexttile(4+col); hold(ax,'on');
    plot(ax,r.t_s,r.T_cool_out_K-273.15,'LineWidth',1.6);
    plot(ax,r.t_s,r.T_cool_in_K(:,1)-273.15,':','Color',[.3 .3 .3],'LineWidth',1.2);
    xlabel(ax,'时间 / s'); ylabel(ax,'冷却水温 / °C');
    legend(ax,{'阳极侧出口','阴极侧出口','入口'},'Location','best');
    style_axes(ax);
end
sgtitle('分层热瞬态参考模型：温度、两侧热流与冷却温升','FontWeight','bold');

figs(2) = make_figure('02_through_plane_profiles');
tiledlayout(figs(2),2,2,'TileSpacing','compact','Padding','compact');
queries = {[0 .001 .01 .1],[.1 1 10 60],[60 60.001 60.01 60.1],[60.1 61 70 120]};
titles = {'开热后的早期分布','持续加热的分布','停热后的早期分布','随后冷却的分布'};
for k = 1:4
    ax = nexttile(k);
    if k<=2, r = b.runs{2}; else, r = b.runs{3}; end
    draw_profiles(ax,b.model,r,queries{k}); title(ax,titles{k});
end
sgtitle({'内部7层厚度方向温度分布', ...
    '两端圆点表示集总板温；同一x位置的竖向温差表示接触热阻，横轴不含板厚'},'FontWeight','bold');

figs(3) = make_figure('03_energy_accounting');
tiledlayout(figs(3),3,2,'TileSpacing','compact','Padding','compact');
for col = 1:2
    r = b.runs{col+1};
    ax = nexttile(col); hold(ax,'on');
    plot(ax,r.t_s,[r.E_input_J r.E_cool_J r.delta_E_solid_J]/1000,'LineWidth',1.6);
    ylabel(ax,'能量 / kJ');
    legend(ax,{'累计输入','累计冷却带走','固体储能变化'},'Location','northwest');
    if col==1, title(ax,'持续加热'); else, title(ax,'加热—冷却'); end
    style_axes(ax);
    ax = nexttile(2+col); hold(ax,'on');
    plot(ax,r.t_s,[r.delta_E_internal_J r.delta_E_plate_J],'LineWidth',1.6);
    ylabel(ax,'分部储能变化 / J');
    legend(ax,{'内部7层','阳极侧板','阴极侧板'},'Location','best'); style_axes(ax);
    ax = nexttile(4+col);
    plot(ax,r.t_s,r.energy_residual_J,'Color',colors(1,:),'LineWidth',1.3);
    xlabel(ax,'时间 / s'); ylabel(ax,'输入－冷却－储能 / J'); style_axes(ax);
end
sgtitle('能量账本：界面热流在固体总账中抵消','FontWeight','bold');

figs(4) = make_figure('04_numerical_refinement');
tiledlayout(figs(4),2,2,'TileSpacing','compact','Padding','compact');
s = b.verification.spatial;
ax = nexttile(1);
loglog(ax,s.n_internal(1:end-1),[s.CCL_diff_finest_K(1:end-1) ...
    s.mean_diff_finest_K(1:end-1) s.plate_diff_finest_K(1:end-1)],'-o','LineWidth',1.4);
xlabel(ax,'内部控制体数'); ylabel(ax,'温度最大差 / K');
legend(ax,{'CCL平均','内部热容平均','板温'},'Location','best');
title(ax,'空间加密：同一指数时间解，与最细网格比较'); style_axes(ax);
xticks(ax,s.n_internal(1:end-1)); xticklabels(ax,string(s.n_internal(1:end-1)));
ax = nexttile(2);
loglog(ax,s.n_internal,s.steady_CCL_error_K,'-o','LineWidth',1.4);
xlabel(ax,'内部控制体数'); ylabel(ax,'CCL平均温度误差 / K');
title(ax,'独立检查：与连续稳态解析平均值比较'); style_axes(ax);
xticks(ax,s.n_internal); xticklabels(ax,string(s.n_internal));
t = b.verification.temporal;
ax = nexttile(3);
loglog(ax,t.RelTol,[t.max_state_error_K t.CCL_error_K t.mean_error_K],'-o','LineWidth',1.4);
xlabel(ax,'相对容差（向左更严格）'); ylabel(ax,'温度最大误差 / K');
legend(ax,{'所有状态','CCL平均','内部热容平均'},'Location','best');
title(ax,'时间精度：固定最细网格，与指数解比较'); style_axes(ax);
t = b.verification.maxstep;
ax = nexttile(4);
loglog(ax,t.MaxStep_s,[t.max_state_error_K t.CCL_error_K t.mean_error_K],'-o','LineWidth',1.4);
xlabel(ax,'最大时间步 / s'); ylabel(ax,'温度最大误差 / K');
legend(ax,{'所有状态','CCL平均','内部热容平均'},'Location','best');
title(ax,'时间步上限对照：固定严格容差'); style_axes(ax);
sgtitle('数值精度对照：报告误差变化，不预设物理验收阈值','FontWeight','bold');

figs(5) = make_figure('05_early_storage_and_flux');
tiledlayout(figs(5),2,2,'TileSpacing','compact','Padding','compact');
for col = 1:2
    if col==1, r = b.runs{2}; t0 = 0; else, r = b.runs{3}; t0 = 60; end
    mask = r.t_s>=t0 & r.t_s<=t0+.2;
    ax = nexttile(col);
    plot(ax,r.t_s(mask)-t0,r.T_CCL_mean_K(mask)-r.T_internal_mean_K(mask),'LineWidth',1.6);
    ylabel(ax,'CCL平均－内部热容平均 / K');
    if col==1, title(ax,'开热后的0.2 s'); else, title(ax,'停热后的0.2 s'); end
    style_axes(ax);
    ax = nexttile(2+col); hold(ax,'on');
    qi = r.Q_input_W(mask); qp = r.Q_to_plate_W(mask,:);
    plot(ax,r.t_s(mask)-t0,[qi qp qi-sum(qp,2)],'LineWidth',1.5);
    xlabel(ax,'距切换时刻 / s'); ylabel(ax,'热率 / W');
    legend(ax,{'输入','内部→阳极板','内部→阴极板','内部储热率'},'Location','best');
    style_axes(ax);
end
sgtitle('快速内部响应：给定热源先储热，再由导热形成两侧热流','FontWeight','bold');
end

function f = make_figure(name)
f = figure('Name',name,'Visible','off','Color','w','Position',[100 100 1500 1000]);
set(f,'DefaultAxesFontName','Microsoft YaHei','DefaultAxesFontSize',12, ...
    'DefaultTextFontName','Microsoft YaHei','DefaultTextInterpreter','none', ...
    'DefaultLegendInterpreter','none');
end

function style_axes(ax)
grid(ax,'on'); box(ax,'on'); ax.GridAlpha = .12; ax.LineWidth = .8;
end

function draw_profiles(ax,m,r,query)
hold(ax,'on'); labels = cell(size(query));
for j = 1:numel(query)
    [~,it] = min(abs(r.t_s-query(j)));
    x = [0;0;m.x_centers_m;m.layer_edges_m(end);m.layer_edges_m(end)]*1e6;
    y = [r.T_plate_K(it,1);r.T_surface_K(it,1);r.T_K(it,m.internal).'; ...
        r.T_surface_K(it,2);r.T_plate_K(it,2)]-273.15;
    line = plot(ax,x,y,'LineWidth',1.4);
    plot(ax,x([1 end]),y([1 end]),'o','Color',line.Color,'MarkerSize',4,'HandleVisibility','off');
    labels{j} = sprintf('t = %.5g s',r.t_s(it));
end
yl = ylim(ax); span = max(diff(yl),1e-4); ylim(ax,[yl(1) yl(2)+.2*span]);
for j = 1:7
    if j>1, xline(ax,m.layer_edges_m(j)*1e6,':','Color',[.65 .65 .65],'HandleVisibility','off'); end
    xc = mean(m.layer_edges_m(j:j+1))*1e6;
    text(ax,xc,yl(2)+.09*span,m.params.layer.names{j},'HorizontalAlignment','center', ...
        'FontSize',9,'Rotation',90,'HandleVisibility','off');
end
xlabel(ax,'内部厚度位置：阳极 → 阴极 / μm'); ylabel(ax,'温度 / °C');
legend(ax,labels,'Location','southoutside','NumColumns',2);
xlim(ax,[-8 m.layer_edges_m(end)*1e6+8]);
style_axes(ax);
end
