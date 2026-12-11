function figs = plot_thermal_reduction_stage4(b)
%PLOT_THERMAL_REDUCTION_STAGE4 仅绘制已计算的模型对照与误差，不保存。
% 输入b为入口返回bundle；输出7个不可见figure句柄，由save函数保存。
% 温度图为摄氏度或温差K；时间秒/毫秒；负热流保留。不修改计算数据。
colors=[0.12 0.28 0.48;0.83 0.36 0.12;0.12 0.52 0.39];
styles={'-','--',':'}; labels={'分层瞬态参考','三状态：内部平均','四状态候选：CCL独立'};
figs=gobjects(1,7);
figs(1)=newfig('01_heating_cooling','加热60 s后停热：温度与界面热流',1250,1000);
fields={'T_internal_mean_K','T_CCL_mean_K','T_plate_K','T_plate_K','Q_to_plate_W','Q_to_plate_W'};
cols=[1 1 1 2 1 2]; titles={'内部热容加权平均','CCL平均','阳极侧板','阴极侧板','内部 → 阳极板','内部 → 阴极板'};
tl=tiledlayout(3,2,'TileSpacing','compact','Padding','compact');
for j=1:6
    nexttile; hold on
    for k=1:3
        r=b.pairs{3,k}; y=r.(fields{j})(:,cols(j));
        if j<=4, y=y-273.15; end
        plot(r.t_s,y,styles{k},'Color',colors(k,:),'LineWidth',1.6);
    end
    xline(60,':','停热','HandleVisibility','off'); title(titles{j});
    xlabel('时间 / s'); if j<=4, ylabel('温度 / °C'); else, ylabel('热流 / W'); end
    grid on; xlim([0 120]);
end
legend_top(tl,labels);

figs(2)=newfig('02_early_response','热源阶跃与停热早期：局部响应不能由总能量守恒代替',1300,1100);
tl=tiledlayout(4,2,'TileSpacing','compact','Padding','compact');
ff={'T_CCL_mean_K','T_internal_mean_K','Q_to_plate_W','Q_to_plate_W'}; cc=[1 1 1 2];
for row=1:4
    for side=1:2
        nexttile; hold on
        for k=1:3
            r=b.pairs{3,k}; event=60*(side-1); t=r.t_s-event;
            mask=t>=-0.005 & t<=0.3; y=r.(ff{row})(:,cc(row));
            if row<=2, y=y-273.15; end
            tt=t(mask); yy=y(mask);
            if side==1
                if row<=2, initial=75; else, initial=0; end
                tt=[-0.002;tt]; yy=[initial;yy]; %#ok<AGROW> 单次添加事件前显示点。
            end
            plot(1000*tt,yy,styles{k},'Color',colors(k,:),'LineWidth',1.6);
        end
        title(sprintf('%s · %s',choose(side==1,'开热','停热'),choose_field(row)));
        xlabel('距事件时间 / ms'); ylabel(choose(row<=2,'温度 / °C','热流 / W'));
        grid on; xlim([-2 300]); xline(0,':','HandleVisibility','off');
    end
end
legend_top(tl,labels);

figs(3)=newfig('03_new_inputs','新增工况：平滑热源与单侧冷却入口阶跃',1300,1100);
tl=tiledlayout(4,2,'TileSpacing','compact','Padding','compact');
for row=1:4
    for side=1:2
        nexttile; hold on; r0=b.pairs{side+3,1};
        if row==1
            if side==1
                plot(r0.t_s,r0.Q_input_W,'Color',colors(1,:),'LineWidth',1.6); ylabel('CCL热源 / W');
                title('100 W半余弦升降，过渡1 s');
            else
                plot(r0.t_s,r0.T_cool_in_K(:,1)-273.15,'Color',colors(1,:),'LineWidth',1.6); ylabel('左入口 / °C');
                title('100 W稳态初始，30 s左入口+5 K');
            end
        else
            for k=2:3
                r=b.pairs{side+3,k};
                if row==2, y=r.T_CCL_mean_K-r0.T_CCL_mean_K;
                else, y=r.Q_to_plate_W(:,row-2)-r0.Q_to_plate_W(:,row-2); end
                plot(r.t_s,y,styles{k},'Color',colors(k,:),'LineWidth',1.5);
            end
            yline(0,':','HandleVisibility','off');
            if row==2, title('CCL温度误差'); ylabel('降阶 − 参考 / K');
            else, title(choose(row==3,'阳极侧界面热流误差','阴极侧界面热流误差')); ylabel('降阶 − 参考 / W'); end
        end
        xlabel('时间 / s'); grid on; xlim([0 120]);
    end
end
legend_top(tl,labels(2:3));

figs(4)=newfig('04_energy_and_coolant','能量收支与冷却出口：守恒与响应精度分别检查',1300,1100);
tl=tiledlayout(4,2,'TileSpacing','compact','Padding','compact');
for row=1:4
    for side=1:2
        nexttile; hold on; caseidx=choose(side==1,3,5);
        if row==1
            r=b.pairs{caseidx,1};
            plot(r.t_s,[r.E_input_J r.E_cool_J r.delta_E_solid_J],'LineWidth',1.5);
            title(choose(side==1,'停热冷却：参考能量收支','单侧入口阶跃：参考能量收支'));
            ylabel('能量 / J'); legend({'累计输入','累计冷却带走','固体储能变化'},'Location','best','FontSize',9);
        else
            for k=1:3
                r=b.pairs{caseidx,k};
                if row==2, y=r.energy_residual_J;
                else, y=r.T_cool_out_K(:,row-2)-273.15; end
                plot(r.t_s,y,styles{k},'Color',colors(k,:),'LineWidth',1.5);
            end
            if row==2, title('累计能量残差（有符号实际值）'); ylabel('残差 / J');
            else, title(choose(row==3,'阳极侧冷却出口','阴极侧冷却出口')); ylabel('温度 / °C'); end
        end
        xlabel('时间 / s'); grid on; xlim([0 120]);
    end
end
legend_top(tl,labels);

figs(5)=newfig('05_transition_speed','变化速度扫描：不预设合格阈值，直接报告误差',1300,850);
tl=tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
tables={b.verification.ramp_scan,b.verification.candidate_ramp_scan};
for row=1:2
    for side=1:2
        nexttile; hold on
        for k=1:2
            tab=tables{k}; mask=tab.Case==choose(side==1,'source_ramp','coolant_ramp');
            if row==1, y=tab.CCL_max_K(mask); else, y=max(tab.QL_max_W(mask),tab.QR_max_W(mask)); end
            plot(tab.Transition_s(mask),y,['o' styles{k+1}],'Color',colors(k+1,:),'LineWidth',1.7);
        end
        set(gca,'XScale','log','YScale','log'); grid on
        xlabel('半余弦过渡时间 / s');
        if row==1, ylabel('CCL最大绝对温差 / K'); else, ylabel('两侧热流最大绝对差 / W'); end
        title(choose(side==1,'CCL热源：0 → 100 W','左冷却入口：+5 K，CCL保持100 W'));
    end
end
legend_top(tl,labels(2:3));

figs(6)=newfig('06_thickness_reconstruction','开热初期的厚度温度场：代数跳变与保留CCL储热的差异',1300,850);
tl=tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
query=[0 0.001 0.01 0.1]; x=b.models{1}.full.x_centers_m*1e6;
for j=1:4
    nexttile; hold on
    for k=1:3
        r=b.pairs{2,k}; [~,i]=min(abs(r.t_s-query(j)));
        plot(x,r.T_K(i,2:end-1)-348.15,styles{k},'Color',colors(k,:),'LineWidth',1.6);
    end
    edges=b.models{1}.full.layer_edges_m*1e6;
    for xe=edges(2:end-1), xline(xe,':','HandleVisibility','off','Color',[0.7 0.7 0.7]); end
    title(sprintf('t = %.3g s',query(j))); xlabel('内部厚度坐标 / μm'); ylabel('相对初温的温升 / K'); grid on; xlim([0 edges(end)]);
end
legend_top(tl,labels);

figs(7)=newfig('07_numerical_checks','对照结果中的数值误差量级与运行成本',1300,850);
tl=tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
nexttile
q=b.verification.spatial;
bar(1:3,reshape(q.CCL_max_K,3,3));
xticks(1:3); xticklabels({'1 ms热源过渡','1 s热源升降','冷却入口阶跃'});
ylabel('256与512网格CCL最大差 / K'); title('空间精度复核'); grid on
ylim([0 1.8e-4]); legend(labels,'Location','south','FontSize',9);
nexttile
q=b.verification.tight_time; mask=q.Model=="reference";
values=reshape(q.CCL_max_K(mask),2,3)';
semilogy(1:3,values,'o-','LineWidth',1.5); xticks(1:3);
xticklabels({'1 ms热源过渡','1 s热源升降','冷却入口阶跃'});
ylabel('相对同网格指数解的CCL差 / K'); title('参考模型时间精度'); grid on
legend({'RelTol = 1e-8','RelTol = 1e-10'},'Location','best');
nexttile
cost=b.verification.benchmark;
categories={'分层参考','三状态','四状态'};
bar(categorical(categories,categories),[median(cost.Reference_s) median(cost.Reduced_s) median(cost.Candidate_s)]);
ylabel('秒 / 次'); title('预热后5次中位数：推进＋相同公共输出'); grid on
nexttile
bar(categorical(categories,categories),cellfun(@(x) x.n_state,b.models)); set(gca,'YScale','log');
ylabel('温度动态状态数'); title('另各有3个能量积分状态，未计入此图'); grid on
tl.OuterPosition=[0 0 1 0.94];
end

function f=newfig(tag,heading,w,h)
f=figure('Visible','off','Color','w','Position',[50 50 w h],'Tag',tag,'Name',heading, ...
    'DefaultAxesFontName','Microsoft YaHei','DefaultTextFontName','Microsoft YaHei', ...
    'DefaultAxesFontSize',11,'DefaultTextInterpreter','none','DefaultLegendInterpreter','none');
annotation(f,'textbox',[0.04 0.963 0.92 0.035],'String',heading,'EdgeColor','none', ...
    'HorizontalAlignment','center','FontSize',16,'FontWeight','bold','FontName','Microsoft YaHei');
end
function legend_top(tl,labels)
lg=legend(labels,'Orientation','horizontal'); lg.Layout.Tile='south';
tl.OuterPosition=[0 0 1 0.96];
end
function out=choose(test,a,b)
if test, out=a; else, out=b; end
end
function s=choose_field(k)
a={'CCL温度','内部平均温度','阳极侧界面热流','阴极侧界面热流'}; s=a{k};
end
