function report_hzx_water(out)
%REPORT_HZX_WATER Plot and summarize actually computed HZX steady roots.
% out: absolute experiment directory. Writes scientific PNG and CSV/JSON.
% Never joins unrelated roots into a purported polarization or water curve.
dr=load(fullfile(out,'validated.mat'),'r'); r=dr.r;
dc=load(fullfile(out,'continuation.mat'),'c'); c=dc.c;
root=fileparts(fileparts(mfilename('fullpath')));
old=load(fullfile(root,'calibration_results','hzx_early_compare_20261210_144538_226','comparison.mat'),'r'); old=old.r;
set(groot,'defaultAxesFontName','Microsoft YaHei','defaultTextFontName','Microsoft YaHei');
colors=[.50 .22 .65;.35 .52 .61;.05 .33 .73;.87 .27 .13];
summary=table();
for bound=1:2
    for i=5:-1:1
        selected=r.rows(r.rows.boundary_mode==bound & r.rows.column==string(r.targets.source_column(i)),:);
        a=selected(selected.variant=="legacy" & selected.valid,:);
        v=selected(selected.variant=="interface_fixed" & selected.seed=="default",:);
        f=selected(selected.variant=="conservative" & selected.seed=="default",:);
        paths=c.rows(c.rows.boundary_mode==bound & c.rows.direction==1 & abs(c.rows.j_A_cm2-f.j_A_cm2)<1e-10,:);
        lo=paths.lambda_m(paths.branch==1); hi=paths.lambda_m(paths.branch==2);
        [~,iwet]=min(abs(a.lambda_m-hi(1))); w=a(iwet,:);
        wetV=NaN; wetbalance=NaN; wetc=NaN; weta=NaN;
        if abs(w.lambda_m-hi(1))<1e-6
            wetV=w.old_electrical_V; wetbalance=w.dissolved_balance_over_generation; wetc=w.lambda_c; weta=w.lambda_a;
        end
        if isfield(r,'path_evaluations') && ~isempty(r.path_evaluations)
            w=r.path_evaluations(r.path_evaluations.boundary_mode==bound & r.path_evaluations.column==f.column,:);
            wetV=w.V; wetbalance=w.dissolved_balance_over_generation; wetc=w.lambda_c; weta=w.lambda_a;
        end
        p=old.points{bound,i};
        target=NaN; if bound==1, target=r.targets.lambda_mem_mean(i); end
        summary=[summary;table(bound,string(r.targets.source_column(i)),f.j_A_cm2,p.diagnostics.state.lamda(2), ...
            hi(1),lo(1),v.lambda_m,f.lambda_m,target,weta,wetc,f.lambda_a,f.lambda_c, ...
            wetV,f.old_electrical_V,wetbalance, ...
            'VariableNames',{'boundary_mode','column','j_A_cm2','original_return_lambda_m','legacy_wet_lambda_m', ...
            'legacy_middle_lambda_m','interface_fixed_lambda_m','conservative_lambda_m','Ansys_lambda_m', ...
            'legacy_wet_lambda_a','legacy_wet_lambda_c','conservative_lambda_a','conservative_lambda_c', ...
            'legacy_wet_voltage_V','conservative_old_electrical_voltage_V','legacy_wet_dissolved_balance_over_generation'})];
    end
end
writetable(summary,fullfile(out,'curve_summary.csv'));
f=figure('Visible','off','Color','w','Position',[40 40 1420 690]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
for bound=1:2
    nexttile; hold on;
    a=r.rows(r.rows.variant=="legacy" & r.rows.boundary_mode==bound & r.rows.valid,:);
    h0=scatter(a.j_A_cm2,a.lambda_m,20,[.6 .6 .6],'filled','DisplayName','旧方程：已求得的数学根');
    for branch=2:-1:1
        z=c.rows(c.rows.boundary_mode==bound & c.rows.branch==branch & c.rows.direction==1 & c.rows.valid,:);
        if branch==2
            h1=plot(z.j_A_cm2,z.lambda_m,'-','Color',colors(1,:),'LineWidth',2,'DisplayName','旧方程：偏湿连续分支');
        else
            h2=plot(z.j_A_cm2,z.lambda_m,'--','Color',colors(2,:),'LineWidth',2,'DisplayName','旧方程：中间连续分支');
        end
    end
    z=summary(summary.boundary_mode==bound,:);
    h3=plot(z.j_A_cm2,z.conservative_lambda_m,'o-','Color',colors(3,:),'LineWidth',2,'MarkerFaceColor','w','DisplayName','界面与液水守恒修复');
    h4=plot(z.j_A_cm2,z.original_return_lambda_m,'x','Color',colors(4,:),'MarkerSize',9,'LineWidth',1.7,'DisplayName','旧迭代返回值（含未收敛点）');
    hs=[h1 h2 h3 h4 h0];
    if bound==1
        h5=plot(z.j_A_cm2,z.Ansys_lambda_m,'kd-','LineWidth',1.6,'MarkerFaceColor','k','DisplayName','Ansys'); hs=[h5 hs];
        title('v018 各点边界：稳态分支与原返回值');
    else, title('固定 G 点水边界：同样存在多根'); end
    xlabel('电流密度 / A·cm^{-2}'); ylabel('膜平均含水量 \lambda_m'); grid on; ylim([0 17]); xlim([0 1.5]);
    legend(hs,'Location','southoutside','NumColumns',2,'FontSize',9);
end
exportgraphics(f,fullfile(out,'membrane_water_branches.png'),'Resolution',170); close(f);
f=figure('Visible','off','Color','w','Position',[40 40 1330 540]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact'); z=summary(summary.boundary_mode==1,:);
nexttile; hold on;
plot(z.j_A_cm2,z.legacy_wet_lambda_c,'^-','Color',colors(4,:),'LineWidth',1.8,'DisplayName','旧式偏湿分支：阴极 CL');
plot(z.j_A_cm2,z.legacy_wet_lambda_m,'o-','Color',colors(1,:),'LineWidth',1.8,'DisplayName','旧式偏湿分支：膜');
plot(z.j_A_cm2,z.legacy_wet_lambda_a,'v-','Color',colors(2,:),'LineWidth',1.8,'DisplayName','旧式偏湿分支：阳极 CL');
plot(z.j_A_cm2,z.conservative_lambda_c,'^--','Color',colors(4,:),'LineWidth',1.5,'DisplayName','守恒修复：阴极 CL');
plot(z.j_A_cm2,z.conservative_lambda_m,'o--','Color',colors(1,:),'LineWidth',1.5,'DisplayName','守恒修复：膜');
plot(z.j_A_cm2,z.conservative_lambda_a,'v--','Color',colors(2,:),'LineWidth',1.5,'DisplayName','守恒修复：阳极 CL');
xlabel('电流密度 / A·cm^{-2}'); ylabel('层平均含水量 \lambda'); title('阴极增湿不等于膜平均增湿'); grid on; legend('Location','southwest','FontSize',9);
nexttile; hold on;
plot(z.j_A_cm2,z.legacy_wet_voltage_V,'o-','Color',colors(1,:),'LineWidth',1.8,'DisplayName','旧电压模型 + 旧式偏湿水分支');
plot(z.j_A_cm2,z.conservative_old_electrical_voltage_V,'s-','Color',colors(3,:),'LineWidth',1.8,'DisplayName','旧电压模型 + 守恒修复水状态');
plot(z.j_A_cm2,flipud(r.targets.voltage_V),'kd-','LineWidth',1.5,'DisplayName','Ansys');
current=readtable(fullfile(root,'calibration_results','repaired_polarization_20261210_112303_558','calibrated_profile.csv'));
plot(z.j_A_cm2,flipud(current.calibrated_V),'--','Color',[.2 .6 .3],'LineWidth',1.5,'DisplayName','当前已标定电势模型（参考）');
xlabel('电流密度 / A·cm^{-2}'); ylabel('单片电压 / V'); title('旧电压关系未重新标定'); grid on; legend('Location','southwest','FontSize',9);
exportgraphics(f,fullfile(out,'layers_and_polarization.png'),'Resolution',170); close(f);
checks=struct('multistart_runs',height(r.rows),'valid_runs',sum(r.rows.valid), ...
    'legacy_valid',sum(r.rows.valid & r.rows.variant=="legacy"),'legacy_total',sum(r.rows.variant=="legacy"), ...
    'corrected_valid',sum(r.rows.valid & r.rows.variant~="legacy"),'corrected_total',sum(r.rows.variant~="legacy"), ...
    'continuation_runs',height(c.rows),'continuation_valid',sum(c.rows.valid), ...
    'source_unchanged',r.source_unchanged,'source_max_pressure_abs_Pa',max(r.source_checks.pressure_abs_Pa), ...
    'source_max_vapor_abs_mol_m3',max(r.source_checks.vapor_abs_mol_m3), ...
    'source_max_interface_lambda_abs',max(r.source_checks.interface_lambda_abs));
checks.max_conservative_total_balance_over_generation=max(abs(r.rows.total_balance_over_generation(r.rows.variant=="conservative")));
checks.max_interface_fixed_total_balance_over_generation=max(abs(r.rows.total_balance_over_generation(r.rows.variant=="interface_fixed")));
checks.max_corrected_lambda_spread=0;
for variant=["interface_fixed","conservative"]
    for bound=1:2
        for i=1:5
            v=r.rows.lambda_m(r.rows.variant==variant & r.rows.boundary_mode==bound & r.rows.column==string(r.targets.source_column(i)));
            checks.max_corrected_lambda_spread=max(checks.max_corrected_lambda_spread,max(v)-min(v));
        end
    end
end
checks.max_continuation_return_difference=0;
for bound=1:2
    for branch=1:2
        a=c.rows(c.rows.boundary_mode==bound & c.rows.branch==branch & c.rows.direction==1,:);
        b=c.rows(c.rows.boundary_mode==bound & c.rows.branch==branch & c.rows.direction==2,:);
        checks.max_continuation_return_difference=max(checks.max_continuation_return_difference,max(abs(a.lambda_m-flipud(b.lambda_m))));
    end
end
fid=fopen(fullfile(out,'checks_summary.json'),'w','n','UTF-8'); fprintf(fid,'%s',jsonencode(checks,PrettyPrint=true)); fclose(fid);
copyfile([mfilename('fullpath') '.m'],fullfile(out,'source_used'));
disp(summary); disp(checks);
end
