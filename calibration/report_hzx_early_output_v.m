function summary=report_hzx_early_output_v(outdir)
%REPORT_HZX_EARLY_OUTPUT_V Plot saved legacy returns with failed stops marked.
% outdir: path containing comparison.mat from compare_hzx_early_output_v.
% No model solves or source changes. Writes annotated PNG, audit CSV and JSON.
% Audit separates legacy stop tests, physical balances and initial dependence.
d=load(fullfile(outdir,'comparison.mat'),'r'); r=d.r;
t=sortrows(r.rows(r.rows.mode==r.modes(1),:),'j_A_cm2');
f=sortrows(r.rows(r.rows.mode==r.modes(2),:),'j_A_cm2');
fig=figure('Visible','off','Color','w','Position',[100 100 1450 1050]);
tl=tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');
nexttile;
plot(t.j_A_cm2,t.legacy_V,'--o','LineWidth',1.4,'DisplayName','Early HZX returned values'); hold on;
plot(t.j_A_cm2,t.current_calibrated_V,'-o','LineWidth',1.4,'DisplayName','Current calibrated');
plot(t.j_A_cm2,t.Ansys_V,'-s','LineWidth',1.4,'DisplayName','Ansys');
mark_failed(t.j_A_cm2,t.legacy_V,t.forced_stop);
xlabel('Current density (A/cm^2)'); ylabel('Cell voltage (V)'); grid on; legend('Location','best'); title('Polarization: original stopping rules');
nexttile;
plot(t.j_A_cm2,t.legacy_lambda_m,'--o','LineWidth',1.4,'DisplayName','Early HZX returned values'); hold on;
plot(t.j_A_cm2,t.current_lambda_m,'-o','LineWidth',1.4,'DisplayName','Current repaired');
plot(t.j_A_cm2,t.Ansys_lambda_m,'-s','LineWidth',1.4,'DisplayName','Ansys');
mark_failed(t.j_A_cm2,t.legacy_lambda_m,t.forced_stop);
xlabel('Current density (A/cm^2)'); ylabel('Mean membrane water content'); grid on; legend('Location','best'); title('Same v018 water boundary at each point');
nexttile;
plot(t.j_A_cm2,[t.legacy_lambda_a t.legacy_lambda_m t.legacy_lambda_c],'--o','LineWidth',1.4); hold on;
mark_failed(t.j_A_cm2,t.legacy_lambda_m,t.forced_stop);
xlabel('Current density (A/cm^2)'); ylabel('Water content'); grid on;
legend('Anode CL','Membrane','Cathode CL','Forced stop: NOT converged','Location','best'); title('Early HZX layer hydration (returned values)');
nexttile;
plot(f.j_A_cm2,f.legacy_lambda_m,'--o','LineWidth',1.4,'DisplayName','Early HZX returned values'); hold on;
plot(f.j_A_cm2,f.current_lambda_m,'-o','LineWidth',1.4,'DisplayName','Current repaired');
mark_failed(f.j_A_cm2,f.legacy_lambda_m,f.forced_stop);
xlabel('Current density (A/cm^2)'); ylabel('Mean membrane water content'); grid on; legend('Location','best'); title('Fixed G-point temperature, pressure and vapor');
title(tl,'Early HZX comparison | red crosses = iteration-limit returns | legacy stop pass does not prove conservation');
exportgraphics(fig,fullfile(outdir,'comparison.png'),'Resolution',160); close(fig);
fig=figure('Visible','off','Color','w','Position',[100 100 1450 620]); tl=tiledlayout(fig,1,2,'TileSpacing','compact');
for i=[1 5]
    nexttile; hold on;
    p=r.points{1,i}; a=p.diagnostics.trace;
    plot(a(:,1),a(:,3),'LineWidth',1.4,'DisplayName','Original initialization');
    for k=1:numel(r.restart_points)
        q=r.restart_points{k};
        if q.point_index~=i, continue; end
        a=q.diagnostics.trace; plot(a(:,1),a(:,3),'LineWidth',1.4,'DisplayName',sprintf('Initial lambda = %g',q.lambda_seed));
    end
    yline(p.current_state.lamda(2),'k--','DisplayName','Current repaired steady value');
    xlabel('Legacy iteration'); ylabel('Mean membrane water content'); grid on; legend('Location','best');
    title(sprintf('j=%.4f A/cm^2',p.setup.j_A_m2/1e4));
end
title(tl,'Same boundaries, changed initial water only | endpoints are original legacy returns');
exportgraphics(fig,fullfile(outdir,'initialization_traces.png'),'Resolution',160); close(fig);
audit=table(); checkpoints=table();
for i=1:5
    p=r.points{1,i}; s=p.diagnostics.state; a=p.diagnostics.audit; T=p.setup.T_K;
    v=s.lamda; k=1e-10*exp(2416*(1/303.15-1/T));
    D=k*(2.563-.33*v+.0264*v.^2-.000671*v.^3);
    % Only evaluate denominator-defect algebra where the polynomial applies.
    defect=NaN;
    if all(v>=4 & v<=25), defect=1800*(D(2)-D(1))/1e-5*s.lamda_all(2); end
    audit=[audit;table(string(r.rows.column(i)),a.generation,min(s.C_vap), ...
        a.dissolved_balance,defect,a.dissolved_interface_residual(2),a.total_balance, ...
        'VariableNames',{'column','generation','min_vapor_mol_m3','dissolved_balance', ...
        'denominator_defect','cathode_interface_residual','total_balance'})]; %#ok<AGROW>
    tr=p.diagnostics.trace; ids=[499 500 501 999 1000 2999 3000 3999 4000 9998 9999 10000 10001];
    ids=unique([ids(ids<=size(tr,1)),size(tr,1)]);
    checkpoints=[checkpoints;table(repmat(string(r.rows.column(i)),numel(ids),1), ...
        tr(ids,1),tr(ids,3),tr(ids,5),tr(ids,6),tr(ids,7), ...
        'VariableNames',{'column','iteration','lambda_m','lambda_update_rel','vapor_update_rel','min_vapor_mol_m3'})]; %#ok<AGROW>
end
writetable(audit,fullfile(outdir,'physical_audit.csv'));
writetable(checkpoints,fullfile(outdir,'iteration_checkpoints.csv'));
summary=struct('primary_points',height(t),'legacy_stop_passed',sum(t.legacy_checks_passed), ...
    'forced_stop',sum(t.forced_stop),'max_original_voltage_difference',max(abs(t.original_voltage_difference)), ...
    'max_original_lambda_difference',max(abs(t.original_lambda_difference)), ...
    'source_unchanged',r.original_source_unchanged,'restart_count',height(r.restart_rows));
fid=fopen(fullfile(outdir,'checks_summary.json'),'w'); fprintf(fid,'%s',jsonencode(summary,PrettyPrint=true)); fclose(fid);
fd=fullfile(outdir,'final_scripts'); if ~isfolder(fd), mkdir(fd); end
copyfile([mfilename('fullpath') '.m'],fd);
copyfile(fullfile(fileparts(mfilename('fullpath')),'compare_hzx_early_output_v.m'),fd);
disp(audit); disp(summary);
end

function mark_failed(x,y,failed)
scatter(x(logical(failed)),y(logical(failed)),100,[.75 .05 .05],'x','LineWidth',2, ...
    'DisplayName','Forced stop: NOT converged');
end
