function summary=report_water_repair(multistart_mat,joint_mat)
%REPORT_WATER_REPAIR Summarize numerical consistency separately from balance.
% Inputs: completed multistart.mat, optional completed joint_solve.mat.
% Outputs: table summary and CSV/JSON/PNG alongside the multistart result.
% Failed endpoints are not plotted as steady curves. No model calls/fitting.
d=load(multistart_mat,'r'); r=d.r; assert(isfield(r,'spread') && r.source_unchanged);
summary=table(); failures=table();
for i=1:height(r.targets)
    z=r.rows(r.rows.source_column==r.targets.source_column(i),:); ok=z(z.settled,:);
    vals=NaN(1,8);
    if ~isempty(ok)
        vals=[min(ok.V_V),max(ok.V_V),mean(ok.lambda_m),max(ok.lambda_m)-min(ok.lambda_m), ...
            max(abs(ok.dissolved_relative_to_generation)),max(abs(ok.vapor_relative_to_generation)), ...
            min(ok.total_relative_to_generation),max(ok.total_relative_to_generation)];
    end
    row=table(r.targets.source_column(i),r.targets.voltage_V(i),r.targets.j_saved_A_m2(i)/1e4, ...
        sum(z.settled),height(z),'VariableNames',{'source_column','CFD_V','j_A_cm2','settled','initializations'});
    names={'V_min','V_max','lambda_mem_mean','lambda_mem_spread','max_abs_dissolved_relative', ...
        'max_abs_vapor_relative','total_relative_min','total_relative_max'};
    for k=1:numel(names), row.(names{k})=vals(k); end
    row.voltage_spread_mV=1e3*(row.V_max-row.V_min);
    if height(ok)<2, row.voltage_spread_mV=NaN; row.lambda_mem_spread=NaN; end
    summary=[summary;row]; %#ok<AGROW>
    for k=1:numel(r.labels)
        p=r.points{i,k}; if p.valid, continue; end
        t=p.trace(max(1,height(p.trace)-9):end,:);
        failures=[failures;table(r.targets.source_column(i),string(r.labels{k}), ...
            height(p.trace),max(t.V_V)-min(t.V_V),max(t.lambda_m)-min(t.lambda_m), ...
            p.audit.vapor_update_rel,p.audit.lambda_update_rel, ...
            'VariableNames',{'source_column','initialization','calls','last10_voltage_span_V', ...
            'last10_lambda_span','final_vapor_update_rel','final_lambda_update_rel'})]; %#ok<AGROW>
    end
end
writetable(summary,fullfile(r.output_dir,'case_summary.csv'));
writetable(failures,fullfile(r.output_dir,'failed_state_checks.csv'));
checks=struct('scope','Numerical consistency and three-phase balance, not physical validation', ...
    'settled',sum(r.rows.settled),'total',height(r.rows), ...
    'max_voltage_spread_mV',max(summary.voltage_spread_mV,[],'omitnan'), ...
    'max_membrane_lambda_spread',max(summary.lambda_mem_spread,[],'omitnan'), ...
    'max_balance_identity_error_mol_m2_s',max(abs(r.rows.balance_identity_error)), ...
    'source_unchanged_during_run',r.source_unchanged,'cases',table2struct(summary));
if nargin>=2 && ~isempty(joint_mat)
    d=load(joint_mat,'r'); j=d.r;
    checks.joint_solver=struct('source',char(joint_mat),'completed',isfield(j,'spread'), ...
        'numerical_roots',sum(j.rows.numerical_root),'attempts',height(j.rows), ...
        'minimum_scaled_residual',min(j.rows.scaled_residual_inf), ...
        'maximum_scaled_residual',max(j.rows.scaled_residual_inf));
end
fid=fopen(fullfile(r.output_dir,'verification.json'),'w','n','UTF-8'); assert(fid>=0);
fprintf(fid,'%s',jsonencode(checks,PrettyPrint=true)); fclose(fid);
copyfile([mfilename('fullpath') '.m'],r.output_dir);
f=figure('Visible','off','Color','w','Position',[40 40 1250 850]); tiledlayout(f,2,2,'TileSpacing','compact');
nexttile; plot(summary.j_A_cm2,summary.CFD_V,'ko','LineWidth',1.3); hold on;
mid=.5*(summary.V_min+summary.V_max);
errorbar(summary.j_A_cm2,mid,mid-summary.V_min,summary.V_max-mid,'o-','LineWidth',1.2);
grid on; xlabel('Current density (A/cm^2)'); ylabel('Cell voltage (V)');
legend('CFD snapshots','Corrected: settled initializations only','Location','best'); title('No kinetic calibration');
nexttile; state=cellfun(@(p) double(p.valid),r.points); imagesc(state,[0 1]);
colormap(gca,[.96 .80 .72;.70 .87 .77]);
xticks(1:5); xticklabels({'Cold','Old cold','Old alternate','Uniform dry','Uniform wet'}); xtickangle(20);
yticks(1:5); yticklabels(string(r.targets.voltage_V)); ylabel('CFD target voltage (V)');
for i=1:5
    for k=1:5
        if state(i,k), label='settled'; else, label='not settled'; end
        text(k,i,label,'HorizontalAlignment','center','FontSize',9);
    end
end
title('Original relaxation iteration, 61 calls maximum');
nexttile; plot(summary.j_A_cm2,[r.targets.lambda_mem_mean summary.lambda_mem_mean],'o-','LineWidth',1.2);
grid on; xlabel('Current density (A/cm^2)'); ylabel('Membrane water content');
legend('CFD snapshot','Corrected, settled only','Location','best'); title('Water-state comparison');
nexttile; plot(summary.j_A_cm2,100*[summary.max_abs_dissolved_relative summary.max_abs_vapor_relative ...
    .5*(summary.total_relative_min+summary.total_relative_max)],'o-','LineWidth',1.2);
grid on; yline(0,':','HandleVisibility','off'); xlabel('Current density (A/cm^2)'); ylabel('Residual / Faraday water generation (%)');
legend('|Dissolved| max','|Vapor| max','Total signed','Location','best'); title('Balance remains separate from numerical stopping');
sgtitle('One diffusion coefficient corrected | other water-source equations unchanged');
exportgraphics(f,fullfile(r.output_dir,'water_repair_summary.png'),'Resolution',170); close(f);
end
