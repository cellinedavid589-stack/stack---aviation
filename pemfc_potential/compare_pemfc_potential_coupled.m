function summary=compare_pemfc_potential_coupled(old_mat,new_mat,outdir)
%COMPARE_PEMFC_POTENTIAL_COUPLED Read-only analysis of two independent runs.
% Inputs: absolute result.mat paths, legacy then potential_field, matching
% prescribed current, gas/cooling boundary, grid and initial conditions.
% Writes compact evidence MAT/JSON/CSV and figures to potential_results.
% Optional outdir re-exports derived artifacts in an existing output folder.
% No physics solves or parameter fitting. Runtime excludes runner exports.
v=load(old_mat,'result'); old=v.result; clear v;
v=load(new_mat,'result'); new=v.result; clear v;
assert(strcmp(old.config.performance_model,'legacy'));
assert(strcmp(new.config.performance_model,'potential_field'));
assert(isequal(old.hist.t,new.hist.t) && isequal(old.j_A_m2,new.j_A_m2));
assert(old.sources_unchanged_during_run && new.sources_unchanged_during_run);
assert(all(old.hist.stage1.diagnostics_current_valid) && all(new.hist.stage1.diagnostics_current_valid));
assert(isequal(size(new.hist.ccl.U_c_nodes_RHE_V),[numel(new.hist.t),new.params.shared.n,11]));
root=fileparts(fileparts(mfilename('fullpath')));
if nargin<3
    stamp=char(datetime('now','TimeZone','Asia/Shanghai','Format','yyyyMMdd_HHmmss_SSS'));
    outdir=fullfile(root,'potential_results',['coupled_' stamp]); mkdir(outdir);
else
    assert(isfolder(outdir),'Re-export requires an existing output folder.');
end
t=new.hist.t; J=new.j_A_m2; A=new.params.shared.A_act;
ho=old.hist; hn=new.hist; cn=hn.ccl; nc=size(hn.V,2);
summary=struct('scope','Independent dynamic gas/water/thermal/performance runs; fixed ECSA=1', ...
    'output_dir',outdir,'legacy_result',old_mat,'field_result',new_mat, ...
    'legacy',run_summary(old),'field',run_summary(new));
summary.mean_voltage_delta_V=mean(hn.V-ho.V,'all');
summary.final_mean_voltage_delta_V=mean(hn.V(end,:)-ho.V(end,:));
summary.final_mean_temperature_delta_K=mean(hn.T_mea(end,:)-ho.T_mea(end,:));
summary.full_runtime_ratio=summary.field.solver_elapsed_s/summary.legacy.solver_elapsed_s;
summary.full_runtime_change_pct=100*(summary.full_runtime_ratio-1);
summary.local_potential_range_V=[min(cn.U_c_nodes_RHE_V,[],'all'),max(cn.U_c_nodes_RHE_V,[],'all')];
summary.thickness_span_range_mV=1000*[min(cn.U_c_span_V,[],'all'),max(cn.U_c_span_V,[],'all')];
summary.mean_thickness_span_mV=1000*mean(cn.U_c_span_V,'all');
summary.max_charge_error_A_m2=max(cn.charge_error_A_m2,[],'all');
summary.max_power_error_W_m2=max(abs(cn.power_error_W_m2),[],'all');
summary.max_field_residual_inf=max(cn.field_residual_inf,[],'all');
summary.max_phase_identity_error_V=max(cn.phase_identity_error_V,[],'all');
summary.life_temperature_matches_performance_K=max(abs(cn.T_ccl_K-hn.T_mea),[],'all');
summary.Pt_dissolved_oxygen_range_mol_m3=[min(cn.C_Pt_layers_mol_m3,[],'all'),max(cn.C_Pt_layers_mol_m3,[],'all')];
summary.gas_oxygen_range_mol_m3=[min(cn.C_g_layers_mol_m3,[],'all'),max(cn.C_g_layers_mol_m3,[],'all')];
summary.max_water_lambda_difference=max(abs(cn.lambda_ccl-ho.ccl.lambda_ccl),[],'all');
summary.max_water_s_difference=max(abs(cn.s_ccl-ho.ccl.s_ccl),[],'all');
Pold=J*A.*sum(ho.V,2); Pnew=J*A.*sum(hn.V,2);
series=table(t,J,mean(ho.V,2),mean(hn.V,2),mean(ho.T_mea,2),mean(hn.T_mea,2), ...
    Pold,Pnew,mean(ho.ccl.V_ccl_rhe_V,2),mean(cn.V_ccl_rhe_V,2), ...
    min(cn.U_c_min_RHE_V,[],2),max(cn.U_c_max_RHE_V,[],2), ...
    1000*mean(cn.U_c_span_V,2),'VariableNames',{'t_s','J_A_m2','V_old_mean_V', ...
    'V_field_mean_V','T_old_mean_K','T_field_mean_K','P_old_W','P_field_W', ...
    'U_old_representative_mean_V','U_field_mean_V','U_field_min_V','U_field_max_V','mean_span_mV'});
writetable(series,fullfile(outdir,'timeseries.csv'));
[tt,cc]=ndgrid(t,1:nc);
cells=table(tt(:),cc(:),ho.V(:),hn.V(:),ho.T_mea(:),hn.T_mea(:), ...
    ho.ccl.V_ccl_rhe_V(:),cn.V_ccl_rhe_V(:),cn.U_c_min_RHE_V(:),cn.U_c_max_RHE_V(:), ...
    ho.ccl.lambda_ccl(:),cn.lambda_ccl(:),ho.ccl.s_ccl(:),cn.s_ccl(:), ...
    'VariableNames',{'t_s','cell_id','V_old_V','V_field_V','T_old_K','T_field_K', ...
    'U_old_representative_V','U_field_mean_V','U_field_min_V','U_field_max_V', ...
    'lambda_c_old','lambda_c_field','s_c_old','s_c_field'});
writetable(cells,fullfile(outdir,'cells.csv'));
[tt,cc,ll]=ndgrid(t,1:nc,1:11);
nodes=table(tt(:),cc(:),ll(:),cn.x_c_nodes_m(:),cn.U_c_nodes_RHE_V(:), ...
    cn.phi_s_c_nodes_V(:),cn.phi_p_c_nodes_V(:), ...
    'VariableNames',{'t_s','cell_id','node','x_membrane_to_gas_m','U_RHE_V','phi_s_V','phi_p_V'});
writetable(nodes,fullfile(outdir,'cathode_nodes.csv'));
[tt,cc,ll]=ndgrid(t,1:nc,1:10);
layers=table(tt(:),cc(:),ll(:),cn.x_c_layers_m(:),cn.U_c_layers_RHE_V(:), ...
    cn.C_Pt_layers_mol_m3(:),cn.C_hat_Pt_layers_mol_m3(:),cn.C_g_layers_mol_m3(:),cn.q_c_layers_A_m3(:), ...
    'VariableNames',{'t_s','cell_id','layer','x_membrane_to_gas_m','U_RHE_V', ...
    'C_Pt_dissolved_mol_m3','C_hat_Pt_gas_equivalent_mol_m3','C_g_mol_m3','q_c_A_m3'});
writetable(layers,fullfile(outdir,'cathode_layers.csv'));
fid=fopen(fullfile(outdir,'summary.json'),'w','n','UTF-8'); assert(fid>=0);
fprintf(fid,'%s',jsonencode(summary,PrettyPrint=true)); fclose(fid);
save(fullfile(outdir,'comparison.mat'),'summary','series');
f=figure('Visible','off','Color','w','Position',[40 40 1300 900]);
tiledlayout(f,3,2,'TileSpacing','compact');
nexttile; plot(t,[series.V_old_mean_V,series.V_field_mean_V],'LineWidth',1.5); grid on;
ylabel('Mean cell voltage (V)'); xlabel('Time (s)'); legend('Legacy coupled','Field coupled','Location','best');
nexttile; plot(t,[Pold Pnew]/1000,'LineWidth',1.5); grid on; ylabel('Gross stack power (kW)'); xlabel('Time (s)');
ylim([5*floor(min([Pold;Pnew])/5000),5*ceil(max([Pold;Pnew])/5000)]);
nexttile; plot(t,[series.T_old_mean_K series.T_field_mean_K]-273.15,'LineWidth',1.5); grid on;
ylabel('Mean cell temperature (degC)'); xlabel('Time (s)');
nexttile; fill([t;flipud(t)],[series.U_field_min_V;flipud(series.U_field_max_V)], ...
    [.85 .92 1],'EdgeColor','none'); hold on;
plot(t,series.U_old_representative_mean_V,'--','LineWidth',1.4);
plot(t,series.U_field_mean_V,'LineWidth',1.4); grid on; ylabel('Cathode potential (V vs RHE)'); xlabel('Time (s)');
legend('Field: all cells/nodes','Legacy representative mean','Field thickness/cell mean','Location','best');
nexttile;
ids=[1,round(nc/2),nc];
plot(squeeze(cn.x_c_nodes_m(end,1,:))*1e6,squeeze(cn.U_c_nodes_RHE_V(end,ids,:))','LineWidth',1.5);
grid on; xlabel('CCL position: membrane to gas (um)'); ylabel('Final U (V vs RHE)');
legend(compose('Cell %d',ids),'Location','best');
nexttile; values=[summary.legacy.solver_elapsed_s summary.field.solver_elapsed_s];
bar(1:2,values); xticks(1:2); xticklabels({'Legacy','Field'});
ylabel('Complete solver wall time (s)'); grid on;
for i=1:2, text(i,values(i),sprintf('%.1f s',values(i)),'HorizontalAlignment','center','VerticalAlignment','bottom'); end
sgtitle('350 cells, 60 s: independent coupled runs, identical prescribed boundaries');
exportgraphics(f,fullfile(outdir,'coupled_comparison.png'),'Resolution',160); close(f);
fprintf('%s\n',jsonencode(summary,PrettyPrint=true));
end

function s=run_summary(r)
h=r.hist; s=r.coupling_exports.summary;
s.voltage_range_V=[min(h.V,[],'all'),max(h.V,[],'all')];
s.representative_potential_range_V=[min(h.ccl.V_ccl_rhe_V,[],'all'),max(h.ccl.V_ccl_rhe_V,[],'all')];
s.final_gross_power_W=r.j_A_m2(end)*r.params.shared.A_act*sum(h.V(end,:));
s.performance_elapsed_s=h.timing_init.initial_output_v_detail.total;
s.electrical_field_elapsed_s=field_time(h.timing_init.initial_output_v_detail);
s.initialization_elapsed_s=h.timing_init.total;
s.initial_performance_elapsed_s=h.timing_init.initial_output_v_detail.total;
s.internal_water_iterations=h.timing_init.initial_output_v_detail.iterations;
for it=2:numel(h.t)
    for j=1:numel(h.coupling{it}.iterations)
        tm=h.coupling{it}.iterations{j}.performance_timing;
        s.performance_elapsed_s=s.performance_elapsed_s+tm.total;
        s.electrical_field_elapsed_s=s.electrical_field_elapsed_s+field_time(tm);
        s.internal_water_iterations=s.internal_water_iterations+tm.iterations;
    end
end
s.full_initialization_excluded_s=s.solver_elapsed_s-s.initialization_elapsed_s;
s.final_max_voltage_residual_V=h.coupling{end}.max_voltage_residual_V;
s.all_states_valid=all(h.stage1.diagnostics_current_valid);
s.sources_unchanged=r.sources_unchanged_during_run;
end

function t=field_time(tm)
t=0; if isfield(tm,'electrical_field'), t=tm.electrical_field; end
end
