function summary=report_water_flux_repair(result_dir)
%REPORT_WATER_FLUX_REPAIR Publish numerical evidence without parameter fitting.
d=load(fullfile(result_dir,'flux_repair.mat'),'r'); r=d.r;
d=load(fullfile(result_dir,'integration_checks.mat'),'q'); q=d.q;
assert(all(r.rows.valid));
cases=table(); maxflux=0; maxsource=0; maxidentity=0; initial_projections=0;
for i=1:5
    p=r.points{i,1}; a=p.diagnostics.audit; gen=a.generation_mol_m2_s;
    row=table(r.targets.source_column(i),r.targets.j_saved_A_m2(i)/1e4,r.targets.voltage_V(i), ...
        p.electrical.V_cell_V,1e3*(p.electrical.V_cell_V-r.targets.voltage_V(i)), ...
        p.water.lambda_m,r.targets.lambda_mem_mean(i),r.spread.valid_guesses(i), ...
        1e3*r.spread.voltage_spread_V(i),r.spread.lambda_spread(i),gen, ...
        sum(a.liquid_out_mol_m2_s),sum(a.vapor_out_mol_m2_s), ...
        'VariableNames',{'source_column','j_A_cm2','CFD_V','model_V','error_mV','lambda_m','lambda_CFD', ...
        'valid_guesses','voltage_spread_mV','lambda_spread','generation_mol_m2_s', ...
        'liquid_out_mol_m2_s','vapor_out_mol_m2_s'});
    cases=[cases;row];
    for k=1:5
        pt=r.points{i,k}; a=pt.diagnostics.audit; la=pt.legacy_audit;
        for name={'liquid_gradient_residual_mol_m2_s','vapor_gradient_residual_mol_m2_s', ...
                'dissolved_interface_residual_mol_m2_s','vapor_balance_mol_m2_s','total_balance_mol_m2_s'}
            maxflux=max(maxflux,max(abs(a.(name{1})-la.(name{1}))));
        end
        maxsource=max(maxsource,max(abs([a.S_vl_mol_m3_s-la.S_vl_mol_m3_s,a.S_vm_mol_m3_s-la.S_vm_mol_m3_s])));
        maxidentity=max(maxidentity,abs(a.balance_identity_error));
        if ~isempty(pt.initial)
            T=pt.boundary.T_K; cs=pemfc_stage1_saturation_pressure(T)/(8.314*T);
            base=[repmat(pt.boundary.P_c_Pa,1,4),repmat(pt.boundary.P_a_Pa,1,4)];
            raw=[(pt.initial.Pl_all(2:7)-base(2:7))/1e4,pt.initial.C_vap([2 3 4 6 7 8])/cs,pt.initial.lamda_all/10].';
            initial_projections=initial_projections+any(abs(raw-pt.diagnostics.initial_x)>1e-10);
        end
    end
end
summary=struct('valid_roots',sum(r.rows.valid),'total_roots',height(r.rows), ...
    'max_scaled_local_residual',max(r.rows.residual_inf), ...
    'max_total_balance_relative_to_generation',max(abs(r.rows.total_relative)), ...
    'max_phase_balance_relative_to_generation',max(abs(r.rows{:,{'liquid_relative','vapor_relative','dissolved_relative'}}),[],'all'), ...
    'max_voltage_spread_mV',max(cases.voltage_spread_mV),'max_lambda_spread',max(cases.lambda_spread), ...
    'max_legacy_flux_difference_mol_m2_s',maxflux,'max_legacy_source_difference_mol_m3_s',maxsource, ...
    'max_balance_identity_error_mol_m2_s',maxidentity,'initial_guesses_projected',initial_projections, ...
    'max_tightened_voltage_difference_V',max(q.tight.voltage_difference_V), ...
    'batch_scalar_difference_V',q.batch.max_difference_V,'batch_thermal_residual_K',q.batch.thermal_residual_K, ...
    'failure_rejected',q.failure_rejected,'elapsed_s',r.elapsed_s,'static_checks',q.static);
writetable(cases,fullfile(result_dir,'case_summary.csv'));
fid=fopen(fullfile(result_dir,'verification.json'),'w','n','UTF-8'); assert(fid>=0);
fprintf(fid,'%s',jsonencode(summary,PrettyPrint=true)); fclose(fid);
f=figure('Visible','off','Color','w','Position',[100 100 1200 810]);
tiledlayout(2,2,'TileSpacing','compact','Padding','compact'); colors=lines(5);
nexttile; [j,idx]=sort(cases.j_A_cm2);
plot(j,cases.CFD_V(idx),'ko--','DisplayName','Ansys saved fields'); hold on;
plot(j,cases.model_V(idx),'s-','LineWidth',1.4,'DisplayName','Repaired model');
xlabel('Current density (A cm^{-2})'); ylabel('Cell voltage (V)'); title('Unfitted polarization'); grid on; legend('Location','southwest');
nexttile; plot(j,cases.lambda_CFD(idx),'ko--','DisplayName','Ansys saved fields'); hold on;
plot(j,cases.lambda_m(idx),'s-','LineWidth',1.4,'DisplayName','Repaired model');
xlabel('Current density (A cm^{-2})'); ylabel('Membrane water content, \lambda'); title('Same steady state from all five starts'); grid on; legend('Location','southwest');
nexttile; hold on;
for k=1:5
    z=r.rows(r.rows.initialization==string(r.labels{k}),:);
    semilogy(1:5,z.residual_inf,'o-','Color',colors(k,:),'DisplayName',strrep(r.labels{k},'_',' '));
end
set(gca,'YScale','log'); yline(1e-9,'k--','Root tolerance','HandleVisibility','off');
xticks(1:5); xticklabels(cases.source_column); xlabel('Workbook case'); ylabel('Maximum scaled flux residual');
title('25 / 25 starts converged'); grid on; legend('Location','southwest','FontSize',8);
nexttile;
bar(1:5,[cases.liquid_out_mol_m2_s,cases.vapor_out_mol_m2_s]./cases.generation_mol_m2_s,'stacked'); hold on;
plot(1:5,ones(5,1),'ko--','LineWidth',1.2); xticks(1:5); xticklabels(cases.source_column);
xlabel('Workbook case'); ylabel('Net outward water / reaction water');
title('Porous-domain boundary water balance'); legend('Liquid','Vapor','Reaction production','Location','best'); grid on;
sgtitle('Water-source repair and multistart verification | 2026-12-10');
exportgraphics(f,fullfile(result_dir,'water_flux_repair_summary.png'),'Resolution',180); close(f);
copyfile([mfilename('fullpath') '.m'],result_dir);
disp(summary); disp(cases);
end
