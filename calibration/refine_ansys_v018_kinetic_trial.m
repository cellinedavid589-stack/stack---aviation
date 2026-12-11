function a=refine_ansys_v018_kinetic_trial(result_mat)
%REFINE_ANSYS_V018_KINETIC_TRIAL Quantify i0-only compensation on both states.
% result_mat: calibration.mat; requires water_mesh_checks.mat alongside it.
% a: separate cold/alternate-initial-guess diagnostics, not selected physics.
% Expands the search to factors 1e-3..1e4 solely to bracket the anchor.
% Reports active search bounds, per-point factors and fitted-field closure.
% No water state modification, additional fitting parameter or default edit.
root=fileparts(fileparts(mfilename('fullpath'))); addpath(root,fullfile(root,'pemfc_potential'));
d=load(result_mat,'r'); r=d.r; d=load(fullfile(r.output_dir,'water_mesh_checks.mat'),'q'); q=d.q;
a=struct('search_factor_range',[1e-3 1e4],'baseline_i0_c_A_m2Pt',r.parameters.kinetics.i0_c_A_m2Pt, ...
    'qualification','Diagnostic compensation only; no accepted calibrated parameter');
rows=table(); summaries=struct(); anchor=find(r.targets.review_role=="anchor_candidate");
for family=1:2
    if family==1, name='cold'; pts=r.points; else, name='alternate_guess'; pts=q.points; end
    idx=find(cellfun(@(p) p.valid,pts));
    assert(ismember(anchor,idx),'Anchor has no settled water.');
    bounds=log(a.search_factor_range);
    factor_anchor=point_fit(pts{anchor},r.targets.voltage_V(anchor),r,bounds);
    obj=@(z) sum(arrayfun(@(i) (voltage(z,pts{i},r)-r.targets.voltage_V(i))^2,idx));
    [z,~,flag]=fminbnd(obj,bounds(1),bounds(2),optimset('TolX',1e-8,'Display','off'));
    assert(flag>0,'One-parameter minimization failed.');
    factor_pool=exp(z); error_base=[]; error_anchor=[]; error_pool=[];
    for i=idx'
        pt=pts{i}; vb=pt.baseline.V_cell_V;
        [va,ea]=voltage(log(factor_anchor),pt,r); [vp,ep]=voltage(z,pt,r);
        factor_i=point_fit(pt,r.targets.voltage_V(i),r,bounds);
        target=r.targets.voltage_V(i);
        row=table(string(name),r.targets.source_column(i),r.targets.j_saved_A_m2(i)/1e4,target, ...
            vb,va,vp,1e3*(vb-target),1e3*(va-target),1e3*(vp-target),factor_i, ...
            pt.water.lambda_m,max(ea.ccl.field_residual_inf,ep.ccl.field_residual_inf), ...
            max(abs([ea.ccl.charge_error_A_m2 ep.ccl.charge_error_A_m2])), ...
            max(abs([ea.ccl.power_error_W_m2 ep.ccl.power_error_W_m2])), ...
            'VariableNames',{'water_initialization','source_column','j_A_cm2','V_target_V', ...
            'V_baseline_V','V_anchor_V','V_pooled_V','error_baseline_mV','error_anchor_mV', ...
            'error_pooled_mV','factor_for_point','lambda_mem','max_field_residual', ...
            'max_charge_error_A_m2','max_power_error_W_m2'});
        rows=[rows;row]; %#ok<AGROW>
        error_base(end+1)=vb-target; error_anchor(end+1)=va-target; error_pool(end+1)=vp-target; %#ok<AGROW>
    end
    summaries.(name)=struct('settled_points',numel(idx),'anchor_factor',factor_anchor, ...
        'anchor_i0_c_A_m2Pt',factor_anchor*a.baseline_i0_c_A_m2Pt,'pooled_factor',factor_pool, ...
        'pooled_i0_c_A_m2Pt',factor_pool*a.baseline_i0_c_A_m2Pt, ...
        'pooled_at_search_bound',min(abs(z-bounds))<1e-5, ...
        'baseline_RMSE_mV',1e3*sqrt(mean(error_base.^2)), ...
        'anchor_RMSE_mV',1e3*sqrt(mean(error_anchor.^2)), ...
        'pooled_RMSE_mV',1e3*sqrt(mean(error_pool.^2)));
    fprintf('%s: anchor factor %.8g; pooled %.8g; pooled RMSE %.4f mV\n', ...
        name,factor_anchor,factor_pool,summaries.(name).pooled_RMSE_mV);
end
a.summary=summaries; a.rows=rows;
% Same-point additional iterations and grid doubling are numerical checks,
% not CFD accuracy. Preserve failed low-current trace for inspection.
tail=q.points{end}.trace; writetable(tail,fullfile(r.output_dir,'low_current_water_trace.csv'));
save(fullfile(r.output_dir,'refined_kinetic_trial.mat'),'a');
writetable(rows,fullfile(r.output_dir,'refined_kinetic_trial.csv'));
fid=fopen(fullfile(r.output_dir,'refined_kinetic_trial.json'),'w','n','UTF-8'); assert(fid>=0);
fprintf(fid,'%s',jsonencode(rmfield(a,'rows'),PrettyPrint=true)); fclose(fid);
copyfile([mfilename('fullpath') '.m'],fullfile(r.output_dir,'refine_ansys_v018_kinetic_trial.m'));
f=figure('Visible','off','Color','w','Position',[40 40 1180 850]); tiledlayout(f,2,2,'TileSpacing','compact');
for family=1:2
    if family==1, name='cold'; label='Cold water start'; else, name='alternate_guess'; label='Water guess from 0.750 V'; end
    z=rows(rows.water_initialization==name,:); [~,order]=sort(z.j_A_cm2); z=z(order,:);
    nexttile(family); plot(z.j_A_cm2,[z.V_target_V z.V_baseline_V z.V_anchor_V z.V_pooled_V],'o-','LineWidth',1.2);
    grid on; xlabel('Current density (A/cm^2)'); ylabel('Cell voltage (V)'); title(label);
    legend('CFD snapshots','Baseline','0.700 V anchor fit','Pooled i0-only fit','Location','best');
    nexttile(family+2); plot(z.j_A_cm2,[z.error_baseline_mV z.error_anchor_mV z.error_pooled_mV],'o-','LineWidth',1.2);
    grid on; yline(0,':','HandleVisibility','off'); xlabel('Current density (A/cm^2)'); ylabel('Model - CFD (mV)');
    legend('Baseline','Anchor fit','Pooled fit','Location','best');
end
sgtitle('i0-only trial | 0.900 V excluded: water did not settle | no candidate accepted');
exportgraphics(f,fullfile(r.output_dir,'refined_kinetic_trial.png'),'Resolution',170); close(f);
end

function [V,e]=voltage(z,pt,r)
p=r.parameters; p.kinetics.i0_c_A_m2Pt=p.kinetics.i0_c_A_m2Pt*exp(z);
e=pemfc_potential_batch(pt.boundary,pt.water,1,p,r.field_numerics,[]); V=e.V_cell_V;
end

function factor=point_fit(pt,target,r,bounds)
f=@(z) voltage(z,pt,r)-target; factor=NaN;
if f(bounds(1))*f(bounds(2))>0, return; end
[z,~,flag]=fzero(f,bounds,optimset('TolX',1e-8,'Display','off'));
if flag>0, factor=exp(z); end
end
