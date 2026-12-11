function r=analyze_repaired_polarization()
%ANALYZE_REPAIRED_POLARIZATION Fresh steady baseline and parameter sensitivities.
% No inputs. Uses versioned v018 boundaries and repaired explicit water core.
% r contains full fields, exact loss closure, membrane-only counterfactual,
% one-at-a-time kinetic/transport sensitivity, and unchanged source snapshots.
root=fileparts(fileparts(mfilename('fullpath'))); addpath(root,fullfile(root,'pemfc_potential'));
inputdir=fullfile(root,'calibration_results','water_flux_repair_20261210_105629_628');
d=load(fullfile(inputdir,'flux_repair.mat'),'r'); old=d.r;
[c,g,k,tr,fn,area]=pemfc_potential_parameters(); fn.N_a=20; fn.N_c=40;
p=struct('constants',c,'geometry',g,'kinetics',k,'transport',tr,'area',area);
stamp=char(datetime('now','TimeZone','Asia/Shanghai','Format','yyyyMMdd_HHmmss_SSS'));
outdir=fullfile(root,'calibration_results',['repaired_polarization_' stamp]); mkdir(outdir);
r=struct('output_dir',outdir,'targets',old.targets,'parameters',p,'field_numerics',fn, ...
    'points',{cell(5,1)},'rows',table(),'sensitivities',table());
names={'i0_a_A_m2Pt','i0_c_A_m2Pt','alpha_c','rho_loc_ref_s_m'};
for i=1:5
    prev=old.points{i,1}; [s,wd]=pemfc_water_steady(prev.boundary,prev.geometry,prev.material,struct(),[]);
    assert(wd.valid); w=struct('lambda_a',s.lamda(3),'lambda_m',s.lamda(2), ...
        'lambda_c',s.lamda(1),'s_a',s.s_a(1:3),'s_c',s.s_c(1:3));
    b=prev.electrical_boundary;
    e=pemfc_potential_batch(b,w,1,p,fn,[]);
    full=pemfc_potential_solve(b,w,p.area,g,k,tr,c,fn,[]);
    kap=(.5139*w.lambda_m-.326)*exp(1268*(1/303.15-1/b.T_K));
    kapcfd=(.5139*old.targets.lambda_mem_mean(i)-.326)*exp(1268*(1/303.15-1/b.T_K));
    mem=b.J_A_m2*g.L_mem_m/kap; cfdmem=b.J_A_m2*g.L_mem_m/kapcfd;
    counterfactual=w; counterfactual.lambda_m=old.targets.lambda_mem_mean(i);
    ecfd=pemfc_potential_batch(b,counterfactual,1,p,fn,[]);
    assert(abs(ecfd.V_cell_V-e.V_cell_V-(mem-cfdmem))<1e-10);
    cc=e.ccl;
    r.points{i}=struct('boundary',b,'water_boundary',prev.boundary,'water_geometry',prev.geometry, ...
        'water_material',prev.material,'state',s,'water',w,'water_diagnostics',wd,'electrical',e, ...
        'full_field',full,'membrane_only_counterfactual',ecfd,'input',prev.input);
    row=table(old.targets.source_column(i),b.J_A_m2/1e4,old.targets.voltage_V(i),e.V_cell_V, ...
        1e3*(e.V_cell_V-old.targets.voltage_V(i)),cc.E_thermo_V,cc.eta_a_V,cc.eta_c_V,cc.eta_ohm_V,mem, ...
        cc.eta_ohm_V-mem,w.lambda_a,w.lambda_m,w.lambda_c,old.targets.lambda_mem_mean(i), ...
        1e3*(mem-cfdmem),ecfd.V_cell_V,wd.scaled_residual_inf, ...
        'VariableNames',{'source_column','j_A_cm2','CFD_V','model_V','error_mV','E_eq_V','eta_a_V', ...
        'eta_c_V','ohmic_total_V','membrane_ohmic_V','other_conduction_V','lambda_a','lambda_m','lambda_c', ...
        'lambda_CFD','membrane_counterfactual_gain_mV','membrane_counterfactual_V','water_residual'});
    r.rows=[r.rows;row];
    for z=1:numel(names)
        name=names{z}; pp=p; pm=p; step=.05;
        if z<4, group='kinetics'; else, group='transport'; end
        pp.(group).(name)=p.(group).(name)*exp(step); pm.(group).(name)=p.(group).(name)*exp(-step);
        ep=pemfc_potential_batch(b,w,1,pp,fn,[]); em=pemfc_potential_batch(b,w,1,pm,fn,[]);
        r.sensitivities=[r.sensitivities;table(old.targets.source_column(i),string(name), ...
            (ep.V_cell_V-em.V_cell_V)/(2*step)*1e3, ...
            'VariableNames',{'source_column','parameter','dV_dlogparameter_mV'})];
    end
end
r.baseline_RMSE_mV=sqrt(mean(r.rows.error_mV.^2));
save(fullfile(outdir,'analysis.mat'),'r','-v7.3');
writetable(r.rows,fullfile(outdir,'baseline_decomposition.csv'));
writetable(r.sensitivities,fullfile(outdir,'parameter_sensitivity.csv'));
files={'Output_V.m','pemfc_water_steady.m','pemfc_water_flux_residual.m', ...
    'pemfc_potential/pemfc_potential_parameters.m','pemfc_potential/pemfc_potential_solve.m', ...
    'pemfc_potential/pemfc_potential_reaction.m','pemfc_potential/pemfc_potential_batch.m', ...
    'calibration/analyze_repaired_polarization.m'};
snapshot=fullfile(outdir,'source_used'); mkdir(snapshot);
for j=1:numel(files), [~,name,ext]=fileparts(files{j}); copyfile(fullfile(root,files{j}),fullfile(snapshot,[name ext])); end
disp(r.rows); disp(r.sensitivities); fprintf('Baseline RMSE %.6f mV. %s\n',r.baseline_RMSE_mV,outdir);
end
