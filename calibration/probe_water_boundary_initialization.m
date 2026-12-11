function report=probe_water_boundary_initialization()
%PROBE_WATER_BOUNDARY_INITIALIZATION Compare numerical seeds, same equations.
% No physics/tolerance changes. Cold candidates use the supplied gas RH to
% initialize vapor and ionomer equilibrium only; every state is solved anew.
root=fileparts(fileparts(mfilename('fullpath'))); addpath(root);
source=fullfile(root,'calibration_results','water_boundary_revision_20261211', ...
    'run_20261211_015948_500','validation.mat'); data=load(source,'report'); prior=data.report;
report=struct('source',source,'cases',{cell(0,1)},'rows',table());
pt=prior.cases{5}; b=pt.boundary; g=pt.geometry; m=pt.material;
cs=pemfc_stage1_saturation_pressure(b.T_K)/(m.R_J_mol_K*b.T_K);
bulk=[b.C_channel_c_mol_m3 b.C_channel_a_mol_m3];
eq=min(max(pemfc_water_sorption(min(bulk/cs,1)),1.1),24);
seed=struct('Pl_all',[repmat(b.P_c_Pa,1,4) repmat(b.P_a_Pa,1,4)], ...
    'C_vap',[repmat(bulk(1),1,4) repmat(bulk(2),1,4)], ...
    'lamda_all',[eq(1) eq(1) eq(2) eq(2)]);
run('bulk_vapor_equilibrium_lambda',pt,seed);
other=seed; other.lamda_all=[15 11 10 8]; run('bulk_vapor_old_lambda',pt,other);
other=seed; other.C_vap(:)=cs; run('saturated_vapor_equilibrium_lambda',pt,other);
run('warm_from_500',pt,prior.cases{4}.state);
run('warm_from_10000',pt,prior.cases{6}.state);
for k=1:23
    pt=prior.cases{k}; b=pt.boundary; m=pt.material;
    cs=pemfc_stage1_saturation_pressure(b.T_K)/(m.R_J_mol_K*b.T_K);
    bulk=[b.C_channel_c_mol_m3 b.C_channel_a_mol_m3];
    eq=min(max(pemfc_water_sorption(min(bulk/cs,1)),1.1),24);
    seed=struct('Pl_all',[repmat(b.P_c_Pa,1,4) repmat(b.P_a_Pa,1,4)], ...
        'C_vap',[repmat(bulk(1),1,4) repmat(bulk(2),1,4)], ...
        'lamda_all',[eq(1) eq(1) eq(2) eq(2)]);
    run(['cold_' pt.case_id],pt,seed);
end
out=fullfile(root,'calibration_results','water_boundary_revision_20261211','initialization_probe');
if ~isfolder(out), mkdir(out); end
save(fullfile(out,'probe.mat'),'report'); writetable(report.rows,fullfile(out,'cases.csv'));
copyfile([mfilename('fullpath') '.m'],out); disp(report.rows);
    function run(label,pt,seed)
        [s,d]=pemfc_water_steady(pt.boundary,pt.geometry,pt.material,struct('residual_tol',1e-9),seed);
        report.cases{end+1,1}=struct('case_id',label,'state',s,'diagnostics',d,'initial',seed);
        report.rows=[report.rows;table(string(label),d.valid,d.scaled_residual_inf, ...
            string(d.optimizer_output.reason),d.optimizer_output.iterations, ...
            'VariableNames',{'case_id','valid','residual_inf','reason','iterations'})];
        fprintf('%s valid=%d residual=%.6g iterations=%d\n',label,d.valid,d.scaled_residual_inf,d.optimizer_output.iterations);
    end
end
