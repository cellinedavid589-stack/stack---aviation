function checks=check_pemfc_polarization_results(result_mat)
%CHECK_PEMFC_POLARIZATION_RESULTS Numerical audit of a completed experiment.
% result_mat: char/string absolute or project-relative polarization.mat path.
% checks: scalar struct of closure errors and representative-point tables.
% Continues water at the SAME boundary for five further calls and doubles
% the electrical mesh on the saved water state (also 4x at maximum current).
% Probes a second water initial guess at the observed project 0.2 A/cm2 jump.
% Reports differences without
% declaring experimental accuracy or imposing a physical acceptance limit.
% Writes checks MAT/JSON/CSV beside the input. Never overwrites simulation.
data=load(result_mat,'r'); r=data.r;
assert(isfield(r,'summary') && r.sources_unchanged,'Incomplete/changed-source run.');
x=r.rows(r.rows.valid,:);
assert(~isempty(x),'No settled points available.');
checks=struct('result_mat',char(result_mat),'settled',height(x), ...
    'invalid',sum(~r.rows.valid),'max_field_residual',max(x.field_residual), ...
    'max_charge_residual_A_m2',max(abs(x.charge_residual_A_m2)), ...
    'max_power_residual_W_m2',max(abs(x.power_residual_W_m2)), ...
    'max_legacy_replay_error_V',max(x.legacy_replay_error_V), ...
    'max_last_delta_voltage_V',max(x.last_delta_V), ...
    'max_last_delta_lambda',max(x.last_delta_lambda), ...
    'max_last_delta_s',max(x.last_delta_s));
contribution=(x.E_new_V-x.E_old_V)+(x.eta_a_old_V-x.eta_a_new_V) ...
    +(x.eta_c_old_V-x.eta_c_new_V)+(x.ohm_old_V-x.ohm_new_V);
checks.max_decomposition_error_V=max(abs(contribution-x.delta_V));
checks.max_phase_identity_error_V=0;
checks.min_reactant_mol_m3=Inf;
for i=1:numel(r.points)
    pt=r.points{i};
    if ~pt.valid, continue; end
    t=pt.trace(end,:);
    assert(isequal([t.liquid_checks_of_8,t.vapor_checks_of_8, ...
        t.lambda_checks_of_4,t.temperature_checks_of_6],[8 8 4 6]));
    cc=pt.new.ccl;
    phase=max(abs(cc.U_c_nodes_RHE_V-(cc.phi_s_c_nodes_V-cc.phi_p_c_nodes_V)));
    checks.max_phase_identity_error_V=max(checks.max_phase_identity_error_V,phase);
    old=pt.old.internal_diagnostics;
    reactant=[cc.C_Pt_layers_mol_m3,cc.C_g_layers_mol_m3, ...
        old.C_O2.minimum_real,old.C_H2.minimum_real];
    assert(isreal(reactant) && all(isfinite(reactant)) && all(reactant>0));
    checks.min_reactant_mol_m3=min(checks.min_reactant_mol_m3,min(reactant));
    sat=[pt.water.s_a pt.water.s_c];
    assert(isreal(sat) && all(isfinite(sat)) && all(sat>=0 & sat<1));
end
p=struct('n',1,'A_act',.034925,'model','legacy'); probes=table();
for ic=1:numel(r.cases)
    valid=find(cellfun(@(pt) pt.valid,r.points(:,ic)));
    if isempty(valid), continue; end
    [~,mid]=min(abs(r.j_A_cm2(valid)-1));
    selected=unique([valid(1);valid(mid);valid(end)]);
    for ij=selected'
        pt=r.points{ij,ic}; cache=pt.cache; watch=tic;
        for pass=1:5
            [old,cache,d,tm]=pemfc_stage1_legacy_performance(pt.input,p,r.water_numerics,cache);
        end
        w=struct('lambda_a',cache.lamda(:,3),'lambda_c',cache.lamda(:,1), ...
            'lambda_m',cache.lamda(:,2),'s_a',cache.s_a(:,1:3),'s_c',cache.s_c(:,1:3));
        extra=pemfc_potential_batch(pt.boundary,w,1,r.parameters,r.field_numerics,[]);
        finer=r.field_numerics; finer.N_a=2*finer.N_a; finer.N_c=2*finer.N_c;
        refined=pemfc_potential_batch(pt.boundary,pt.water,1,r.parameters,finer,[]);
        mesh4_delta=NaN; mesh4_minus_mesh2=NaN;
        if ij==valid(end)
            finest=finer; finest.N_a=2*finer.N_a; finest.N_c=2*finer.N_c;
            fine4=pemfc_potential_batch(pt.boundary,pt.water,1,r.parameters,finest,[]);
            mesh4_delta=fine4.V_cell_V-pt.new.V_cell_V;
            mesh4_minus_mesh2=fine4.V_cell_V-refined.V_cell_V;
        end
        last_valid=d.valid && isequal([tm.last_sum_liquid_pressure,tm.last_sum_vapor, ...
            tm.last_sum_membrane_water,tm.last_sum_temperature],[8 8 4 6]);
        dl=max(abs([w.lambda_a,w.lambda_m,w.lambda_c] ...
            -[pt.water.lambda_a,pt.water.lambda_m,pt.water.lambda_c]));
        ds=max(abs([w.s_a w.s_c]-[pt.water.s_a pt.water.s_c]));
        row=table(string(r.cases(ic).id),r.j_A_cm2(ij),last_valid, ...
            old.V_cell_V-pt.old.V_cell_V,extra.V_cell_V-pt.new.V_cell_V,dl,ds, ...
            refined.V_cell_V-pt.new.V_cell_V, ...
            refined.ccl.U_c_min_RHE_V-pt.new.ccl.U_c_min_RHE_V, ...
            refined.ccl.U_c_max_RHE_V-pt.new.ccl.U_c_max_RHE_V,mesh4_delta,mesh4_minus_mesh2,toc(watch), ...
            'VariableNames',{'case_id','j_A_cm2','extra_water_valid', ...
            'extra_delta_old_V','extra_delta_new_V','extra_delta_lambda','extra_delta_s', ...
            'mesh_delta_V','mesh_delta_U_min_V','mesh_delta_U_max_V', ...
            'mesh4_delta_V','mesh4_minus_mesh2_V','elapsed_s'});
        probes=[probes;row]; %#ok<AGROW>
    end
end
checks.probes=table2struct(probes);
checks.max_extra_voltage_change_V=max(abs([probes.extra_delta_old_V;probes.extra_delta_new_V]));
checks.max_mesh_voltage_change_V=max(abs(probes.mesh_delta_V));
checks.max_mesh_local_U_change_V=max(abs([probes.mesh_delta_U_min_V;probes.mesh_delta_U_max_V]));
% Diagnose the observed project 0.2 -> 0.3 A/cm2 water-state jump without
% replacing either cold-start curve point or changing physical equations.
ic=find(strcmp({r.cases.id},'project'),1);
i2=find(abs(r.j_A_cm2-.2)<1e-10,1); i3=find(abs(r.j_A_cm2-.3)<1e-10,1);
if ~isempty(ic) && ~isempty(i2) && ~isempty(i3) ...
        && r.points{i2,ic}.valid && r.points{i3,ic}.valid
    pt=r.points{i2,ic}; source=r.points{i3,ic}; cache=pt.cache;
    for name={'s_a','s_c','Pl_all','C_vap','lamda','lamda_all','T_all'}
        cache.(name{1})=source.cache.(name{1});
    end
    prev=[]; trace=table(); settled=false;
    for pass=1:r.settle.max_polish_calls
        [old,cache,d,tm]=pemfc_stage1_legacy_performance(pt.input,p,r.water_numerics,cache);
        w=struct('lambda_a',cache.lamda(:,3),'lambda_c',cache.lamda(:,1), ...
            'lambda_m',cache.lamda(:,2),'s_a',cache.s_a(:,1:3),'s_c',cache.s_c(:,1:3));
        new=pemfc_potential_batch(pt.boundary,w,1,r.parameters,r.field_numerics,[]);
        current=struct('V',[old.V_cell_V,new.V_cell_V], ...
            'lambda',[w.lambda_a,w.lambda_m,w.lambda_c],'s',[w.s_a,w.s_c]);
        dv=Inf; dl=Inf; ds=Inf;
        if ~isempty(prev)
            dv=max(abs(current.V-prev.V)); dl=max(abs(current.lambda-prev.lambda));
            ds=max(abs(current.s-prev.s));
        end
        last_valid=d.valid && isequal([tm.last_sum_liquid_pressure,tm.last_sum_vapor, ...
            tm.last_sum_membrane_water,tm.last_sum_temperature],[8 8 4 6]);
        trace=[trace;table(pass,last_valid,old.V_cell_V,new.V_cell_V,dv,dl,ds, ...
            'VariableNames',{'pass','internal_valid','V_old_V','V_new_V','delta_V','delta_lambda','delta_s'})]; %#ok<AGROW>
        if last_valid && dv<r.settle.voltage_tol_V && dl<r.settle.lambda_abs_tol && ds<r.settle.s_abs_tol
            settled=true; break;
        end
        prev=current;
    end
    checks.water_initial_guess_probe=struct('target_j_A_cm2',.2,'seed_j_A_cm2',.3, ...
        'settled',settled,'calls',pass,'V_old_V',old.V_cell_V,'V_new_V',new.V_cell_V, ...
        'delta_old_from_cold_V',old.V_cell_V-pt.old.V_cell_V, ...
        'delta_new_from_cold_V',new.V_cell_V-pt.new.V_cell_V,'water',w);
    writetable(trace,fullfile(r.output_dir,'water_initial_guess_probe.csv'));
end
writetable(probes,fullfile(r.output_dir,'numerical_probes.csv'));
copyfile([mfilename('fullpath') '.m'],fullfile(r.output_dir,'check_pemfc_polarization_results.m'));
save(fullfile(r.output_dir,'numerical_checks.mat'),'checks');
fid=fopen(fullfile(r.output_dir,'numerical_checks.json'),'w','n','UTF-8'); assert(fid>=0);
fprintf(fid,'%s',jsonencode(checks,PrettyPrint=true)); fclose(fid);
end
