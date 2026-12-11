function q=check_water_flux_integration(result_dir)
%CHECK_WATER_FLUX_INTEGRATION Verify actual ports, batching and failure path.
% result_dir: completed run_water_flux_repair folder. Writes checks beside it.
root=fileparts(fileparts(mfilename('fullpath'))); addpath(root,fullfile(root,'pemfc_potential'));
d=load(fullfile(result_dir,'flux_repair.mat'),'r'); r=d.r;
q=struct('scalar',table(),'batch',struct(),'failure_rejected',false,'tight',table());
num=struct('mode','cached_fast','verbose_timing',false,'potential',r.field_numerics);
for i=1:5
    pt=r.points{i,1}; in=pt.input; p=struct('n',1,'A_act',pt.geometry.A_act_m2, ...
        'model','potential_field','potential',r.parameters);
    in.health=pemfc_stage1_health(1,1,linspace(0,r.parameters.geometry.L_c_m,r.field_numerics.N_c+1).');
    [cold,cache,dc,tc]=pemfc_stage1_performance(in,p,num,[]);
    [warm,~,dw,tw]=pemfc_stage1_performance(in,p,num,cache);
    assert(dc.valid && dw.valid && strcmp(tc.water_solver,'flux_steady'));
    ev=abs(cold.V_cell_V-pt.electrical.V_cell_V); ew=abs(cold.V_cell_V-warm.V_cell_V);
    assert(ev<1e-8 && ew<1e-8,'Independent core and public port disagree.');
    q.scalar=[q.scalar;table(r.targets.source_column(i),ev,ew,dc.valid,dw.valid,tc.water_residual_inf,tw.cache_reused, ...
        'VariableNames',{'source_column','independent_voltage_error_V','warm_voltage_difference_V', ...
        'cold_valid','warm_valid','flux_residual_inf','cache_reused'})];
    % Tighten solver error and halve finite-difference step, preserving the
    % same final equations and using the computed root as the starting guess.
    [ss,dd]=pemfc_water_steady(pt.boundary,pt.geometry,pt.material, ...
        struct('residual_tol',1e-11,'difference_step',5e-8),pt.state);
    assert(dd.valid);
    ww=struct('lambda_a',ss.lamda(3),'lambda_m',ss.lamda(2),'lambda_c',ss.lamda(1), ...
        's_a',ss.s_a(1:3),'s_c',ss.s_c(1:3));
    ee=pemfc_potential_batch(pt.electrical_boundary,ww,1,r.parameters,r.field_numerics,[]);
    q.tight=[q.tight;table(r.targets.source_column(i),dd.scaled_residual_inf, ...
        abs(ee.V_cell_V-pt.electrical.V_cell_V),max(abs(ss.lamda-pt.state.lamda)), ...
        'VariableNames',{'source_column','flux_residual_inf','voltage_difference_V','lambda_difference'})];
    % The legacy electrical branch also shares the repaired water entry.
    legacy_num=num; legacy_num.water_solver='flux_steady';
    [~,~,ld,~]=pemfc_stage1_legacy_performance(in,p,legacy_num,[]); assert(ld.valid);
end
% Nonidentical cells in a real batched potential call, checked against two
% corresponding scalar calls (shared current, different T and inlet P).
pt=r.points{3,1}; in=pt.input; in.T_rep_K=[in.T_rep_K;in.T_rep_K+.5]; in.ECSA_factor=ones(2,1);
for side={'air','hyd'}
    name=side{1}; v=in.(name); p0=v.P_pre_abs_Pa; pp=[p0;p0+200];
    v.P_pre_abs_Pa=pp; v.p_water_Pa=v.p_water_Pa*pp/p0;
    v.p_reactant_Pa=v.p_reactant_Pa*pp/p0; v.stoich_cell=repmat(v.stoich_cell,2,1); in.(name)=v;
end
edges=linspace(0,r.parameters.geometry.L_c_m,r.field_numerics.N_c+1).';
in.health=pemfc_stage1_health(1,2,edges);
p=struct('n',2,'A_act',pt.geometry.A_act_m2,'model','potential_field','potential',r.parameters);
[bat,~,bd,bt]=pemfc_stage1_performance(in,p,num,[]); assert(bd.valid);
single=zeros(2,1);
for k=1:2
    si=in; si.T_rep_K=in.T_rep_K(k); si.ECSA_factor=1; si.health=pemfc_stage1_health(1,1,edges);
    for side={'air','hyd'}
        name=side{1};
        for field={'P_pre_abs_Pa','p_water_Pa','p_reactant_Pa','stoich_cell'}
            si.(name).(field{1})=in.(name).(field{1})(k);
        end
    end
    sp=p; sp.n=1; one=pemfc_stage1_performance(si,sp,num,[]); single(k)=one.V_cell_V;
end
q.batch=struct('valid',bd.valid,'voltage_V',bat.V_cell_V,'scalar_voltage_V',single, ...
    'max_difference_V',max(abs(single-bat.V_cell_V)), ...
    'thermal_residual_K',bat.internal_diagnostics.layer_temperature_residual_K,'water_residual_inf',bt.water_residual_inf);
assert(q.batch.max_difference_V<1e-8);
bad=num; bad.water_numerics=struct('max_iterations',1);
try
    pemfc_stage1_performance(si,sp,bad,[]);
catch err
    assert(strcmp(err.identifier,'OutputV:WaterNotConverged'));
    q.failure_rejected=true; q.failure_identifier=err.identifier;
end
assert(q.failure_rejected,'Water failure was incorrectly returned as valid.');
save(fullfile(result_dir,'integration_checks.mat'),'q');
writetable(q.scalar,fullfile(result_dir,'integration_scalar.csv')); writetable(q.tight,fullfile(result_dir,'tight_checks.csv'));
files={'Output_V.m','Post_Output_V.m','pemfc_water_steady.m','pemfc_water_flux_residual.m', ...
    'pemfc_stage1_legacy_performance.m','pemfc_potential/pemfc_potential_performance.m', ...
    'calibration/check_water_flux_integration.m','calibration/run_ansys_v018_polarization_calibration.m'};
snapshot=fullfile(result_dir,'integrated_source'); mkdir(snapshot);
q.static=struct();
for k=1:numel(files)
    [~,name,ext]=fileparts(files{k}); copyfile(fullfile(root,files{k}),fullfile(snapshot,[name ext]));
    q.static.(matlab.lang.makeValidName(name))=checkcode(fullfile(root,files{k}),'-id');
end
save(fullfile(result_dir,'integration_checks.mat'),'q');
fprintf('Integration: 5 cold/warm, 5 legacy-electrical, 2-cell batch and failure rejection passed.\n');
disp(q.scalar); disp(q.tight); disp(q.batch);
end
