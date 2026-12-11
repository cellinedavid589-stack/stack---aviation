function q=replay_ansys_v018_profile(result_dir)
%REPLAY_ANSYS_V018_PROFILE Actual public-port run with the saved fitted profile.
% result_dir: analyze_repaired_polarization folder. Returns/writes q with
% cold/warm voltage, state, membrane power/heat checks and profile metadata.
root=fileparts(fileparts(mfilename('fullpath'))); addpath(root,fullfile(root,'pemfc_potential'));
d=load(fullfile(result_dir,'analysis.mat'),'r'); r=d.r;
d=load(fullfile(result_dir,'conductivity_candidates.mat'),'f'); selected=d.f.models{1};
q=struct('profile','ansys_v018_provisional','rows',table(),'points',{cell(5,1)});
for i=1:5
    pt=r.points{i}; opts=struct('performance_model','potential_field', ...
        'potential_parameter_profile',q.profile,'n',1,'A_act',r.targets.area_m2(i),'output_v_mode','cached_fast');
    [params,num,resolved]=pemfc_stage1_parameters(opts);
    in=pt.input; in.health=resolved.health;
    [out,cache,diag,timing]=pemfc_stage1_performance(in,params.performance,num.performance,[]);
    [warm,~,dw,~]=pemfc_stage1_performance(in,params.performance,num.performance,cache);
    assert(diag.valid&&dw.valid);
    assert(abs(params.performance.potential.kinetics.i0_c_A_m2Pt-selected.parameters.kinetics.i0_c_A_m2Pt)<1e-16);
    assert(abs(params.performance.potential.geometry.proton_conductivity_scale-selected.parameters.geometry.proton_conductivity_scale)<1e-12);
    expected=pemfc_potential_batch(pt.boundary,pt.water,1,selected.parameters,r.field_numerics,[]);
    mismatch=abs(out.V_cell_V-expected.V_cell_V); assert(mismatch<1e-9);
    % Check the actual thermal source against electrical work across the
    % membrane, independently of the conductivity expression in Get_ST.
    phi=out.ccl.phi_p_membrane_nodes_V;
    membrane_power=in.j_A_m2*(phi(1)-phi(2));
    membrane_heat=out.internal_diagnostics.layer_heat_sources_W_m3(4)*params.performance.potential.geometry.L_mem_m;
    power_error=abs(membrane_power-membrane_heat); assert(power_error<1e-8);
    water_delta=max(abs(cache.water.lamda-pt.state.lamda)); assert(water_delta<1e-8);
    q.points{i}=struct('out',out,'cache',cache,'diagnostics',diag,'timing',timing);
    cc=out.ccl;
    q.rows=[q.rows;table(r.targets.source_column(i),r.targets.j_saved_A_m2(i)/1e4,r.targets.voltage_V(i), ...
        pt.electrical.V_cell_V,out.V_cell_V,1000*(out.V_cell_V-r.targets.voltage_V(i)), ...
        cc.E_thermo_V,cc.eta_a_V,cc.eta_c_V,cc.eta_ohm_V,cc.V_ccl_rhe_V, ...
        mismatch,abs(warm.V_cell_V-out.V_cell_V),water_delta,power_error, ...
        timing.water_residual_inf,out.internal_diagnostics.layer_temperature_residual_K, ...
        'VariableNames',{'source_column','j_A_cm2','CFD_V','baseline_V','calibrated_V','error_mV', ...
        'E_eq_V','eta_a_V','eta_c_V','ohmic_V','U_c_mean_RHE_V','direct_port_difference_V', ...
        'warm_difference_V','water_lambda_difference','membrane_power_heat_error_W_m2','water_residual','thermal_residual_K'})];
end
devopts=opts; devopts.potential_parameter_profile='development';
dev=pemfc_stage1_parameters(devopts); q.flow_parameters_unchanged=isequal(dev.flow,params.flow);
assert(q.flow_parameters_unchanged);
q.parameters=params.performance.potential; q.field_numerics=num.performance.potential;
q.RMSE_mV=sqrt(mean(q.rows.error_mV.^2)); q.max_error_mV=max(abs(q.rows.error_mV));
q.core_checks=test_pemfc_potential();
files={'Output_V.m','pemfc_water_steady.m','pemfc_water_flux_residual.m','pemfc_stage1_parameters.m', ...
    'pemfc_stage1_legacy_performance.m','pemfc_potential/pemfc_potential_parameters.m', ...
    'pemfc_potential/pemfc_potential_solve.m','pemfc_potential/pemfc_potential_reaction.m', ...
    'pemfc_potential/pemfc_potential_batch.m','pemfc_potential/pemfc_potential_performance.m', ...
    'calibration/analyze_repaired_polarization.m','calibration/fit_repaired_polarization.m', ...
    'calibration/fit_repaired_conductivity.m','calibration/validate_repaired_calibration.m', ...
    'calibration/replay_ansys_v018_profile.m'};
snapshot=fullfile(result_dir,'final_source'); if ~isfolder(snapshot), mkdir(snapshot); end
q.static=struct(); q.source_manifest=table();
for k=1:numel(files)
    [~,name,ext]=fileparts(files{k}); src=fullfile(root,files{k}); copyfile(src,fullfile(snapshot,[name ext]));
    q.static.(matlab.lang.makeValidName(name))=checkcode(src,'-id');
    fid=fopen(src,'rb'); bytes=fread(fid,Inf,'*uint8'); fclose(fid);
    md=java.security.MessageDigest.getInstance('SHA-256'); md.update(bytes);
    hash=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
    q.source_manifest=[q.source_manifest;table(string(files{k}),string(hash),'VariableNames',{'file','SHA256'})];
end
save(fullfile(result_dir,'profile_replay.mat'),'q','-v7.3');
writetable(q.rows,fullfile(result_dir,'calibrated_profile.csv')); writetable(q.source_manifest,fullfile(result_dir,'final_source_manifest.csv'));
fprintf('Profile replay: RMSE %.6f mV, max %.6f mV; all 5 cold/warm and membrane heat checks passed.\n',q.RMSE_mV,q.max_error_mV);
disp(q.rows);
end
