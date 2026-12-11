function audit = check_coolant_flow_study(output_dir)
%CHECK_COOLANT_FLOW_STUDY Supplemental numerical audit of a completed study.
% Input: study output directory (char). Output: small audit struct, also
% saved as audit.mat/audit.json. Reports measured residuals, no new physical
% acceptance threshold. Re-solves the 75 C/750 L/min point with a smaller
% numerical velocity tolerance, without changing production defaults.
root=fileparts(fileparts(mfilename('fullpath'))); addpath(root); openloop_setup();
s=load(fullfile(output_dir,'study.mat'));
assert(s.result.complete,'CoolantStudy:Incomplete','Audit requires a completed study.');
audit=s.checks;
audit.complete=s.result.complete;
audit.hydraulic_sample_count=numel(s.hydraulic_rows);
audit.transient_case_count=numel(s.transients);
audit.maximum_mass_residual_kg_s=max(abs([s.hydraulic_rows.mass_residual_kg_s]));
audit.maximum_loop_residual_Pa=max([s.hydraulic_rows.loop_residual_Pa]);
audit.maximum_branch_pressure_residual_Pa=max([s.hydraulic_rows.pressure_residual_Pa]);
audit.maximum_steady_energy_residual_W=max(abs([s.thermal_rows.energy_residual_W]));
audit.maximum_steady_rate_residual_K_s=max([s.thermal_rows.rate_residual_K_s]);
audit.maximum_transient_energy_residual_J=0;
audit.maximum_interval_energy_residual_J=0;
audit.maximum_endpoint_power_residual_W=0;
audit.all_histories_complete=true;
for k=1:numel(s.transients)
    a=s.transients{k};
    audit.maximum_transient_energy_residual_J=max(audit.maximum_transient_energy_residual_J,max(abs(a.energy_residual_J)));
    audit.maximum_interval_energy_residual_J=max(audit.maximum_interval_energy_residual_J,a.max_interval_energy_residual_J);
    audit.maximum_endpoint_power_residual_W=max(audit.maximum_endpoint_power_residual_W, ...
        max(abs(a.source_W(2:end)-a.cooling_W(2:end)-a.storage_W(2:end))));
    audit.all_histories_complete=audit.all_histories_complete && isequal(a.t_s,0:300) ...
        && isequal(size(a.T_M_K),[350,301]) && isequal(size(a.T_B_K),[351,301]);
end
audit.estimator_cases=s.estimator_rows;
% Explicit input/geometry/property setup through the existing adapter.
b=struct('T_in_K',s.config.T_in_K(1),'volume_flow_m3_s',750/60000);
base=pemfc_stage1_legacy_coolant(b,s.params.flow,false,[],0,0);
[mc,~,dp,info]=flow_u_coolant_in(750,struct('single_stack',true,'verbose',false,'tolerance',1e-9));
bc=thermal_shared_coolant(b.T_in_K,mc,true);
m=thermal_shared_build(s.params.thermal,bc);
theta=-(m.A\(m.B*s.config.Q_cell_frozen_W));
audit.tighter_solver=struct('tolerance_m_s',1e-9,'converged',info.converged, ...
    'iterations',info.iterations,'residual_Pa',info.final_residual, ...
    'max_branch_flow_change_kg_s',max(abs(mc-base.m_dot_branch_kg_s)), ...
    'total_pressure_change_Pa',dp-base.delta_p_Pa, ...
    'mean_temperature_change_K',b.T_in_K+mean(theta(m.im))-273.15-s.thermal_rows(3).mean_C);
% Mathematical limits at 900 L/min: infinite wall hA, then boards fixed at
% inlet. These are diagnostic bounds, not alternative production parameters.
for c=1:2
    map=s.maps{c}; b=map.samples(end).boundary; m=thermal_shared_build(s.params.thermal,b);
    p=s.params.thermal; ns=p.n_state;
    limitA=m.A-sparse(m.ib,m.ib,(m.flow_cp_W_K-m.G_W_K)/p.C_B_J_K,ns,ns);
    theta=-(limitA\(m.B*s.config.Q_cell_frozen_W));
    solid=-(m.A(m.im,m.im)\(m.B(m.im,:)*s.config.Q_cell_frozen_W));
    audit.capacity(c)=struct('T_in_C',b.T_in_K-273.15, ...
        'heat_at_target_min_flow_W',(s.config.T_mean_target_K(c)-b.T_in_K)/map.mean_rise_K_W(1), ...
        'heat_at_target_max_flow_W',(s.config.T_mean_target_K(c)-b.T_in_K)/map.mean_rise_K_W(end), ...
        'heat_at_target_infinite_flow_W',(s.config.T_mean_target_K(c)-b.T_in_K)/map.limit_mean_rise_K_W, ...
        'infinite_hA_at_900_mean_C',b.T_in_K+mean(theta(m.im))-273.15, ...
        'isothermal_board_mean_C',b.T_in_K+mean(solid)-273.15);
end
files={'flow_u_coolant_in.m','pemfc_coolant_response_map.m', ...
    'pemfc_coolant_flow_estimate.m','calibration/run_coolant_flow_study.m', ...
    'calibration/check_coolant_flow_study.m','calibration/plot_coolant_flow_study.m'};
for k=1:numel(files)
    audit.code_analyzer(k)=struct('file',files{k},'messages',checkcode(fullfile(root,files{k}),'-id'));
end
save(fullfile(output_dir,'audit.mat'),'audit');
fid=fopen(fullfile(output_dir,'audit.json'),'w','n','UTF-8'); clean=onCleanup(@()fclose(fid));
fprintf(fid,'%s',jsonencode(audit,'PrettyPrint',true));
disp(audit);
end
