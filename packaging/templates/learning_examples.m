function report=learning_examples(include_flight,report_file)
%LEARNING_EXAMPLES Run small independent numerical checks from the package.
% include_flight: scalar logical, default false; true adds a 350-cell, 0..1 s
% fixed-health flight. report_file: optional char path for compact JSON.
% Returns numerical diagnostics and wall seconds. No full flight/life batch,
% figures, parallel pool or checkpoints. Existing assertions propagate; on
% failure no success report is written. This is not physical validation.
if nargin<1, include_flight=false; end
if nargin<2, report_file=''; end
validateattributes(include_flight,{'logical'},{'scalar'});
model_root=learning_setup();
report=struct('matlab_release',version('-release'),'model_root',model_root, ...
    'created_utc',char(datetime('now','TimeZone','UTC')));
t=tic; [w,d]=example_water_channel();
report.water=struct('elapsed_s',toc(t),'valid',d.valid, ...
    'lambda_CCL_PEM_ACL',w.lamda,'scaled_residual_inf',d.scaled_residual_inf, ...
    'water_balance_mol_s',d.audit.full_cell_water_balance_mol_s);
t=tic; v=example_pemfc_potential(false);
assert(isfinite(v.V_cell_V));
report.potential=struct('elapsed_s',toc(t),'V_cell_V',v.V_cell_V, ...
    'U_c_min_RHE_V',v.U_c_min_RHE_V,'U_c_max_RHE_V',v.U_c_max_RHE_V);
t=tic; z=test_ccl_layer_interface();
report.pt_interface=struct('elapsed_s',toc(t),'checks',z);
t=tic; f=test_single_stack_flow();
report.flow=struct('elapsed_s',toc(t),'jacobian_relative_errors',f.jacobian_relative_errors, ...
    'air_mass_residual_kg_s',f.air.mass_residual_kg_s, ...
    'hyd_mass_residual_kg_s',f.hyd.mass_residual_kg_s, ...
    'coolant_mass_residual_kg_s',f.coolant.mass_residual_kg_s);
t=tic; p=thermal_shared_parameters(2);
b=thermal_shared_coolant(338.15,[.018;.022;.027],true);
s=thermal_shared_initial(p,353.15);
[next,o]=thermal_shared_step(p,s,[100;70],b,[0 1],[]);
assert(all(isfinite(next.T_K)));
report.thermal=struct('elapsed_s',toc(t),'T_K',next.T_K, ...
    'interval_residual_stack_J',o.interval_residual_stack_J);
if include_flight
    t=tic; r=run_pemfc_transient_aviation_profile_v1(learning_flight_config(1));
    assert(r.state.diagnostics.valid && strcmp(r.state.execution_path,'stage1'));
    assert(isequal(r.hist.t(:),[0;1]) && size(r.hist.V,2)==350);
    assert(all(isfinite(r.hist.V(:))));
    report.flight=struct('elapsed_s',toc(t),'time_points_s',r.hist.t(:), ...
        'n_cell',size(r.hist.V,2),'valid',r.state.diagnostics.valid, ...
        'V_min_V',min(r.hist.V(:)),'V_max_V',max(r.hist.V(:)), ...
        'performance_model',r.config.performance_model,'thermal_model',r.config.thermal_model, ...
        'flow_topology',r.config.flow_topology,'stoich_air',r.config.stoich_air);
end
report.completed=true;
if ~isempty(report_file)
    fid=fopen(report_file,'w','n','UTF-8'); assert(fid~=-1);
    cleanup=onCleanup(@()fclose(fid));
    fprintf(fid,'%s',jsonencode(report,'PrettyPrint',true));
end
disp(report);
end
