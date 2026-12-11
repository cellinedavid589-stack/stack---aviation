function checks=test_pemfc_potential_coupled(result_mat)
%TEST_PEMFC_POTENTIAL_COUPLED Verify saved fields survive complete coupling.
% result_mat: completed potential_field result, any duration; read-only.
% Checks SI field identities, layer/node orientation, current, paired heat,
% unchanged physical interval handling and selected-cell history shape.
v=load(result_mat,'result'); r=v.result; h=r.hist; s=h.ccl;
assert(strcmp(r.config.performance_model,'potential_field'));
assert(all(h.stage1.diagnostics_current_valid));
checks.phase_V=max(abs(s.phi_s_c_nodes_V-s.phi_p_c_nodes_V-s.U_c_nodes_RHE_V),[],'all');
checks.layer_mean_V=max(abs(s.U_c_layers_RHE_V-.5*(s.U_c_nodes_RHE_V(:,:,1:end-1)+s.U_c_nodes_RHE_V(:,:,2:end))),[],'all');
checks.temperature_K=max(abs(s.T_ccl_K-h.T_mea),[],'all');
checks.current_A_m2=max(abs(sum(s.q_c_layers_A_m3.*diff(s.x_c_nodes_m,1,3),3)-r.j_A_m2),[],'all');
assert(checks.phase_V<1e-10 && checks.layer_mean_V<1e-12 && checks.temperature_K==0);
assert(checks.current_A_m2<1e-3);
assert(max(abs(squeeze(s.U_c_nodes_RHE_V(end,:,:))-r.state.elec.ccl.U_c_nodes_RHE_V),[],'all')==0);
assert(all(isnan(s.V_ccl_identity_residual_V),'all'));
checks.heat_W=0; checks.layer_temperature_K=0;
for it=2:numel(h.t)
    cp=h.coupling{it}; assert(cp.coupling_voltage_converged && cp.performance_internal_converged);
    for j=1:numel(cp.iterations)
        a=cp.iterations{j};
        expected=r.j_A_m2(it)*r.params.shared.A_act*(1.23-a.V_performance_V);
        checks.heat_W=max(checks.heat_W,max(abs(a.Q_from_performance_W-expected)));
        checks.layer_temperature_K=max(checks.layer_temperature_K,a.performance_internal.layer_temperature_residual_K);
    end
end
assert(checks.heat_W<1e-9 && checks.layer_temperature_K<1e-8);
% A subset with a deliberately non-monotone ordering must preserve axes.
st=r.state; st.options.ccl_history_cell_ids=[350 1 175];
hh=initialize_transient_ccl_history(st); hh=append_transient_ccl_history(hh,st,2);
assert(isequal(squeeze(hh.U_c_nodes_RHE_V(2,:,:)),st.elec.ccl.U_c_nodes_RHE_V([350 1 175],:)));
checks.passed=true; disp(checks);
end
