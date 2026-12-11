function report=test_pemfc_potential()
%TEST_PEMFC_POTENTIAL Independent numerical/physics checks for document 32.
% No inputs; returns measured errors/iterations. No files or plots.
% Asserts numerical identities, positivity and expected operating direction;
% these checks do not constitute project material validation/acceptance.
[c,g,k,tr,num,area]=pemfc_potential_parameters();
b=struct('J_A_m2',1e4,'T_K',353.15,'P_a_Pa',2e5,'P_c_Pa',2e5, ...
    'C_H2_ch',40,'C_O2_ch',7);
w=struct('lambda_a',14,'lambda_c',14,'lambda_m',14,'s_a',[.1 .1 .1],'s_c',[.1 .1 .1]);
[o,guess]=pemfc_potential_solve(b,w,area,g,k,tr,c,num);
report=struct('nominal_voltage_V',o.V_cell_V,'cathode_range_V', ...
    [o.U_c_min_RHE_V o.U_c_max_RHE_V],'nominal_diagnostics',o.diagnostics);
assert(o.diagnostics.residual_inf<num.residual_tol);
assert(o.diagnostics.charge_error_A_m2<1e-3);
assert(abs(o.diagnostics.power_error_W_m2)<1e-3);
assert(o.diagnostics.phase_identity_error_V<1e-7);
assert(abs(o.anode_external.phi_s_V(end))<1e-10);
assert(abs(o.cathode_external.phi_s_V(end)-o.V_cell_V)<1e-10);
assert(all(o.cathode.C_Pt_mol_m3>0));
assert(all(o.cathode.C_hat_Pt_mol_m3<=o.cathode.C_g_mid_mol_m3));
assert(all(o.cathode.q_A_m3>0) && all(o.anode.q_A_m3>0));
assert(all(o.cathode.eta_V<0) && all(o.anode.eta_V>0));
[warm,~]=pemfc_potential_solve(b,w,area,g,k,tr,c,num,guess);
report.warm_voltage_difference_V=warm.V_cell_V-o.V_cell_V;
assert(abs(report.warm_voltage_difference_V)<1e-8);
assert(warm.diagnostics.iterations_c==0);
bf=b; bf.J_A_m2=0;
z=pemfc_potential_solve(bf,w,area,g,k,tr,c,num);
expected=k.E0_298_V+k.dE0_dT_V_K*(b.T_K-298.15) ...
    +c.R*b.T_K/(2*c.F)*log(c.R*b.T_K*b.C_H2_ch/c.p_ref_Pa) ...
    +c.R*b.T_K/(4*c.F)*log(c.R*b.T_K*b.C_O2_ch/c.p_ref_Pa);
report.zero_current_voltage_error_V=z.V_cell_V-expected;
assert(abs(report.zero_current_voltage_error_V)<1e-10);
nf=num; nf.N_a=10; nf.N_c=20;
fine=pemfc_potential_solve(b,w,area,g,k,tr,c,nf);
report.grid_voltage_difference_V=fine.V_cell_V-o.V_cell_V;
degraded=area; degraded.c=.5*area.c;
d=pemfc_potential_solve(b,w,degraded,g,k,tr,c,num);
report.half_area_voltage_change_V=d.V_cell_V-o.V_cell_V;
assert(d.U_c_mean_RHE_V<o.U_c_mean_RHE_V);
layered=area; layered.c=area.c*linspace(.3,1,num.N_c)';
layered.c(1)=0;
l=pemfc_potential_solve(b,w,layered,g,k,tr,c,num);
assert(l.cathode.q_A_m3(1)==0 && isnan(l.cathode.C_Pt_mol_m3(1)));
report.layered_diagnostics=l.diagnostics;
means=pemfc_potential_layer_mean(o.cathode.x_m,o.cathode.U_RHE_V,linspace(0,g.L_c_m,6));
report.layer_mean_error_V=mean(means)-o.U_c_mean_RHE_V;
assert(abs(report.layer_mean_error_V)<1e-10);
tr0=tr; tr0.rho_loc_ref_s_m=0;
fast=pemfc_potential_solve(b,w,area,g,k,tr0,c,num);
report.zero_local_resistance_voltage_V=fast.V_cell_V;
assert(max(abs(fast.cathode.C_hat_Pt_mol_m3-fast.cathode.C_g_mid_mol_m3))<1e-12);
assert(fast.U_c_mean_RHE_V>o.U_c_mean_RHE_V);
bad=b; bad.J_A_m2=1e7; caught=false;
try, pemfc_potential_solve(bad,w,area,g,k,tr,c,num);
catch e, caught=strcmp(e.identifier,'PEMFCPotential:GasBoundary'); end
assert(caught,'Infeasible supply must throw a gas boundary error.');
% Derivative checks exercise both source terms, not a duplicate solver.
errors=zeros(2,2);
for j=1:2
    sides='ac'; side=sides(j); u=[.08 .16 .22]'; C=[2 4 8]';
    if side=='c', u=[.84 .92 1.]'; end
    h=1e-6;
    [~,du,dc]=pemfc_potential_reaction(side,u,C,353.15,area.c,650,k,c);
    qp=pemfc_potential_reaction(side,u+h,C,353.15,area.c,650,k,c);
    qm=pemfc_potential_reaction(side,u-h,C,353.15,area.c,650,k,c);
    cp=pemfc_potential_reaction(side,u,C+h,353.15,area.c,650,k,c);
    cm=pemfc_potential_reaction(side,u,C-h,353.15,area.c,650,k,c);
    errors(j,:)=[max(abs((qp-qm)/(2*h)-du)./max(abs(du),1)), ...
        max(abs((cp-cm)/(2*h)-dc)./max(abs(dc),1))];
end
report.jacobian_relative_errors=errors;
assert(max(errors,[],'all')<1e-5);
report.passed=true;
disp(report);
end
