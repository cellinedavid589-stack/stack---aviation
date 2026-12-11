function report = test_single_stack_flow()
%TEST_SINGLE_STACK_FLOW Independent numerical/algebra checks for doc22.
% No inputs; report contains frozen-Jacobian finite-difference errors and
% 350-cell steady flow conservation/pressure diagnostics (SI). No saving.
% Throws on a programming consistency failure; no physical acceptance limit.
root=fileparts(mfilename('fullpath'));
addpath(root,fullfile(root,'thermal_shared_mean3'), ...
    fullfile(root,'thermal_reference_stage3'),fullfile(root,'thermal_reduction_stage4'));
rng(5); N=8; u=flipud(cumsum(.1+rand(N,1)));
report.jacobian_relative_errors=zeros(3,1);
for test=1:3
    rho=[2.5 .2 1050]; reaction=[.2 .4 0];
    args={rho(test),18,1.2,reaction(test),rand(N,1),rand(N,1), ...
        rand(N,1),rand(N,1),rand(N,1)*10,rand(N,1)*30};
    [~,J]=single_stack_flow_loop(u,args{:}); Jfd=zeros(N-1,N);
    for k=1:N
        du=zeros(N,1); du(k)=1e-5;
        Jfd(:,k)=(single_stack_flow_loop(u+du,args{:}) ...
            -single_stack_flow_loop(u-du,args{:}))/(2*du(k));
    end
    report.jacobian_relative_errors(test)=norm(full(J)-Jfd,inf)/norm(full(J),inf);
    assert(report.jacobian_relative_errors(test)<1e-7,'Frozen Jacobian differs from residual.');
end
[~,o]=pemfc_stage1_short_case();
o.flow_topology='single_stack'; o.thermal_model='shared_mean3'; o.inlet_mode='unified_composition';
[p,num]=pemfc_stage1_parameters(o);
assert(isequal(p.flow.height_ca,[.4 20 25]*1e-3));
assert(isequal(p.flow.height_an,[.4 25 20]*1e-3));
assert(isequal(p.flow.height_co,[.3 17.5 20]*1e-3));
b=struct('t_s',0,'j_A_m2',1e4, ...
    'air',struct('P_in_abs_Pa',250e3,'T_in_K',348.15,'RH_in',1,'stoich_target',1.6), ...
    'hyd',struct('P_in_abs_Pa',270e3,'T_in_K',348.15,'RH_in',1,'stoich_target',1.6), ...
    'coolant',struct('T_in_K',348.15,'volume_flow_m3_s',450/60000));
b=pemfc_stage1_inlet_boundary(b,p.shared);
ref=struct('T_mean_K',353.15,'P_sat_Pa',pemfc_stage1_saturation_pressure(353.15));
for side={'air','hyd'}
    s=side{1};
    [state,context,out]=pemfc_stage1_legacy_gas_initialize(s,b,ref,p.flow,num.flow);
    net=context.net; m=out.mapping;
    assert(nnz(net.N_reduced-net.A_reduced)==0,'Mirror continuity term remains.');
    if strcmp(s,'air'), consumption=context.init.q_o2; else, consumption=context.init.q_h2; end
    sink=consumption*net.reaction_sink_selector;
    mass_residual=net.N_reduced*state.m_dot_edge_kg_s-sink;
    [target,d]=wet_inlet_target(b.(s).composition,b.j_A_m2,1.6,p.shared.n,p.shared.A_act);
    assert(d.network_cell_multiplier==1);
    assert(abs(m.Q_inlet(1)-target)<1e-10);
    assert(max(abs(mass_residual))<1e-10,'Steady mass conservation failed.');
    report.(s)=struct('inlet_kg_s',m.Q_inlet(1),'branch_sum_kg_s',sum(m.Q_entry), ...
        'outlet_kg_s',m.Q_outlet(1),'mass_residual_kg_s',max(abs(mass_residual)), ...
        'solver_converged',out.solver.converged,'loop_residual_Pa',out.solver.final_residual, ...
        'mapped_edge_residual',context.init.edge_pressure_residual, ...
        'outlet_pressure_Pa',out.boundary.outlet_pressure_Pa);
end
[co,cache]=pemfc_stage1_legacy_coolant(b.coolant,p.flow,true,[],0,0);
balance=sum(co.m_dot_branch_kg_s)-co.volume_flow_m3_s*co.properties.rho_kg_m3;
assert(abs(balance)<1e-10,'Coolant inlet does not equal branch sum.');
[co_reused,~]=pemfc_stage1_legacy_coolant(b.coolant,p.flow,true,cache,1,1);
assert(co_reused.info.reused);
report.coolant=struct('inlet_L_min',co.volume_flow_m3_s*60000, ...
    'branch_sum_L_min',sum(co.m_dot_branch_kg_s)/co.properties.rho_kg_m3*60000, ...
    'mass_residual_kg_s',balance,'pressure_drop_Pa',co.delta_p_Pa, ...
    'loop_residual_Pa',co.info.final_residual,'cache_reused',co_reused.info.reused);
report.geometry=p.flow;
end
