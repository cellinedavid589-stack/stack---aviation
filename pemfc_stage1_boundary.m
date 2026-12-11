function b = pemfc_stage1_boundary(task,t_s)
%PEMFC_STAGE1_BOUNDARY Evaluate explicit SI boundary snapshots at time t_s.
% task: profiles from pemfc_stage1_task; t_s: scalar s. b: scalar struct
% with j in A/m2, absolute P in Pa, T in K, coolant volume flow in m3/s.
% Target gas mass flow is intentionally computed by the flow module.
b.t_s = t_s;
b.j_A_m2 = task.j_A_m2_fn(t_s);
for side = {'air','hyd'}
    name = side{1}; p = task.(name);
    b.(name) = struct('P_in_abs_Pa',p.P_in_abs_Pa_fn(t_s), ...
        'RH_in',p.RH_in_fn(t_s),'stoich_target',p.stoich_target_fn(t_s), ...
        'T_in_K',p.T_in_K);
end
b.coolant = struct('volume_flow_m3_s',task.coolant.volume_flow_m3_s_fn(t_s), ...
    'T_in_K',task.coolant.T_in_K);
end
