function [out,diagnostics] = pemfc_stage1_legacy_thermal(in,p)
%PEMFC_STAGE1_LEGACY_THERMAL One original algebraic whole-stack Output_T scan.
% in: j_A_m2 scalar, V_for_heat_V N-by-1, air/hyd P_pre_abs_Pa,
% m_dot_entry_kg_s and m_dot_in_manifold_kg_s N-by-1, coolant branch/manifold
% kg/s N+1-by-1, coolant rho_kg_m3/mu_Pa_s; system inlet temperatures K;
% P_sat_legacy_Pa from the predictor exchange. p: shared geometry SI.
% out: T_rep_K N-by-1 and manifold temperatures N+1-by-1, K.
% No time integration or thermal convergence test; original errors propagate.
pemfc_stage1_legacy_geometry(p);
global i_current P_sat_in P_inlet_air P_inlet_hyd coolant_dens coolant_visc
i_current = in.j_A_m2; P_sat_in = in.P_sat_legacy_Pa;
P_inlet_air = in.air.P_pre_abs_Pa; P_inlet_hyd = in.hyd.P_pre_abs_Pa;
coolant_dens = in.coolant.properties.rho_kg_m3;
coolant_visc = in.coolant.properties.mu_Pa_s;
Ta = ones(p.n+1,1)*in.T_air_in_K;
Th = ones(p.n+1,1)*in.T_hyd_in_K;
Tc = ones(p.n+1,1)*in.T_coolant_in_K;
T = zeros(p.n,1);
for i = 1:p.n
    v = Output_T(i,in.coolant.m_dot_branch_kg_s(i), ...
        in.coolant.m_dot_branch_kg_s(i+1),in.air.m_dot_entry_kg_s(i), ...
        in.hyd.m_dot_entry_kg_s(i),in.coolant.m_dot_manifold_kg_s(i+1), ...
        in.air.m_dot_in_manifold_kg_s(i),in.hyd.m_dot_in_manifold_kg_s(i), ...
        Tc(i),Ta(i),Th(i),in.V_for_heat_V(i));
    T(i) = v(1); dT = v(6:8);
    Tc(i+1) = Tc(i)+dT(1); Th(i+1) = Th(i)+dT(2); Ta(i+1) = Ta(i)+dT(3);
end
out = struct('T_rep_K',T,'T_mean_K',mean(T), ...
    'T_inlet_manifold_air_K',Ta,'T_inlet_manifold_hyd_K',Th, ...
    'T_inlet_manifold_coolant_K',Tc);
diagnostics = struct('completed',true,'convergence_status','not_applicable_algebraic', ...
    'temperature_is_dynamic_state',false);
end
