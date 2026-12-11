function p = thermal_shared_parameters(n,A_act_m2)
%THERMAL_SHARED_PARAMETERS Explicit shared-board mean3 parameters in SI.
% n: positive integer cells; A_act_m2: scalar system active area, m2.
% Returns prototype provenance, local rate/flux/reconstruction maps and
% whole-stack capacities (J/K). No dynamics, globals or I/O. An incompatible
% area or asymmetric prototype board requires an explicit design decision.
validateattributes(n,{'double'},{'scalar','integer','positive','finite'});
base = thermal_ref_parameters();
if nargin<2, A_act_m2 = base.area_m2; end
if A_act_m2 ~= base.area_m2
    error('SharedMean3:Area','System and thermal prototype active areas differ.');
end
[~,cfg] = thermal4_experiments();
local = thermal4_build(base,cfg.cells,'mean3');
if local.C_energy_J_K(1) ~= local.C_energy_J_K(3) ...
        || base.coolant.h_W_m2K(1) ~= base.coolant.h_W_m2K(2) ...
        || base.coolant.area_m2(1) ~= base.coolant.area_m2(2)
    error('SharedMean3:Asymmetry','Shared-board parameters require an explicit physical mapping.');
end
p.n = n; p.n_state = 2*n+1; p.Tref_K = local.Tref_K;
p.A_act_m2 = A_act_m2; p.prototype = base; p.reconstruction_cells = cfg.cells;
p.source = 'thermal_ref_parameters + thermal4_build mean3; CCL total source once';
p.local.rate_T_s_inv = local.A(2,:);
p.local.rate_Q_K_J = local.B(2,5);
p.local.flux_T_W_K = local.O(5:6,:);
p.local.flux_Q = local.P(5:6,5);
p.local.ccl_T = local.O(2,:); p.local.ccl_Q_K_W = local.P(2,5);
p.C_M_J_K = local.C_energy_J_K(2);
p.C_B_J_K = local.C_energy_J_K(1);
p.C_J_K = zeros(p.n_state,1);
p.C_J_K(1:2:end) = p.C_B_J_K; p.C_J_K(2:2:end) = p.C_M_J_K;
p.cell_attributed_C_J_K = repmat(p.C_M_J_K+p.C_B_J_K,n,1);
p.cell_attributed_C_J_K([1 n]) = p.cell_attributed_C_J_K([1 n])+p.C_B_J_K/2;
if n==1, p.cell_attributed_C_J_K = p.C_M_J_K+2*p.C_B_J_K; end
p.h_W_m2K = base.coolant.h_W_m2K(1);
p.coolant_area_m2 = base.coolant.area_m2(1);
p.reconstruction_checks = struct('mean_R',local.mean_constraint_R_error, ...
    'mean_D',local.mean_constraint_D_error,'energy_R',local.energy_map_R_error, ...
    'energy_D',local.energy_map_D_error);
end
