function [diagnostics,targets] = pemfc_stage1_check_boundary(b,p,numerics,is_initial)
%PEMFC_STAGE1_CHECK_BOUNDARY Preserve original anode/mixed-target checks.
% Inputs: SI boundary, n/area, flow boundary modes, initial logical.
% Outputs: original diagnostic and target wet gas mass flows kg/s.
% Same old identifiers/messages and hard failure policy; no new thresholds.
if is_initial, label = 'initialization'; else, label = sprintf('step t=%.6g s',b.t_s); end
diagnostics = validate_transient_anode_boundary(b.hyd.P_in_abs_Pa, ...
    b.hyd.RH_in,b.hyd.T_in_K,label);
for side = {'air','hyd'}
    s = side{1}; name = s;
    if strcmp(s,'hyd'), name = 'hydrogen'; end
    composition=[];
    if isfield(b.(s),'composition'), composition=b.(s).composition; end
    [targets.(s),check] = compute_target_inlet_mass_flow(name,b.j_A_m2, ...
        b.(s).P_in_abs_Pa,b.(s).T_in_K,b.(s).RH_in,b.(s).stoich_target,p.n,p.A_act,composition);
    if strcmp(numerics.([s '_boundary_mode']),'mixed') && ~check.feasible
        if is_initial
            error('PemfcTransientV1:UnrealizableMixedBoundary', ...
                '[%s initialization] Cannot construct the requested inlet mass flow: %s.',name,check.status);
        else
            error('PemfcTransientV1:UnrealizableMixedBoundary', ...
                '[%s t=%.6g s] Cannot construct the requested inlet mass flow: %s.',name,b.t_s,check.status);
        end
    end
end
end
