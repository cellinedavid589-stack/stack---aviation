function [r_net_Pt, r_net_oxide] = ccl_life_rates_fast( ...
    d, theta, cPt, active, V, rc)
%CCL_LIFE_RATES_FAST Compute Pt dissolution and oxide formation rates.
% d/theta/active: N x M, diameter m, coverage dimensionless, mask logical.
% cPt: N x 1 mol/m3; V: N x 1 V vs RHE, gas-to-membrane order;
% rc: precomputed constants at fixed T/RH. Outputs N x M mol/(m2 s).
% V broadcasts only over size bins; invalid voltage shape/values throw.

validateattributes(V,{'numeric'},{'real','finite','column','numel',size(d,1)});
d_safe = max(d, 1e-12);
theta_safe = min(max(theta, rc.theta_eps), rc.theta_upper);
U_oxide = rc.U_fit + rc.oxide_curvature_voltage_coeff ./ d_safe;

curvature = rc.curvature_coeff .* rc.gamma_Pt ./ d_safe;
diss_arg = rc.U_eq - curvature - V;

theta_open = max(0, 1 - min(1, theta_safe));
r_net_Pt = rc.dissolution_prefactor .* theta_open ...
    .* (exp(rc.dissolution_forward_coeff .* diss_arg) ...
    - rc.dissolution_reverse_scale .* cPt(:) ...
    .* exp(rc.dissolution_reverse_coeff .* diss_arg));

oxide_arg = U_oxide + rc.omega_over_n_oxide_F .* theta_safe - V;
r_net_oxide = rc.oxide_prefactor ...
    .* exp(-rc.oxide_lambda_over_RT .* theta_safe) ...
    .* ((1 - theta_safe ./ 2) ...
    .* exp(rc.oxide_forward_coeff .* oxide_arg) ...
    - rc.oxide_reverse_scale ...
    .* exp(rc.oxide_reverse_coeff .* oxide_arg));

r_net_Pt(~active) = 0;
r_net_oxide(~active) = 0;
end
