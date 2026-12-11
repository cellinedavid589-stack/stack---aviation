function rc = ccl_life_prepare_rate_constants(params, T, RH)
%CCL_LIFE_PREPARE_RATE_CONSTANTS Cache scalar factors for rate evaluation.

F = params.constants.F;
R = params.constants.R;
RT = R * T;
Gamma = params.pt.Gamma;

rc.T = T;
rc.RH = RH;
rc.F = F;
rc.R = R;
rc.RT = RT;
rc.Gamma = Gamma;
rc.theta_eps = params.numerics.theta_eps;
rc.theta_upper = 2 - params.numerics.theta_eps;

rc.gamma_Pt = params.pt.gamma_Pt;
rc.gamma_theta_scale = Gamma * RT;
rc.oxide_log_ratio = log(params.kinetics.v2_oxide / params.kinetics.v1_oxide);
rc.acid_log = -2 * params.kinetics.pH * log(10);
rc.n_oxide_F_over_RT = params.kinetics.n_2 * F / RT;
rc.U_fit = params.kinetics.U_fit;
rc.oxide_curvature_voltage_coeff = ...
    (params.pt.gamma_PtO * params.pt.Omega_PtO ...
    - params.pt.gamma_Pt * params.pt.Omega) / F;
rc.omega_over_2RT = params.kinetics.omega / (2 * RT);

rc.curvature_coeff = 4 * params.pt.Omega ...
    / (params.kinetics.n_1 * F);
rc.U_eq = params.kinetics.U_eq;
H1_fit = params.kinetics.H1_fit_100 * (0.3 * (1 - RH) + 1);
rc.dissolution_prefactor = params.kinetics.v1_dissolution * Gamma ...
    * exp(-H1_fit / RT);
rc.dissolution_forward_coeff = -params.kinetics.n_1 * F ...
    * (1 - params.kinetics.beta_dissolution) / RT;
rc.dissolution_reverse_coeff = params.kinetics.n_1 * F ...
    * params.kinetics.beta_dissolution / RT;
rc.dissolution_reverse_scale = ...
    (params.kinetics.v2_dissolution / params.kinetics.v1_dissolution) ...
    / params.pt.cPt_ref;

rc.omega_over_n_oxide_F = params.kinetics.omega ...
    / (params.kinetics.n_2 * F);
rc.oxide_prefactor = params.kinetics.v1_oxide * Gamma ...
    * exp(-params.kinetics.H2_fit / RT);
rc.oxide_lambda_over_RT = params.kinetics.lambda_oxide / RT;
rc.oxide_forward_coeff = -params.kinetics.n_2 * F ...
    * (1 - params.kinetics.beta_oxide) / RT;
rc.oxide_reverse_coeff = params.kinetics.n_2 * F ...
    * params.kinetics.beta_oxide / RT;
rc.oxide_reverse_scale = (params.kinetics.v2_oxide ...
    / params.kinetics.v1_oxide) * 10^(-2 * params.kinetics.pH);
end
