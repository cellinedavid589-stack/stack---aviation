function params = ccl_life_default_params(overrides)
%CCL_LIFE_DEFAULT_PARAMS Fast-clean defaults for the standalone CCL life model.

if nargin < 1
    overrides = struct();
end

params = struct();

params.constants.F = 96485.33212;
params.constants.R = 8.314;

params.geometry.N = 10;
params.geometry.M = 100;
params.geometry.L = 10e-6;
params.geometry.A = 50e-4;

params.psd.d_min = 1.5e-9;
params.psd.d_max = 4.5e-9;
params.psd.d_remove = 1e-9;
params.psd.mu = 2.8e-9;
params.psd.sigma2 = 0.27;

params.initial.pt_loading_mg_cm2 = 0.4;
params.initial.rho_Pt = 21090;
params.initial.theta0 = 0;
params.initial.cPt0 = 0;

params.kinetics.T = 353.15;
params.kinetics.RH = 1.0;
params.kinetics.pH = 0;
params.kinetics.v1_oxide = 4.0e4;
params.kinetics.v2_oxide = 4.5e-2;
params.kinetics.H2_fit = 1.8e4;
params.kinetics.lambda_oxide = 3e4;
params.kinetics.n_2 = 2;
params.kinetics.beta_oxide = 0.5;
params.kinetics.U_fit = 0.98;
params.kinetics.omega = 1.0e5;
params.kinetics.v1_dissolution = 1e4;
params.kinetics.v2_dissolution = 6e6;
params.kinetics.H1_fit_100 = 4.5e4;
params.kinetics.beta_dissolution = 0.5;
params.kinetics.n_1 = 2;
params.kinetics.U_eq = 1.188;

params.pt.Gamma = 2.2e-5;
params.pt.Omega = 9.26e-6;
params.pt.gamma_Pt = 2.37;
params.pt.cPt_ref = 1000;
params.pt.gamma_PtO = 1.0;
params.pt.Omega_PtO = 14.97e-6;
params.pt.active_surface_fraction = 0.70;

params.transport.epsilon = 0.20;
params.transport.D_Pt_water = 1e-9;
params.transport.chi_H2O = 0.4;

params.boundary.K_O2 = 1.6e-14;
params.boundary.K_H2 = 3.3e-14;
params.boundary.pO2 = 21.5e3;
params.boundary.pH2 = 102.6e3;
params.boundary.delta_M = 1.8e-5;
params.boundary.mode = 'H2N2';

params.numerics.dt = 1.0;
params.numerics.substeps = 100;
params.numerics.theta_eps = 1e-9;
params.numerics.cPt_floor = 0;

params.output.print_progress = true;
params.output.print_run_messages = true;
params.output.progress_every_cycles = 1;
params.output.ui_update_every_steps = 1;
params.output.ui_update_every_substeps = 100;
params.output.write_remove_events = true;
params.output.write_layer_metrics = true;
params.output.write_cohort_snapshots = true;
params.output.write_cycle_timing_breakdown = true;
params.output.cohort_snapshot_every_cycles = 1000;

params.debug.enable_timing = true;

params.aviation.n_missions = 40;
params.aviation.expected_duration_s = 1200;
params.aviation.expected_sample_dt_s = 1.0;
params.aviation.checkpoint_every_missions = 1;
params.aviation.max_missions_this_call = Inf;
params.aviation.snapshot_missions = [0, 1, 5, 10, 20, 30, 40];
params.aviation.representative_cell_id = 175;
params.aviation.repeat_mode = 'direct_end_to_start_concatenation';
params.aviation.active = false;

params.ast.V_low = 0.6;
params.ast.V_high = 1.0;
params.ast.scan_rate = 0.02;
params.ast.n_cycles = 10;

params = merge_structs(params, overrides);
params = finalize_params(params);
end

function params = finalize_params(params)
params.boundary.mode = ccl_life_normalize_boundary_mode(params.boundary.mode);

params.kinetics.n_dissolution = params.kinetics.n_1;
params.kinetics.n_oxide = params.kinetics.n_2;

params.geometry.dx = params.geometry.L / params.geometry.N;
params.geometry.volume_layer = params.geometry.L * params.geometry.A ...
    / params.geometry.N;

params.initial.pt_loading_kg_m2 = params.initial.pt_loading_mg_cm2 * 0.01;

if isfield(params.psd, 'sigma2_nm2')
    params.psd.sigma2 = params.psd.sigma2_nm2;
else
    params.psd.sigma2_nm2 = params.psd.sigma2;
end
params.psd.sigma = sqrt(params.psd.sigma2) * 1e-9;
params.psd.d_edges = linspace(params.psd.d_min, params.psd.d_max, ...
    params.geometry.M + 1);
params.psd.d_centers = 0.5 * (params.psd.d_edges(1:end - 1) ...
    + params.psd.d_edges(2:end));
params.psd.d_widths = diff(params.psd.d_edges);
params.psd.p_bins = truncated_normal_bins(params.psd.d_edges, ...
    params.psd.mu, params.psd.sigma);

params.transport.D_Pt_eff = params.transport.D_Pt_water ...
    * params.transport.chi_H2O;

denom = params.boundary.K_H2 * params.boundary.pH2 ...
    + 2 * params.boundary.K_O2 * params.boundary.pO2;
params.boundary.delta_Pt = 2 * params.boundary.K_O2 ...
    * params.boundary.pO2 * params.boundary.delta_M / denom;

params.ast.t_half = (params.ast.V_high - params.ast.V_low) ...
    / params.ast.scan_rate;
params.ast.t_period = 2 * params.ast.t_half;
params.ast.t_end = params.ast.n_cycles * params.ast.t_period;

dt_solver = params.numerics.dt / params.numerics.substeps;
if ~(isfinite(dt_solver) && dt_solver > 0)
    error('ccl_life_default_params:invalidCptSolverDt', ...
        'Pt2+ solver dt must be finite and positive.');
end
params.transport.cPt_solver_dt = dt_solver;
params.transport.cPt_solver = ccl_life_prepare_cpt_solver(params, dt_solver);
params.derived.rate_constants = ccl_life_prepare_rate_constants( ...
    params, params.kinetics.T, params.kinetics.RH);
end

function p = truncated_normal_bins(edges, mu, sigma)
z = (edges - mu) ./ (sqrt(2) * sigma);
cdf_values = 0.5 * (1 + erf(z));
p = diff(cdf_values);
p = p / sum(p);
end

function out = merge_structs(base, override)
out = base;
if isempty(override)
    return;
end

names = fieldnames(override);
for i = 1:numel(names)
    name = names{i};
    if isstruct(override.(name)) && isfield(out, name) && isstruct(out.(name))
        out.(name) = merge_structs(out.(name), override.(name));
    else
        out.(name) = override.(name);
    end
end
end
