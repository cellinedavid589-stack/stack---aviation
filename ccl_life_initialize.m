function state = ccl_life_initialize(params)
%CCL_LIFE_INITIALIZE Initialize PSD, particle counts, theta, and Pt2+ field.
% params: ccl_life_default_params SI struct, N layers and M size bins.
% state.ccl: d (m), Num, theta and active N x M; cPt N x 1 (mol/m3).
% Native layer order is gas-to-membrane; state.t is lifetime (s).
% state.initial retains total/layer GSA (m2) for all subsequent restarts.

N = params.geometry.N;
M = params.geometry.M;

d_centers = params.psd.d_centers(:).';
p_bins = params.psd.p_bins(:).';
v_particle = ccl_life_particle_volume(d_centers);

V_pt_layer = params.initial.pt_loading_kg_m2 * params.geometry.A ...
    / (N * params.initial.rho_Pt);
mean_particle_volume = sum(p_bins .* v_particle);
num_total_layer = V_pt_layer / mean_particle_volume;
num_layer = p_bins * num_total_layer;

state = struct();
state.t = 0;
state.ccl.d = repmat(d_centers, N, 1);
state.ccl.Num = repmat(num_layer, N, 1);
state.ccl.theta = ones(N, M) * params.initial.theta0;
state.ccl.cPt = ones(N, 1) * params.initial.cPt0;
state.ccl.active = true(N, M);

state.initial.d0 = state.ccl.d;
state.initial.Num0 = state.ccl.Num;
state.initial.theta0 = state.ccl.theta;
state.initial.cPt0 = state.ccl.cPt;
[state.initial.gsa0,state.initial.gsa0_layers] = ...
    ccl_life_gsa(state.ccl.d, state.ccl.Num, state.ccl.active);
state.initial.pt_mol0 = ccl_life_pt_moles(state.ccl.d, state.ccl.Num, ...
    state.ccl.active, params);
state.initial.pt_volume0 = state.initial.pt_mol0 * params.pt.Omega;
state.initial.pt_volume_expected = params.initial.pt_loading_kg_m2 ...
    * params.geometry.A / params.initial.rho_Pt;
end
