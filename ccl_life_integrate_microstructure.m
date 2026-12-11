function state = ccl_life_integrate_microstructure(state, V, dt, params)
%CCL_LIFE_INTEGRATE_MICROSTRUCTURE Advance d/theta with RK4.
% state: complete native life struct (d m, cPt mol/m3); dt scalar seconds;
% params: SI life parameters with prepared rate constants. V scalar means
% uniform layers. Returns updated d/theta with existing limiting/removal
% conventions; lifetime and diffusion advance in the outer step instead.

% V: N-by-1 V vs RHE, gas-to-membrane; broadcast only over size bins.
if isscalar(V), V=repmat(V,params.geometry.N,1); end
d0 = state.ccl.d;
theta0 = state.ccl.theta;
cPt = state.ccl.cPt;
active = state.ccl.active;
Num = state.ccl.Num;
rc = params.derived.rate_constants;

[k1d, k1t] = rhs_fast(d0, theta0, cPt, active, Num, V, dt, params, rc);
[k2d, k2t] = rhs_fast(d0 + 0.5 * dt * k1d, ...
    theta0 + 0.5 * dt * k1t, cPt, active, Num, V, dt, params, rc);
[k3d, k3t] = rhs_fast(d0 + 0.5 * dt * k2d, ...
    theta0 + 0.5 * dt * k2t, cPt, active, Num, V, dt, params, rc);
[k4d, k4t] = rhs_fast(d0 + dt * k3d, ...
    theta0 + dt * k3t, cPt, active, Num, V, dt, params, rc);

state.ccl.d = d0 + dt / 6 * (k1d + 2 * k2d + 2 * k3d + k4d);
state.ccl.theta = theta0 + dt / 6 * (k1t + 2 * k2t + 2 * k3t + k4t);

bad_d = active & ~isfinite(state.ccl.d);
state.ccl.d(bad_d) = params.psd.d_remove;
state.ccl.d(active & state.ccl.d < 0) = 0;
state.ccl.d(~active) = d0(~active);

state.ccl.theta = min(max(state.ccl.theta, 0), 2);
state.ccl.theta(~active) = 0;
end

function [dd_dt, dtheta_dt] = rhs_fast( ...
    d, theta, cPt, active, Num, V, dt, params, rc)
active_eval = active & isfinite(d) & d > params.psd.d_remove;
d_eval = max(d, params.psd.d_remove);
theta_eval = min(max(theta, 0), 2);

[r_net_Pt, r_net_oxide] = ccl_life_rates_fast( ...
    d_eval, theta_eval, cPt, active_eval, V, rc);
d_safe = max(d_eval, params.psd.d_remove);

dd_dt = -r_net_Pt .* params.pt.Omega;
dd_dt = limit_deposition_rate(dd_dt, d_safe, cPt, active_eval, Num, ...
    dt, params);
dtheta_dt = r_net_oxide ./ params.pt.Gamma ...
    - 2 .* theta_eval ./ d_safe .* dd_dt;

dd_dt(~active_eval) = 0;
dtheta_dt(~active_eval) = 0;
end

function dd_dt = limit_deposition_rate(dd_dt, d_safe, cPt, active, Num, ...
    dt, params)
active_num = Num;
active_num(~active) = 0;
solid_mol_rate = active_num .* (pi .* d_safe.^2 ./ 4) ...
    .* dd_dt ./ params.pt.Omega;
solid_mol_rate(~active) = 0;

deposition_rate = max(solid_mol_rate, 0);
requested_rate_by_layer = sum(deposition_rate, 2);
available_rate_by_layer = max(cPt(:), 0) ...
    .* params.transport.epsilon .* params.geometry.volume_layer ./ dt;

for i = 1:params.geometry.N
    requested = requested_rate_by_layer(i);
    available = available_rate_by_layer(i);
    if requested <= available || requested <= 0
        continue;
    end

    scale = max(available, 0) / requested;
    grow_mask = deposition_rate(i, :) > 0;
    dd_dt(i, grow_mask) = dd_dt(i, grow_mask) .* scale;
end
end
