function [phi, dphi_dQ, aux] = compute_edge_dP_step3(Q_edges, net, q_o2, q_h2o)
%COMPUTE_EDGE_DP_STEP3 Pressure-flow laws for the split-CV air network.
%
% Step 3 separates channel variables into pre/post reaction states. The
% simple first version keeps rho_pre/rho_post and mu_pre/mu_post equal to
% the current global mixture values unless net fields override them. The
% rx_l length split is still an approximation because rx_l is inherited
% from the whole-channel empirical pressure-drop fit.

global n Mix_dens Mix_visc nc Ax

if nargin < 3 || isempty(q_o2)
    q_o2 = 0;
end
if nargin < 4 || isempty(q_h2o)
    q_h2o = 0;
end

single_stack = isfield(net,'single_stack') && net.single_stack;
share = 2-double(single_stack);
nc = net.nc;
Ax = net.Ax;

Q_edges = Q_edges(:);
rho_global = max(abs(Mix_dens), eps);
mu_global = max(abs(Mix_visc), eps);
rho_pre = get_net_vector(net, 'rho_pre', n, rho_global);
rho_post = get_net_vector(net, 'rho_post', n, rho_global);
mu_pre = get_net_vector(net, 'mu_pre', n, mu_global);
mu_post = get_net_vector(net, 'mu_post', n, mu_global);

M_in = net.M_in;
M_out = net.M_out;
Le = net.Le;
ratio_S_xin_local = M_in / (net.nc * net.Ax);  % 局部阻力面积比按空气侧 net 几何显式传入
ratio_S_xout_local = M_out / (net.nc * net.Ax);

width_x = net.width_x;
height_x = net.height_x;
width_in = net.width_in;
height_in = net.height_in;
width_out = net.width_out;
height_out = net.height_out;

DH_x = 2 * Ax / (width_x + height_x);
DH_in = 2 * M_in / (width_in + height_in);
DH_out = 2 * M_out / (width_out + height_out);

Q_in = Q_edges(1:n);
Q_entry = Q_edges(n+1:2*n);
Q_mid = Q_edges(2*n+1:3*n);
Q_exit = Q_edges(3*n+1:4*n);
Q_out = Q_edges(4*n+1:5*n);
Q_mid_post = Q_mid - q_o2;

rho_A_pre = rho_pre * (nc * Ax);
rho_A_post = rho_post * (nc * Ax);

u_in = Q_in ./ (rho_global * M_in);
u_entry_pre = Q_entry ./ rho_A_pre;
u_mid_pre = Q_mid ./ rho_A_pre;
u_mid_post = Q_mid_post ./ rho_A_post;
u_exit_post = Q_exit ./ rho_A_post;
u_out = Q_out ./ (rho_global * M_out);

Re_entry = max(abs(u_entry_pre) .* rho_pre * DH_x ./ mu_pre, 1e-9);
Re_mid_pre = max(abs(u_mid_pre) .* rho_pre * DH_x ./ mu_pre, 1e-9);
Re_mid_post = max(abs(u_mid_post) .* rho_post * DH_x ./ mu_post, 1e-9);
Re_exit = max(abs(u_exit_post) .* rho_post * DH_x ./ mu_post, 1e-9);
Re_in = max(abs(u_in) * rho_global * DH_in / mu_global, 1e-9);
Re_out = max(abs(u_out) * rho_global * DH_out / mu_global, 1e-9);

f_entry = zeros(n, 1);
f_mid_pre = zeros(n, 1);
f_mid_post = zeros(n, 1);
f_exit = zeros(n, 1);
f_f_in = zeros(n, 1);
f_f_out = zeros(n, 1);
aspect_x = width_x / height_x;
for i = 1:n
    f_entry(i) = calculate_friction_co(Re_entry(i)) * calculate_friction_xiu(Re_entry(i), aspect_x);
    f_mid_pre(i) = calculate_friction_co(Re_mid_pre(i)) * calculate_friction_xiu(Re_mid_pre(i), aspect_x);
    f_mid_post(i) = calculate_friction_co(Re_mid_post(i)) * calculate_friction_xiu(Re_mid_post(i), aspect_x);
    f_exit(i) = calculate_friction_co(Re_exit(i)) * calculate_friction_xiu(Re_exit(i), aspect_x);
    f_f_in(i) = calculate_friction_co(Re_in(i)) * calculate_friction_xiu(Re_in(i), width_in / height_in);
    f_f_out(i) = calculate_friction_co(Re_out(i)) * calculate_friction_xiu(Re_out(i), width_out / height_out);
end

rib_x = width_x + 0.2e-3;
[rx_f_entry, rx_l_entry] = channel_loss_coefficients( ...
    u_entry_pre, f_entry, Re_entry, rho_pre, q_h2o, rib_x, width_x, DH_x);
[rx_f_mid_pre, rx_l_mid_pre] = channel_loss_coefficients( ...
    u_mid_pre, f_mid_pre, Re_mid_pre, rho_pre, q_h2o, rib_x, width_x, DH_x);
[rx_f_mid_post, rx_l_mid_post] = channel_loss_coefficients( ...
    u_mid_post, f_mid_post, Re_mid_post, rho_post, q_h2o, rib_x, width_x, DH_x);
[rx_f_exit, rx_l_exit] = channel_loss_coefficients( ...
    u_exit_post, f_exit, Re_exit, rho_post, q_h2o, rib_x, width_x, DH_x);

rmf_in = f_f_in * Le / DH_in;
rmf_out = f_f_out * Le / DH_out;
rml_in = zeros(n, 1);
rml_out = zeros(n, 1);
rx_in = zeros(n, 1);
rx_out = zeros(n, 1);

for i = 1:n-1
    x_in = safe_ratio(Q_in(i+1), Q_in(i), 1.0);
    x_out = safe_ratio(Q_out(i+1), Q_out(i), 1.0);

    rml_in(i+1) = share * abs(calculate_R_s_in(x_in));
    rml_out(i+1) = abs(calculate_R_s_out(x_out, ratio_S_xout_local));

    if abs(u_entry_pre(i)) > 1e-12
        rx_in(i) = abs(calculate_R_c_in(x_in, ratio_S_xin_local)) * (u_in(i) / u_entry_pre(i))^2;
    end
    if abs(u_exit_post(i)) > 1e-12
        rx_out(i) = abs(calculate_R_c_out(x_out, ratio_S_xout_local)) * (u_out(i) / u_exit_post(i))^2;
    end
end

rml_in(1) = 0;
rml_out(1) = 0;
rml_in(n) = share * abs(calculate_R_s_in(0));
rml_out(n) = abs(calculate_R_s_out(0, ratio_S_xout_local));
if abs(u_entry_pre(n)) > 1e-12
    rx_in(n) = abs(calculate_R_c_in(0, ratio_S_xin_local)) * (u_in(n) / u_entry_pre(n))^2;
end
if abs(u_exit_post(n)) > 1e-12
    rx_out(n) = abs(calculate_R_c_out(0, ratio_S_xout_local)) * (u_out(n) / u_exit_post(n))^2;
end

phi = zeros(5*n, 1);
dphi_dQ = zeros(5*n, 1);

K_in = rml_in + rmf_in;
K_out = rml_out + rmf_out;

phi(1:n) = K_in .* signed_square(Q_in) ./ (2 * rho_global * M_in^2);
dphi_dQ(1:n) = K_in .* abs(Q_in) ./ (rho_global * M_in^2);

idx_entry = n + (1:n);
phi(idx_entry) = 0.25 * rx_f_entry .* u_entry_pre ...
    + 0.25 * rx_l_entry .* signed_square(u_entry_pre) ...
    + 0.5 * rho_pre .* rx_in .* signed_square(u_entry_pre);
dphi_dQ(idx_entry) = (0.25 * rx_f_entry ...
    + 0.5 * rx_l_entry .* abs(u_entry_pre) ...
    + rho_pre .* rx_in .* abs(u_entry_pre)) ./ rho_A_pre;

idx_mid = 2*n + (1:n);
phi_mid_loss = 0.25 * rx_f_mid_pre .* u_mid_pre ...
    + 0.25 * rx_l_mid_pre .* signed_square(u_mid_pre) ...
    + 0.25 * rx_f_mid_post .* u_mid_post ...
    + 0.25 * rx_l_mid_post .* signed_square(u_mid_post);
delta_P_mom = 0.5 * rho_post .* u_mid_post.^2 ...
    - 0.5 * rho_pre .* u_mid_pre.^2;
phi(idx_mid) = phi_mid_loss + delta_P_mom;
% Freeze the momentum term as an affine pressure correction; only the
% positive dissipative loss contributes to the Picard admittance slope.
dphi_dQ(idx_mid) = (0.25 * rx_f_mid_pre ...
    + 0.5 * rx_l_mid_pre .* abs(u_mid_pre)) ./ rho_A_pre ...
    + (0.25 * rx_f_mid_post ...
    + 0.5 * rx_l_mid_post .* abs(u_mid_post)) ./ rho_A_post;

idx_exit = 3*n + (1:n);
phi(idx_exit) = 0.25 * rx_f_exit .* u_exit_post ...
    + 0.25 * rx_l_exit .* signed_square(u_exit_post) ...
    + 0.5 * rho_post .* rx_out .* signed_square(u_exit_post);
dphi_dQ(idx_exit) = (0.25 * rx_f_exit ...
    + 0.5 * rx_l_exit .* abs(u_exit_post) ...
    + rho_post .* rx_out .* abs(u_exit_post)) ./ rho_A_post;

idx_out = 4*n + (1:n);
phi(idx_out) = K_out .* signed_square(Q_out) ./ (2 * rho_global * M_out^2);
dphi_dQ(idx_out) = K_out .* abs(Q_out) ./ (rho_global * M_out^2);

dphi_dQ = max(abs(dphi_dQ), 1e-12);

aux.Q_in = Q_in;
aux.Q_entry = Q_entry;
aux.Q_mid = Q_mid;
aux.Q_mid_post = Q_mid_post;
aux.Q_exit = Q_exit;
aux.Q_out = Q_out;
aux.u_in = u_in;
aux.u_entry_pre = u_entry_pre;
aux.u_mid_pre = u_mid_pre;
aux.u_mid_post = u_mid_post;
aux.u_exit_post = u_exit_post;
aux.u_out = u_out;
aux.delta_P_mom = delta_P_mom;
aux.phi_mid_loss = phi_mid_loss;
aux.rho_pre = rho_pre;
aux.rho_post = rho_post;
aux.mu_pre = mu_pre;
aux.mu_post = mu_post;
aux.Re_entry = Re_entry;
aux.Re_mid_pre = Re_mid_pre;
aux.Re_mid_post = Re_mid_post;
aux.Re_exit = Re_exit;
aux.Re_in = Re_in;
aux.Re_out = Re_out;
aux.rmf_in = rmf_in;
aux.rmf_out = rmf_out;
aux.rml_in = rml_in;
aux.rml_out = rml_out;
aux.rx_in = rx_in;
aux.rx_out = rx_out;
aux.rx_f_entry = rx_f_entry;
aux.rx_l_entry = rx_l_entry;
aux.rx_f_mid_pre = rx_f_mid_pre;
aux.rx_l_mid_pre = rx_l_mid_pre;
aux.rx_f_mid_post = rx_f_mid_post;
aux.rx_l_mid_post = rx_l_mid_post;
aux.rx_f_exit = rx_f_exit;
aux.rx_l_exit = rx_l_exit;
end

function [rx_f, rx_l] = channel_loss_coefficients( ...
    u, f_f, Re, rho, q_h2o, rib_x, width_x, DH_x)
n_local = numel(u);
rx_f = zeros(n_local, 1);
rx_l = zeros(n_local, 1);
for k = 1:n_local
    rho_k = max(abs(rho(k)), eps);
    A_coeff = 0; % 原始值：1703 / 2.7278 * rho_k（随局部混合气体密度变化）
    B_coeff = 2728 * 2.7278 / rho_k;
    u_tp = max(abs(u(k)), 1e-12);
    TP_x = TP_mutiplier(u_tp, f_f(k), Re(k), rib_x + width_x, DH_x, q_h2o);
    rx_f(k) = B_coeff * TP_x(1);
    rx_l(k) = A_coeff * TP_x(2);
end
end

function v = get_net_vector(net, field_name, n_expected, default_value)
if isfield(net, field_name) && ~isempty(net.(field_name))
    v = net.(field_name);
    if isscalar(v)
        v = repmat(v, n_expected, 1);
    else
        v = v(:);
    end
else
    v = repmat(default_value, n_expected, 1);
end
if numel(v) ~= n_expected
    error('compute_edge_dP_step3:BadPropertySize', ...
        'Expected %d values for %s, got %d.', n_expected, field_name, numel(v));
end
v = max(abs(v), eps);
end

function y = signed_square(x)
y = x .* abs(x);
end

function r = safe_ratio(num, den, default_value)
if abs(den) < 1e-12
    r = default_value;
else
    r = num / den;
end
end
