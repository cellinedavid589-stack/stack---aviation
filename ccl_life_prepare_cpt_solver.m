function solver = ccl_life_prepare_cpt_solver(params, dt)
%CCL_LIFE_PREPARE_CPT_SOLVER Precompute the Pt2+ backward-Euler solve.

N = params.geometry.N;
dx = params.geometry.dx;
epsilon = params.transport.epsilon;
D_eff = params.transport.D_Pt_eff;
if isfield(params, 'boundary') && isfield(params.boundary, 'mode')
    boundary_mode = ccl_life_normalize_boundary_mode(params.boundary.mode);
else
    boundary_mode = ccl_life_normalize_boundary_mode('H2Air');
end

flux_coeff = epsilon^1.5 * D_eff;
diffusion_over_capacity = flux_coeff / epsilon;
Lop = build_laplacian_operator(N, dx, epsilon, ...
    params.boundary.delta_Pt, boundary_mode);
A = eye(N) - dt * diffusion_over_capacity * Lop;
[L, U, P] = lu(A);

solver.dt = dt;
solver.epsilon = epsilon;
solver.boundary_mode = boundary_mode;
solver.L = L;
solver.U = U;
solver.P = P;
end

function Lop = build_laplacian_operator(N, dx, epsilon, delta_Pt, ...
    boundary_mode)
Lop = zeros(N, N);

if N == 1
    if strcmp(boundary_mode, 'H2Air')
        beta = 1 / (epsilon^1.5 * delta_Pt);
        gamma = 2 * beta / (2 + beta * dx);
        Lop(1, 1) = -gamma / dx;
    else
        Lop(1, 1) = -2 / dx^2;
    end
    return;
end

Lop(1, 1) = -1 / dx^2;
Lop(1, 2) = 1 / dx^2;

for i = 2:N - 1
    Lop(i, i - 1) = 1 / dx^2;
    Lop(i, i) = -2 / dx^2;
    Lop(i, i + 1) = 1 / dx^2;
end

if strcmp(boundary_mode, 'H2Air')
    beta = 1 / (epsilon^1.5 * delta_Pt);
    gamma = 2 * beta / (2 + beta * dx);
    Lop(N, N - 1) = 1 / dx^2;
    Lop(N, N) = -1 / dx^2 - gamma / dx;
else
    Lop(N, N - 1) = 1 / dx^2;
    Lop(N, N) = -3 / dx^2;
end
end
