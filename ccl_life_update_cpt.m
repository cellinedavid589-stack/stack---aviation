function cPt_new = ccl_life_update_cpt(cPt, source, dt, params)
%CCL_LIFE_UPDATE_CPT Backward-Euler Pt2+ diffusion update.
%
% The diffusion equation follows Wu 2026 Eq. (16):
%   epsilon dc/dt = div(epsilon^1.5 D_eff grad(c)) + source
% with D_eff = D_Pt,H2O * chi_H2O. H2Air uses a Pt-band Robin
% sink at the x=L face; H2N2 uses cPt(x=L face)=0.

solver = get_cpt_solver(params, dt);
rhs = cPt(:) + dt * source(:) / solver.epsilon;
cPt_new = solver.U \ (solver.L \ (solver.P * rhs));
cPt_new = max(cPt_new, params.numerics.cPt_floor);
end

function solver = get_cpt_solver(params, dt)
if isfield(params.transport, 'cPt_solver')
    solver = params.transport.cPt_solver;
    tol = 100 * eps(max(1, abs(dt)));
    if isfield(params, 'boundary') && isfield(params.boundary, 'mode')
        boundary_mode = ccl_life_normalize_boundary_mode(params.boundary.mode);
    else
        boundary_mode = ccl_life_normalize_boundary_mode('H2Air');
    end
    if isfield(solver, 'dt') && abs(solver.dt - dt) <= tol ...
            && isfield(solver, 'boundary_mode') ...
            && strcmp(solver.boundary_mode, boundary_mode)
        return;
    end
end

solver = ccl_life_prepare_cpt_solver(params, dt);
end
