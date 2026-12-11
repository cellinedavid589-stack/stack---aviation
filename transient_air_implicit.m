function [t_hist, P_hist, Q_hist, info] = transient_air_implicit( ...
    net, P_nodes_0, Q_edges_0, edge_dP_fn, P_inlet_fn, P_outlet_fn, ...
    i_current_fn, dt, t0, t_end, options)
%TRANSIENT_AIR_IMPLICIT Generic Backward-Euler/Picard air-flow solver.
%
% edge_dP_fn must have the signature:
%   [phi, dphi_dQ] = edge_dP_fn(Q_edges, net, q_o2, q_h2o)
%
% net must provide A, N_reduced, V_node, boundary_nodes, interior_nodes,
% and reaction_sink_selector. N_reduced should already include any linear
% flow sink terms such as the shared-inlet extra branch.

global T_cell

if nargin < 11 || isempty(options)
    options = struct();
end

max_iter = get_option(options, 'max_iter', 30);
tol_P = get_option(options, 'tol_P', 1e-6);
tol_Q = get_option(options, 'tol_Q', 1e-10);
relaxation = get_option(options, 'relaxation', 1.0);
R_floor = get_option(options, 'R_floor', 1e-12);
verbose = get_option(options, 'verbose', false);
boundary_mode = normalize_boundary_mode(get_option(options, ...
    'boundary_mode', 'pressure_pressure'));
mixed_boundary = strcmp(boundary_mode, 'mixed');
inlet_flow_abs_tol = get_option(options, 'inlet_flow_abs_tol', 1e-10);
inlet_flow_rel_tol = get_option(options, 'inlet_flow_rel_tol', 1e-8);
reverse_flow_tol = get_option(options, 'reverse_flow_tol', 1e-12);
outlet_pressure_tol = get_option(options, 'outlet_pressure_tol', 1.0);
if mixed_boundary
    if ~isfield(options, 'inlet_mass_flow_fn') ...
            || ~isa(options.inlet_mass_flow_fn, 'function_handle')
        error('transient_air_implicit:MissingInletMassFlow', ...
            ['Mixed boundary mode requires options.inlet_mass_flow_fn ', ...
            'to return the target inlet mass flow in kg/s.']);
    end
    inlet_mass_flow_fn = options.inlet_mass_flow_fn;
else
    inlet_mass_flow_fn = [];
end

if isfield(options, 'reaction_rate_fn')
    reaction_rate_fn = options.reaction_rate_fn;
else
    reaction_rate_fn = @(t) compute_rates_from_current(i_current_fn(t));
end
if isfield(options, 'mixture_R_sp_fn')
    mixture_R_sp_fn = options.mixture_R_sp_fn;
else
    mixture_R_sp_fn = @compute_air_mixture_R_sp;
end

[R_sp, mixture_props] = mixture_R_sp_fn(P_inlet_fn(t0));

interior_nodes = net.interior_nodes;
boundary_nodes = net.boundary_nodes;
n_int = net.n_interior;
n_edges = net.n_edges;

if isfield(net, 'C_reduced') && ~isempty(net.C_reduced)
    C_vec = net.C_reduced(:);
elseif isfield(net, 'C_node') && ~isempty(net.C_node)
    C_vec = net.C_node(interior_nodes);
else
    C_vec = net.V_node(interior_nodes) ./ (R_sp * T_cell);
end
if numel(C_vec) ~= n_int
    error('transient_air_implicit:BadCapacitance', ...
        'Expected %d interior capacitance values, got %d.', n_int, numel(C_vec));
end
Cdt = C_vec / dt;
Cmat = spdiags(Cdt, 0, n_int, n_int);

N = net.N_reduced;
reaction_sink_selector = net.reaction_sink_selector(:);

% In pressure-pressure mode both boundary pressures remain prescribed. In
% mixed mode only inlet pressure is prescribed; the outlet pressure joins
% the pressure unknowns and the inlet-edge flow supplies the extra equation.
if mixed_boundary
    unknown_nodes = [interior_nodes; boundary_nodes(2)];
    known_nodes = boundary_nodes(1);
    inlet_flow_selector = sparse(1, net.n_edges);
    inlet_flow_selector(net.inlet_edge_indices(1)) = 1;
else
    unknown_nodes = interior_nodes;
    known_nodes = boundary_nodes;
    inlet_flow_selector = sparse(1, net.n_edges);
end
A_unknown = net.A(unknown_nodes, :);
A_known = net.A(known_nodes, :);
n_unknown = numel(unknown_nodes);
C_unknown = [Cmat, sparse(n_int, n_unknown - n_int)];

n_steps = round((t_end - t0) / dt);
t_hist = (t0 + (0:n_steps).' * dt);
P_hist = zeros(n_steps + 1, net.n_nodes);
Q_hist = zeros(n_steps + 1, net.n_edges);
iter_hist = zeros(n_steps, 1);
converged_hist = false(n_steps, 1);
err_P_hist = zeros(n_steps, 1);
err_Q_hist = zeros(n_steps, 1);
continuity_residual_inf_hist = zeros(n_steps, 1);
edge_residual_inf_hist = zeros(n_steps, 1);
inlet_pressure_hist = zeros(n_steps, 1);
outlet_pressure_hist = zeros(n_steps, 1);
inlet_mass_flow_target_hist = nan(n_steps, 1);
inlet_mass_flow_actual_hist = zeros(n_steps, 1);
inlet_mass_flow_residual_hist = nan(n_steps, 1);
inlet_constraint_satisfied_hist = true(n_steps, 1);
outlet_pressure_anomaly_hist = false(n_steps, 1);
reverse_flow_hist = false(n_steps, 1);
min_edge_flow_hist = zeros(n_steps, 1);
unrealizable_hist = false(n_steps, 1);

P = P_nodes_0(:);
Q = Q_edges_0(:);
P_hist(1, :) = P.';
Q_hist(1, :) = Q.';

for step = 1:n_steps
    t_next = t_hist(step + 1);
    P_int_old = P(interior_nodes);
    P_inlet = P_inlet_fn(t_next);
    if mixed_boundary
        P_known = P_inlet;
        inlet_mass_flow_target = inlet_mass_flow_fn(t_next);
        if ~isreal(inlet_mass_flow_target) || ~isscalar(inlet_mass_flow_target) ...
                || ~isfinite(inlet_mass_flow_target) || inlet_mass_flow_target < 0
            error('transient_air_implicit:UnrealizableInletMassFlow', ...
                ['The mixed-boundary inlet mass-flow target must be a ', ...
                'finite, real, nonnegative scalar; received %.6e kg/s.'], ...
                inlet_mass_flow_target);
        end
    else
        P_known = [P_inlet; P_outlet_fn(t_next)];
        inlet_mass_flow_target = NaN;
    end
    [q_o2, q_h2o] = reaction_rate_fn(t_next);
    reaction_sink = reaction_sink_selector * q_o2;

    P_iter = P;
    P_iter(known_nodes) = P_known;
    Q_iter = Q;

    err_P = inf;
    err_Q = inf;
    step_converged = false;
    for iter = 1:max_iter
        [phi, dphi_dQ] = edge_dP_fn(Q_iter, net, q_o2, q_h2o);
        R_edge = max(abs(dphi_dQ), R_floor);
        G_edge = 1 ./ R_edge;
        I0 = Q_iter - G_edge .* phi;

        Gmat = spdiags(G_edge, 0, n_edges, n_edges);
        Bq = -Gmat * A_unknown.';
        bq = I0 - G_edge .* (A_known.' * P_known);

        lhs = C_unknown - N * Bq;
        if isfield(net,'single_stack') && net.single_stack
            % Solve the same linearized equations for increments. Forming
            % Q=Bq*P+bq at absolute pressures loses significant digits when
            % a low-resistance manifold edge has a very small pressure drop.
            edge_defect=phi-(P_iter(net.edge_from)-P_iter(net.edge_to));
            delta_Q0=-G_edge.*edge_defect;
            mass_defect=Cdt.*(P_iter(interior_nodes)-P_int_old) ...
                -N*Q_iter+reaction_sink;
            rhs=-mass_defect+N*delta_Q0;
            if mixed_boundary
                lhs=[lhs;inlet_flow_selector*Bq]; %#ok<AGROW>
                rhs=[rhs;(inlet_mass_flow_target-inlet_flow_selector*Q_iter ...
                    -inlet_flow_selector*delta_Q0)]; %#ok<AGROW>
            end
            delta_P=lhs\rhs;
            P_unknown_new=P_iter(unknown_nodes)+delta_P;
            Q_new=Q_iter+Bq*delta_P+delta_Q0;
        else
        rhs = Cdt .* P_int_old + N * bq - reaction_sink;
        if mixed_boundary
            lhs = [lhs; inlet_flow_selector * Bq]; %#ok<AGROW>
            rhs = [rhs; inlet_mass_flow_target ...
                - inlet_flow_selector * bq]; %#ok<AGROW>
        end
        P_unknown_new = lhs \ rhs;
        Q_new = Bq * P_unknown_new + bq;
        end

        if relaxation < 1.0
            P_unknown_new = relaxation * P_unknown_new ...
                + (1 - relaxation) * P_iter(unknown_nodes);
            Q_new = relaxation * Q_new + (1 - relaxation) * Q_iter;
        end

        err_P = max(abs(P_unknown_new - P_iter(unknown_nodes)));
        err_Q = max(abs(Q_new - Q_iter));

        P_iter(unknown_nodes) = P_unknown_new;
        P_iter(known_nodes) = P_known;
        Q_iter = Q_new;

        if err_P < tol_P && err_Q < tol_Q
            step_converged = true;
            break;
        end
    end

    P = P_iter;
    Q = Q_iter;
    [phi_final, ~] = edge_dP_fn(Q, net, q_o2, q_h2o);
    continuity_residual = Cdt .* (P(interior_nodes) - P_int_old) ...
        - (N * Q - reaction_sink);
    edge_residual = A_unknown.' * P(unknown_nodes) ...
        + A_known.' * P_known + phi_final;
    inlet_mass_flow_actual = Q(net.inlet_edge_indices(1));
    if mixed_boundary
        inlet_mass_flow_residual = inlet_mass_flow_actual ...
            - inlet_mass_flow_target;
        inlet_flow_tolerance = inlet_flow_abs_tol + inlet_flow_rel_tol ...
            * max(abs(inlet_mass_flow_target), 1e-12);
        inlet_constraint_satisfied = ...
            abs(inlet_mass_flow_residual) <= inlet_flow_tolerance;
    else
        inlet_mass_flow_residual = NaN;
        inlet_constraint_satisfied = true;
    end
    P_outlet = P(boundary_nodes(2));
    outlet_pressure_anomaly = ~isfinite(P_outlet) || P_outlet <= 0 ...
        || (mixed_boundary && inlet_mass_flow_target > inlet_flow_abs_tol ...
        && P_outlet >= P_inlet + outlet_pressure_tol);
    reverse_flow = any(Q < -reverse_flow_tol);
    unrealizable = mixed_boundary && (~step_converged ...
        || ~inlet_constraint_satisfied || outlet_pressure_anomaly || reverse_flow);

    iter_hist(step) = iter;
    converged_hist(step) = step_converged;
    err_P_hist(step) = err_P;
    err_Q_hist(step) = err_Q;
    continuity_residual_inf_hist(step) = norm(continuity_residual, inf);
    edge_residual_inf_hist(step) = norm(edge_residual, inf);
    inlet_pressure_hist(step) = P_inlet;
    outlet_pressure_hist(step) = P_outlet;
    inlet_mass_flow_target_hist(step) = inlet_mass_flow_target;
    inlet_mass_flow_actual_hist(step) = inlet_mass_flow_actual;
    inlet_mass_flow_residual_hist(step) = inlet_mass_flow_residual;
    inlet_constraint_satisfied_hist(step) = inlet_constraint_satisfied;
    outlet_pressure_anomaly_hist(step) = outlet_pressure_anomaly;
    reverse_flow_hist(step) = reverse_flow;
    min_edge_flow_hist(step) = min(Q);
    unrealizable_hist(step) = unrealizable;
    P_hist(step + 1, :) = P.';
    Q_hist(step + 1, :) = Q.';

    if verbose
        fprintf(['step %d/%d, t=%.6g, Picard=%d, errP=%.3e, errQ=%.3e, ' ...
            'resMass=%.3e, resEdge=%.3e\n'], ...
            step, n_steps, t_next, iter, err_P, err_Q, ...
            continuity_residual_inf_hist(step), edge_residual_inf_hist(step));
    end
end

info.iter_hist = iter_hist;
info.converged_hist = converged_hist;
info.hit_iteration_limit_hist = ~converged_hist;
info.err_P_hist = err_P_hist;
info.err_Q_hist = err_Q_hist;
info.continuity_residual_inf_hist = continuity_residual_inf_hist;
info.edge_residual_inf_hist = edge_residual_inf_hist;
info.max_iter_used = max(iter_hist);
info.converged = all(converged_hist);
if info.converged
    info.stop_reason = 'converged';
else
    info.stop_reason = 'max_iterations';
end
info.mean_iter_used = mean(iter_hist);
info.max_continuity_residual_inf = max(continuity_residual_inf_hist);
info.max_edge_residual_inf = max(edge_residual_inf_hist);
info.boundary_mode = boundary_mode;
info.inlet_pressure_hist = inlet_pressure_hist;
info.outlet_pressure_hist = outlet_pressure_hist;
info.inlet_mass_flow_target_hist = inlet_mass_flow_target_hist;
info.inlet_mass_flow_actual_hist = inlet_mass_flow_actual_hist;
info.inlet_mass_flow_residual_hist = inlet_mass_flow_residual_hist;
info.inlet_constraint_satisfied_hist = inlet_constraint_satisfied_hist;
info.max_inlet_mass_flow_residual = max_abs_finite(inlet_mass_flow_residual_hist);
info.outlet_pressure_anomaly_hist = outlet_pressure_anomaly_hist;
info.reverse_flow_hist = reverse_flow_hist;
info.min_edge_flow_hist = min_edge_flow_hist;
info.unrealizable_hist = unrealizable_hist;
info.unrealizable = any(unrealizable_hist);
info.used_previous_step_warm_start = true;
info.initial_inlet_pressure_Pa = P_nodes_0(boundary_nodes(1));
info.initial_outlet_pressure_Pa = P_nodes_0(boundary_nodes(2));
info.R_sp = R_sp;
info.mixture_props = mixture_props;
info.C_vec = C_vec;
info.dt = dt;
info.t0 = t0;
info.t_end = t_end;
end

function [q_o2, q_h2o] = compute_rates_from_current(i_current_value)
[q_o2, q_h2o] = compute_air_reaction_rates(i_current_value);
end

function value = get_option(options, name, default_value)
if isfield(options, name)
    value = options.(name);
else
    value = default_value;
end
end

function mode = normalize_boundary_mode(value)
mode = lower(strrep(char(value), '-', '_'));
if ismember(mode, {'pressure', 'fixed_pressure', 'legacy', 'pressure_pressure'})
    mode = 'pressure_pressure';
elseif ismember(mode, {'mixed', 'pressure_flow', 'inlet_pressure_flow'})
    mode = 'mixed';
else
    error('transient_air_implicit:InvalidBoundaryMode', ...
        ['options.boundary_mode must be ''mixed'' or ', ...
        '''pressure_pressure''.']);
end
end

function value = max_abs_finite(values)
values = values(isfinite(values));
if isempty(values)
    value = NaN;
else
    value = max(abs(values));
end
end
