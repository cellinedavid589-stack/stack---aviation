function diagnostics = evaluate_transient_gas_boundary( ...
    side_name, P_nodes, Q_edges, net, operating, T_gas, ...
    target_excess_ratio, boundary_mode, solver_info, composition)
%EVALUATE_TRANSIENT_GAS_BOUNDARY Build mixed-boundary outputs/diagnostics.

global n A_act

if nargin < 9 || isempty(solver_info)
    solver_info = struct();
end
if nargin<10, composition=[]; end
side_name = normalize_side_name(side_name);
boundary_mode = normalize_boundary_mode(boundary_mode);
if strcmp(side_name, 'air')
    P_inlet = operating.P_cathode_in;
    RH = operating.RH_cathode;
else
    P_inlet = operating.P_anode_in;
    RH = operating.RH_anode;
end

[target_flow, target] = compute_target_inlet_mass_flow( ...
    side_name, operating.i_current, P_inlet, T_gas, RH, ...
    target_excess_ratio, n, A_act, composition);
actual_flow = Q_edges(net.inlet_edge_indices(1));
unit_flow = target.unit_excess_ratio_mass_flow_kg_s;
if unit_flow > eps
    actual_excess_ratio = actual_flow / unit_flow;
elseif abs(actual_flow) <= 1e-12
    actual_excess_ratio = Inf;
else
    actual_excess_ratio = NaN;
end

flow_residual = actual_flow - target_flow;
flow_tolerance = 1e-10 + 1e-8 * max(abs(target_flow), 1e-12);
if strcmp(boundary_mode, 'mixed')
    inlet_constraint_satisfied = target.feasible ...
        && isfinite(flow_residual) && abs(flow_residual) <= flow_tolerance;
else
    inlet_constraint_satisfied = true;
end

P_outlet = P_nodes(net.boundary_nodes(2));
pressure_drop = P_inlet - P_outlet;
outlet_pressure_anomaly = ~isfinite(P_outlet) || P_outlet <= 0 ...
    || (target_flow > flow_tolerance && P_outlet >= P_inlet + 1.0);
reverse_flow_tol = 1e-12;
reverse_edge_indices = find(Q_edges < -reverse_flow_tol);
reverse_flow = ~isempty(reverse_edge_indices);
solver_converged = get_logical_field(solver_info, 'converged', true);
unrealizable = strcmp(boundary_mode, 'mixed') && (~target.feasible ...
    || ~inlet_constraint_satisfied || outlet_pressure_anomaly ...
    || reverse_flow || ~solver_converged);

if ~target.feasible
    status = target.status;
elseif outlet_pressure_anomaly
    status = 'outlet_pressure_anomaly';
elseif reverse_flow
    status = 'reverse_flow';
elseif ~inlet_constraint_satisfied
    status = 'inlet_flow_constraint_residual';
elseif ~solver_converged
    status = 'flow_iteration_limit';
elseif unrealizable
    status = 'unrealizable_mixed_boundary';
else
    status = 'valid';
end

diagnostics = struct( ...
    'side',side_name, ...
    'boundary_mode',boundary_mode, ...
    'status',status, ...
    'valid',~unrealizable && target.feasible, ...
    'target_feasible',target.feasible, ...
    'target_diagnostics',target, ...
    'target_inlet_mass_flow_kg_s',target_flow, ...
    'actual_inlet_mass_flow_kg_s',actual_flow, ...
    'inlet_flow_constraint_residual_kg_s',flow_residual, ...
    'inlet_flow_constraint_tolerance_kg_s',flow_tolerance, ...
    'inlet_constraint_satisfied',inlet_constraint_satisfied, ...
    'target_excess_ratio',target_excess_ratio, ...
    'actual_excess_ratio',actual_excess_ratio, ...
    'inlet_pressure_Pa',P_inlet, ...
    'outlet_pressure_Pa',P_outlet, ...
    'pressure_drop_Pa',pressure_drop, ...
    'outlet_pressure_anomaly',outlet_pressure_anomaly, ...
    'reverse_flow',reverse_flow, ...
    'reverse_edge_indices',reverse_edge_indices, ...
    'min_edge_flow_kg_s',min(Q_edges), ...
    'solver_converged',solver_converged, ...
    'unrealizable',unrealizable);
end

function side_name = normalize_side_name(value)
side_name = lower(char(value));
if ismember(side_name, {'air', 'cathode', 'cathode_air'})
    side_name = 'air';
elseif ismember(side_name, {'hyd', 'h2', 'hydrogen', 'anode'})
    side_name = 'hydrogen';
else
    error('evaluate_transient_gas_boundary:InvalidSide', ...
        'side_name must identify cathode air or anode hydrogen.');
end
end

function mode = normalize_boundary_mode(value)
mode = lower(strrep(char(value), '-', '_'));
if ismember(mode, {'pressure', 'fixed_pressure', 'legacy', 'pressure_pressure'})
    mode = 'pressure_pressure';
elseif ismember(mode, {'mixed', 'pressure_flow', 'inlet_pressure_flow'})
    mode = 'mixed';
else
    error('evaluate_transient_gas_boundary:InvalidBoundaryMode', ...
        'Boundary mode must be ''mixed'' or ''pressure_pressure''.');
end
end

function value = get_logical_field(data, field_name, default_value)
value = default_value;
if isstruct(data) && isfield(data, field_name) ...
        && isscalar(data.(field_name))
    value = logical(data.(field_name));
end
end
