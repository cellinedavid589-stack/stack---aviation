function [t_hist, P_hist, Q_hist, info] = transient_air_step3_implicit( ...
    net, P_nodes_0, Q_edges_0, P_inlet_fn, P_outlet_fn, i_current_fn, dt, t0, t_end, options)
%TRANSIENT_AIR_STEP3_IMPLICIT Step-3 wrapper around the generic solver.
% P_outlet_fn is used by pressure_pressure mode and retained for backward
% compatibility. Mixed mode reads options.inlet_mass_flow_fn and solves the
% outlet pressure as an additional unknown.

if nargin < 10 || isempty(options)
    options = struct();
end

edge_dP_fn = @(Q_edges, net_local, q_o2, q_h2o) ...
    compute_edge_dP_step3(Q_edges, net_local, q_o2, q_h2o);

[t_hist, P_hist, Q_hist, info] = transient_air_implicit( ...
    net, P_nodes_0, Q_edges_0, edge_dP_fn, P_inlet_fn, P_outlet_fn, ...
    i_current_fn, dt, t0, t_end, options);
end
