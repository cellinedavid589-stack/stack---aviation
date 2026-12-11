function [t_hist, P_hist, Q_hist, info] = transient_hyd_out_step3_implicit( ...
    net, P_nodes_0, Q_edges_0, P_inlet_fn, P_outlet_fn, i_current_fn, dt, t0, t_end, options)
%TRANSIENT_HYD_OUT_STEP3_IMPLICIT Anode common-exhaust wrapper.
% P_outlet_fn is ignored in mixed mode, where options.inlet_mass_flow_fn is
% imposed and the outlet pressure becomes an algebraic unknown.

if nargin < 10 || isempty(options)
    options = struct();
end

if ~isfield(options, 'reaction_rate_fn')
    options.reaction_rate_fn = @(t) compute_hyd_reaction_rates(i_current_fn(t));
end
if ~isfield(options, 'mixture_R_sp_fn')
    options.mixture_R_sp_fn = @compute_hyd_mixture_R_sp;
end

edge_dP_fn = @(Q_edges, net_local, q_h2, q_h2o) ...
    compute_edge_dP_hyd_out_step3(Q_edges, net_local, q_h2, q_h2o);

[t_hist, P_hist, Q_hist, info] = transient_air_implicit( ...
    net, P_nodes_0, Q_edges_0, edge_dP_fn, P_inlet_fn, P_outlet_fn, ...
    i_current_fn, dt, t0, t_end, options);
end
