function [P_nodes_0, Q_edges_0, net, init] = initialize_hyd_out_step3(P_inlet_an, net, options)
%INITIALIZE_HYD_OUT_STEP3 Map the common-exhaust steady solution to split CV nodes.

global n Mix_dens Mix_visc T_cell

if nargin < 3 || isempty(options)
    options = struct();
end

steady = reconstruct_hyd_out_steady_common(P_inlet_an, options);
[R_sp, mixture_props] = compute_hyd_mixture_R_sp(P_inlet_an);

net.rho_pre = Mix_dens * ones(n, 1);
net.rho_post = Mix_dens * ones(n, 1);
net.mu_pre = Mix_visc * ones(n, 1);
net.mu_post = Mix_visc * ones(n, 1);
net.R_sp_pre = R_sp * ones(n, 1);
net.R_sp_post = R_sp * ones(n, 1);

C_node = zeros(net.n_nodes, 1);
C_node(net.inlet_T_nodes) = net.V_node(net.inlet_T_nodes) ./ (R_sp * T_cell);
C_node(net.pre_nodes) = net.V_node(net.pre_nodes) ./ (net.R_sp_pre * T_cell);
C_node(net.post_nodes) = net.V_node(net.post_nodes) ./ (net.R_sp_post * T_cell);
C_node(net.outlet_T_nodes) = net.V_node(net.outlet_T_nodes) ./ (R_sp * T_cell);
net.C_node = C_node;
net.C_reduced = C_node(net.interior_nodes);

Q_entry = steady.Q_x;
Q_mid = steady.Q_x;
Q_exit = steady.Q_x - steady.q_h2;
Q_edges_0 = [steady.Q_in; Q_entry; Q_mid; Q_exit; steady.Q_out];
[phi_0, dphi_0, aux_0] = compute_edge_dP_hyd_out_step3( ...
    Q_edges_0, net, steady.q_h2, steady.q_h2o);

P_nodes_0 = zeros(net.n_nodes, 1);
P_nodes_0(1) = P_inlet_an;
P_nodes_0(net.inlet_T_nodes) = steady.P_inlet_T;

P_pre = steady.P_inlet_T - phi_0(net.ch_entry_edge_indices);
P_post = P_pre - phi_0(net.ch_mid_edge_indices);
P_out_T = P_post - phi_0(net.ch_exit_edge_indices);
P_out_boundary = P_out_T(1) - phi_0(net.outlet_edge_indices(1));

P_nodes_0(net.pre_nodes) = P_pre;
P_nodes_0(net.post_nodes) = P_post;
P_nodes_0(net.boundary_nodes(2)) = P_out_boundary;
P_nodes_0(net.outlet_T_nodes) = P_out_T;
edge_pressure_check = report_mapped_edge_pressure_residual( ...
    'hydrogen', P_nodes_0, net, phi_0);

net.P_pre_ss = P_pre;
net.P_post_ss = P_post;
net.P_out_T_ss = P_out_T;
net.P_out_boundary_ss = P_out_boundary;
net.delt_P_external_ss = P_inlet_an - P_out_boundary;
net.delt_P_stack_ss = steady.delt_P_stack;

init.Q_x_ss = steady.Q_x;
init.Q_in_ss = steady.Q_in;
init.Q_entry_ss = Q_entry;
init.Q_mid_ss = Q_mid;
init.Q_exit_ss = Q_exit;
init.Q_out_ss = steady.Q_out;
init.Q_edges_ss = Q_edges_0;
init.P_inlet_T_ss = steady.P_inlet_T;
init.P_pre_ss = P_pre;
init.P_post_ss = P_post;
init.P_out_T_ss = P_out_T;
init.P_inlet_boundary_ss = P_inlet_an;
init.P_out_boundary_ss = P_out_boundary;
init.delt_P_external_ss = P_inlet_an - P_out_boundary;
init.delt_P_stack_ss = steady.delt_P_stack;
init.phi_ss = phi_0;
init.dphi_ss = dphi_0;
init.edge_aux_ss = aux_0;
init.q_h2 = steady.q_h2;
init.q_h2o = steady.q_h2o;
init.rates = steady.rates;
init.R_sp = R_sp;
init.mixture_props = mixture_props;
init.C_node = C_node;
init.steady_output = steady.output;
init.steady_flow_info = steady.flow_info;
init.edge_pressure_residual = edge_pressure_check;
end
