function mapping = map_hyd_out_step3_to_cell(P_nodes, Q_edges, net)
%MAP_HYD_OUT_STEP3_TO_CELL Map split-CV anode hydrogen states to cell variables.

% 本函数只做变量映射：把网络节点/边结果整理成单片电池量，
% 供 Output_T、Output_V 和指标计算使用；不改变流量分配求解本身。
P_nodes = P_nodes(:);
Q_edges = Q_edges(:);

% Q_entry/Q_mid/Q_exit 分别表示反应前、分段中间和反应后的通道质量流量。
Q_entry = Q_edges(net.ch_entry_edge_indices);
Q_mid = Q_edges(net.ch_mid_edge_indices);
Q_exit = Q_edges(net.ch_exit_edge_indices);

% Match the steady Output_T/Output_V interface: primary cell values are the
% pre-reaction channel inlet values. CV averages are diagnostic-only fields.
P_pre = P_nodes(net.pre_nodes);
P_post = P_nodes(net.post_nodes);
mapping.P_cell = P_pre;
mapping.m_cell = Q_entry;
mapping.P_cell_mean = 0.5 * (P_pre + P_post);
mapping.m_cell_mean = 0.5 * (Q_entry + Q_exit);
mapping.Q_entry = Q_entry;
mapping.Q_mid = Q_mid;
mapping.Q_exit = Q_exit;
mapping.Q_inlet = Q_edges(net.inlet_edge_indices);
mapping.Q_outlet = Q_edges(net.outlet_edge_indices);
mapping.P_pre = P_pre;
mapping.P_post = P_post;
mapping.P_inlet_T = P_nodes(net.inlet_T_nodes);
mapping.P_outlet_T = P_nodes(net.outlet_T_nodes);
mapping.P_inlet_boundary = P_nodes(net.boundary_nodes(1));
mapping.P_outlet_boundary = P_nodes(net.boundary_nodes(2));
end
