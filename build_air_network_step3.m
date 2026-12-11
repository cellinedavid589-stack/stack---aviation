function net = build_air_network_step3(single_stack)
%BUILD_AIR_NETWORK_STEP3 Build the 4n+2 split-CV air network for step 3.
%
% Node layout:
%   1              inlet pressure boundary
%   2:n+1          inlet manifold T nodes
%   n+2:2n+1       upstream/pre-reaction channel control volumes
%   2n+2:3n+1      downstream/post-reaction channel control volumes
%   3n+2           outlet pressure boundary
%   3n+3:4n+2      single-side outlet manifold T nodes
%
% Edge layout:
%   1:n            inlet manifold segments
%   n+1:2n         entry channel edges
%   2n+1:3n        middle reaction-interface channel edges
%   3n+1:4n        exit channel edges
%   4n+1:5n        single-side outlet manifold segments

if nargin<1, single_stack=false; end
% single_stack=true: one explicit stack, no mirror mass source/sink.
global n width_ca height_ca nch_gas

Le = 4.3e-3;
Lx = 0.254;

nc = nch_gas;
width_x = width_ca(1);
height_x = height_ca(1);
width_in = width_ca(2);
height_in = height_ca(2);
width_out = width_ca(3);
height_out = height_ca(3);

Ax = width_x * height_x;
M_in = width_in * height_in;
M_out = width_out * height_out;

n_nodes = 4 * n + 2;
n_edges = 5 * n;

edge_from = zeros(n_edges, 1);
edge_to = zeros(n_edges, 1);

% Inlet manifold: node i -> node i+1.
for i = 1:n
    edge_from(i) = i;
    edge_to(i) = i + 1;
end

% Entry channel edge: inlet_T(i) -> upstream CV(i).
for i = 1:n
    e = n + i;
    edge_from(e) = i + 1;
    edge_to(e) = n + 1 + i;
end

% Middle edge: upstream CV(i) -> downstream CV(i).
for i = 1:n
    e = 2 * n + i;
    edge_from(e) = n + 1 + i;
    edge_to(e) = 2 * n + 1 + i;
end

% Exit channel edge: downstream CV(i) -> outlet_T(i).
for i = 1:n
    e = 3 * n + i;
    edge_from(e) = 2 * n + 1 + i;
    edge_to(e) = 3 * n + 2 + i;
end

% Outlet manifold: outlet_T(i) -> outlet_T(i-1), with cell 1 to boundary.
for i = 1:n
    e = 4 * n + i;
    edge_from(e) = 3 * n + 2 + i;
    edge_to(e) = 3 * n + 1 + i;
end

rows = zeros(2 * n_edges, 1);
cols = zeros(2 * n_edges, 1);
vals = zeros(2 * n_edges, 1);
idx = 0;
for e = 1:n_edges
    idx = idx + 1;
    rows(idx) = edge_from(e);
    cols(idx) = e;
    vals(idx) = -1;

    idx = idx + 1;
    rows(idx) = edge_to(e);
    cols(idx) = e;
    vals(idx) = +1;
end
A = sparse(rows, cols, vals, n_nodes, n_edges);

boundary_nodes = [1; 3*n + 2];
inlet_T_nodes = (2:n+1).';
pre_nodes = (n+2:2*n+1).';
post_nodes = (2*n+2:3*n+1).';
outlet_T_nodes = (3*n+3:4*n+2).';
interior_nodes = [inlet_T_nodes; pre_nodes; post_nodes; outlet_T_nodes];
n_interior = numel(interior_nodes);

V_node = zeros(n_nodes, 1);
V_node(inlet_T_nodes) = M_in * Le;
V_node(pre_nodes) = 0.5 * nc * Ax * Lx;
V_node(post_nodes) = 0.5 * nc * Ax * Lx;
V_node(outlet_T_nodes) = M_out * Le;

A_reduced = A(interior_nodes, :);

% Common inlet: explicitly modeled entry edge plus one extra symmetric sink.
shared_sink_matrix = sparse(n_interior, n_edges);
for i = 1:n
    shared_sink_matrix(i, n + i) = double(~single_stack);
end
N_reduced = A_reduced - shared_sink_matrix;

% Oxygen consumption is applied to the post-reaction CV rows.
reaction_sink_selector = zeros(n_interior, 1);
reaction_sink_selector(2*n+1:3*n) = 1;

edge_type = zeros(n_edges, 1);
edge_type(1:n) = 1;
edge_type(n+1:2*n) = 2;
edge_type(2*n+1:3*n) = 3;
edge_type(3*n+1:4*n) = 4;
edge_type(4*n+1:5*n) = 5;

edge_area = zeros(n_edges, 1);
edge_area(1:n) = M_in;
edge_area(n+1:2*n) = nc * Ax;
edge_area(2*n+1:3*n) = nc * Ax;
edge_area(3*n+1:4*n) = nc * Ax;
edge_area(4*n+1:5*n) = M_out;

edge_length = zeros(n_edges, 1);
edge_length(1:n) = Le;
edge_length(n+1:2*n) = Lx / 4;
edge_length(2*n+1:3*n) = Lx / 2;
edge_length(3*n+1:4*n) = Lx / 4;
edge_length(4*n+1:5*n) = Le;

net.single_stack = single_stack;
net.n_nodes = n_nodes;
net.n_edges = n_edges;
net.n_interior = n_interior;
net.A = A;
net.A_reduced = A_reduced;
net.N_reduced = N_reduced;
net.shared_sink_matrix = shared_sink_matrix;
net.reaction_sink_selector = reaction_sink_selector;
net.V_node = V_node;
net.boundary_nodes = boundary_nodes;
net.interior_nodes = interior_nodes;
net.inlet_T_nodes = inlet_T_nodes;
net.pre_nodes = pre_nodes;
net.post_nodes = post_nodes;
net.outlet_T_nodes = outlet_T_nodes;
net.edge_from = edge_from;
net.edge_to = edge_to;
net.edge_type = edge_type;
net.edge_area = edge_area;
net.edge_length = edge_length;
net.inlet_edge_indices = (1:n).';
net.ch_entry_edge_indices = (n+1:2*n).';
net.ch_mid_edge_indices = (2*n+1:3*n).';
net.ch_exit_edge_indices = (3*n+1:4*n).';
net.outlet_edge_indices = (4*n+1:5*n).';
net.Le = Le;
net.Lx = Lx;
net.nc = nc;
net.Ax = Ax;
net.M_in = M_in;
net.M_out = M_out;
net.width_x = width_x;
net.height_x = height_x;
net.width_in = width_in;
net.height_in = height_in;
net.width_out = width_out;
net.height_out = height_out;
end
