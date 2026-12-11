function map = ccl_coupling_layer_map(performance_edges_m,life_geometry)
%CCL_COUPLING_LAYER_MAP Confirm aligned CCL grids and inverse layer indices.
% performance_edges_m: (N+1)-by-1 m, membrane to gas. life_geometry.N/L:
% positive layer count/thickness (m); its native order is gas to membrane.
% Returns physical edges and inverse permutation. Does not alter boundaries.
% Misaligned grids throw; no interpolation, state mutation or I/O.
edges=performance_edges_m(:); N=life_geometry.N; L=life_geometry.L;
validateattributes(edges,{'numeric'},{'real','finite','numel',N+1});
life_edges=linspace(0,L,N+1).';
canonical=L-flipud(life_edges);
if any(diff(edges)<=0) || max(abs(edges-canonical))>100*eps(max(L,realmin))
    error('CCLCoupling:LayerGrid','CCL physical edges/thickness must align.');
end
map=struct('ccl_layer_edges_m',edges,'life_layer_edges_m',life_edges, ...
    'performance_to_life',N:-1:1,'life_to_performance',N:-1:1, ...
    'life_origin_face','gas','exchange_origin_face','membrane');
end
