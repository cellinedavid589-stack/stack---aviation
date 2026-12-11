function U_layer = pemfc_potential_layer_mean(x,U,edges)
%PEMFC_POTENTIAL_LAYER_MEAN Map a solved nodal RHE field to life-layer means.
% x: increasing M-by-1 m; U: M-by-1 V vs RHE; edges: increasing L+1
% layer boundaries in m within x. Output L-by-1 V, thickness weighted.
% Integrates the solved piecewise-linear nodal reconstruction; does NOT
% replace field solution by interpolation between the two CL interfaces.
% Invalid bounds/shapes throw. No file I/O or state changes.
x=x(:); U=U(:); edges=edges(:);
if numel(U)~=numel(x) || numel(x)<2 || numel(edges)<2 ...
        || any(diff(x)<=0) || any(diff(edges)<=0) ...
        || any(~isfinite([x;U;edges])) || edges(1)<x(1) || edges(end)>x(end)
    error('PEMFCPotential:LayerMap','Invalid field or life-layer bounds.');
end
U_layer=zeros(numel(edges)-1,1);
for j=1:numel(U_layer)
    xx=[edges(j);x(x>edges(j) & x<edges(j+1));edges(j+1)];
    U_layer(j)=trapz(xx,interp1(x,U,xx,'linear'))/(edges(j+1)-edges(j));
end
end
