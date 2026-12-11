function m = thermal_ref_build(p, cells_per_layer)
%THERMAL_REF_BUILD 组装7层储热有限体积+两块集总板的线性热网络。
% 输入p为thermal_ref_parameters结构；cells_per_layer为1x7正整数。
% 输出m含C_J_K(Nx1)、K_W_K(NxN)、source_map(Nx7)、cool_map(Nx2)，
% 满足C*dT/dt=-K*T+source_map*Q_layer+cool_map*T_in。
% 状态顺序：[左板；7层各有限体积中心；右板]，温度K，热率W。
% 同一面只组装一个导热热流，不含冷却液储热、额外孔隙率或global。
% 非正物性、网格或冷却流量报错；零/反向冷却流量超出本原型范围。
validateattributes(cells_per_layer,{'double'},{'vector','numel',7,'integer','positive','finite'});
validateattributes(p.area_m2,{'double'},{'scalar','positive','finite'});
fields = {'thickness_m','rho_kg_m3','cp_J_kgK','k_W_mK'};
for k = 1:numel(fields)
    validateattributes(p.layer.(fields{k}),{'double'},{'vector','numel',7,'positive','finite'});
end
validateattributes(p.contact.R_area_m2K_W,{'double'},{'vector','numel',2,'nonnegative','finite'});
plate_fields = {'thickness_m','solid_fraction','rho_kg_m3','cp_J_kgK'};
for k = 1:numel(plate_fields)
    validateattributes(p.plate.(plate_fields{k}),{'double'},{'vector','numel',2,'positive','finite'});
end
if any(p.plate.solid_fraction>1)
    error('ThermalRef:PlateFraction','Plate solid fraction must not exceed one.');
end
if any(~isfinite(p.coolant.mass_flow_kg_s)) || any(p.coolant.mass_flow_kg_s<=0)
    error('ThermalRef:CoolantOutsideRange', ...
        'Quasi-steady coolant requires positive mass flow; stagnant-fluid storage is not modeled.');
end
validateattributes(p.coolant.mass_flow_kg_s,{'double'},{'vector','numel',2});
validateattributes(p.coolant.cp_J_kgK,{'double'},{'scalar','positive','finite'});
validateattributes(p.coolant.h_W_m2K,{'double'},{'vector','numel',2,'positive','finite'});
validateattributes(p.coolant.area_m2,{'double'},{'vector','numel',2,'positive','finite'});
cells_per_layer = cells_per_layer(:).';
n = sum(cells_per_layer);
layer_id = repelem((1:7).',cells_per_layer(:));
dx = zeros(n,1);
for k = 1:7
    dx(layer_id==k) = p.layer.thickness_m(k)/cells_per_layer(k);
end
dx = dx(:);
kcell = reshape(p.layer.k_W_mK(layer_id),[],1);
rhocp = reshape(p.layer.rho_kg_m3(layer_id).*p.layer.cp_J_kgK(layer_id),[],1);
Cint = p.area_m2*dx.*rhocp;
Cplate = p.area_m2*p.plate.thickness_m.*p.plate.solid_fraction ...
    .*p.plate.rho_kg_m3.*p.plate.cp_J_kgK;
% 每条面热阻为相邻半控制体热阻之和；两端另含接触热阻。
Rface = [p.contact.R_area_m2K_W(1)+dx(1)/(2*kcell(1)); ...
    dx(1:end-1)./(2*kcell(1:end-1))+dx(2:end)./(2*kcell(2:end)); ...
    p.contact.R_area_m2K_W(2)+dx(end)/(2*kcell(end))]/p.area_m2;
g = 1./Rface;
N = n+2;
left = (1:N-1).'; right = left+1;
K = sparse([left;left;right;right],[left;right;left;right],[g;-g;-g;g],N,N);
flow_cp = p.coolant.mass_flow_kg_s(:)*p.coolant.cp_J_kgK;
ntu = p.coolant.h_W_m2K(:).*p.coolant.area_m2(:)./flow_cp;
gcool = flow_cp.*(-expm1(-ntu));
H = sparse([1;N],[1;2],gcool,N,2);
K = K+sparse([1;N],[1;N],gcool,N,N);
volume_weight = dx./reshape(p.layer.thickness_m(layer_id),[],1);
S = sparse((2:n+1).',layer_id,volume_weight,N,7);
W = sparse((1:n).',layer_id,volume_weight,n,7);
m.params = p;
m.cells_per_layer = cells_per_layer;
m.n_internal = n; m.n_state = N;
m.internal = (2:n+1).'; m.plates = [1 N];
m.layer_id = layer_id; m.dx_m = dx;
m.x_faces_m = [0;cumsum(dx)];
m.x_centers_m = m.x_faces_m(1:end-1)+dx/2;
m.layer_edges_m = [0 cumsum(p.layer.thickness_m)];
m.C_J_K = [Cplate(1);Cint;Cplate(2)];
m.C_internal_J_K = sum(Cint); m.C_plate_J_K = Cplate;
m.K_W_K = K; m.source_map = S; m.cool_map = H;
m.layer_mean_weights = W;
m.face_G_W_K = g; m.cool_G_W_K = gcool;
m.cool_flow_cp_W_K = flow_cp; m.cool_NTU = ntu;
end
