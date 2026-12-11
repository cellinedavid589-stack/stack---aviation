function r = thermal_ref_observe(m,e,t_s,Tref,theta,ecool)
%THERMAL_REF_OBSERVE 从求解状态形成温度、热流及独立能量账本。
% 输入theta为ntxN温度相对Tref的偏差K；ecool为ntx2已积分冷却热J。
% 输出r的时间序列均按行存放；Q_to_plate正表示内部组件流向板，
% Q_cool正表示板流向水。负热流保留；累计输入直接由热源时间表积分。
% 无绘图、保存、打印或状态推进；initial温度不要求等于冷却入口。
nt = numel(t_s); N = m.n_state;
Q = zeros(nt,7); Tin = zeros(nt,2); ein = zeros(nt,1);
for s = 1:numel(e.edges_s)-1
    a = e.edges_s(s); b = e.edges_s(s+1);
    mask = t_s>=a & t_s<b;
    if s==numel(e.edges_s)-1, mask = t_s>=a & t_s<=b; end
    Q(mask,:) = repmat(e.Q_layer_W(s,:),sum(mask),1);
    Tin(mask,:) = repmat(e.coolant_inlet_K(s,:),sum(mask),1);
    ein = ein+sum(e.Q_layer_W(s,:))*max(0,min(t_s,b)-a);
end
face = bsxfun(@times,theta(:,1:end-1)-theta(:,2:end),m.face_G_W_K.');
qplate = [-face(:,1) face(:,end)];
qcool = bsxfun(@times,theta(:,m.plates)+Tref-Tin,m.cool_G_W_K.');
T0 = e.initial_K(:);
if isscalar(T0), T0 = repmat(T0,N,1); end
delta = bsxfun(@minus,theta,T0.'-Tref);
de_internal = delta(:,m.internal)*m.C_J_K(m.internal);
de_plate = bsxfun(@times,delta(:,m.plates),m.C_plate_J_K);
f = Q*m.source_map'+(Tin-Tref)*m.cool_map';
dtheta = bsxfun(@rdivide,-theta*m.K_W_K'+f,m.C_J_K.');
rate_internal = dtheta(:,m.internal)*m.C_J_K(m.internal);
rate_plate = bsxfun(@times,dtheta(:,m.plates),m.C_plate_J_K);
r.name = e.name; r.t_s = t_s; r.Tref_K = Tref;
r.theta_K = theta; r.T_K = theta+Tref;
r.T_internal_mean_K = Tref+theta(:,m.internal)*m.C_J_K(m.internal)/m.C_internal_J_K;
r.T_layer_mean_K = Tref+theta(:,m.internal)*m.layer_mean_weights;
r.T_CCL_mean_K = r.T_layer_mean_K(:,5);
r.T_plate_K = r.T_K(:,m.plates);
r.Q_layer_W = Q; r.Q_input_W = sum(Q,2);
r.Q_to_plate_W = qplate; r.Q_cool_W = qcool;
r.T_cool_in_K = Tin;
r.T_cool_out_K = Tin+bsxfun(@rdivide,qcool,m.cool_flow_cp_W_K.');
r.T_surface_K = r.T_plate_K+bsxfun(@times,qplate,m.params.contact.R_area_m2K_W/m.params.area_m2);
r.E_input_J = ein; r.E_cool_side_J = ecool; r.E_cool_J = sum(ecool,2);
r.delta_E_internal_J = de_internal; r.delta_E_plate_J = de_plate;
r.delta_E_solid_J = de_internal+sum(de_plate,2);
r.energy_residual_J = ein-r.E_cool_J-r.delta_E_solid_J;
r.internal_balance_residual_W = rate_internal-r.Q_input_W+sum(qplate,2);
r.plate_balance_residual_W = rate_plate-qplate+qcool;
r.total_balance_residual_W = rate_internal+sum(rate_plate,2)-r.Q_input_W+sum(qcool,2);
end
