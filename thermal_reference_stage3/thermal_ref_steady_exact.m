function s = thermal_ref_steady_exact(p,Q_layer_W,Tin_K)
%THERMAL_REF_STEADY_EXACT 均匀逐层热源的连续稳态解析解，用于独立核对。
% 输入p参数结构、Q_layer_W(1x7,W)、Tin_K(1x2,K)；输出分流W、
% 板温/表面温度/层体积平均温度K及内部热容加权平均温度K。
% 它仅作稳态离散检查，不是方案一的瞬态准稳态重构，不参与时间推进。
validateattributes(Q_layer_W,{'double'},{'vector','numel',7,'real','finite'});
validateattributes(Tin_K,{'double'},{'vector','numel',2,'positive','finite'});
Q = Q_layer_W(:).'; Tin = Tin_K(:).';
Rlayer = p.layer.thickness_m./p.layer.k_W_mK/p.area_m2;
Fcp = p.coolant.mass_flow_kg_s*p.coolant.cp_J_kgK;
G = Fcp.*(-expm1(-p.coolant.h_W_m2K.*p.coolant.area_m2./Fcp));
Rcontact = p.contact.R_area_m2K_W/p.area_m2;
Rext = 1./G+Rcontact;
Rright = Rext(2)+sum(Rlayer)-cumsum(Rlayer)+Rlayer/2;
ql = (Tin(2)-Tin(1)+sum(Q.*Rright))/(sum(Rext)+sum(Rlayer));
qr = sum(Q)-ql;
s.Q_to_plate_W = [ql qr];
s.T_plate_K = Tin+[ql qr]./G;
s.T_surface_K = s.T_plate_K+[ql qr].*Rcontact;
Tface = s.T_surface_K(1); cumulative_Q = 0;
s.T_layer_mean_K = zeros(1,7);
for k = 1:7
    % 区间内T为二次函数；积分平均包含-Q*R/6，不能只取层中心值。
    s.T_layer_mean_K(k) = Tface+(ql-cumulative_Q)*Rlayer(k)/2-Q(k)*Rlayer(k)/6;
    Tface = Tface+(ql-cumulative_Q)*Rlayer(k)-Q(k)*Rlayer(k)/2;
    cumulative_Q = cumulative_Q+Q(k);
end
C = p.area_m2*p.layer.thickness_m.*p.layer.rho_kg_m3.*p.layer.cp_J_kgK;
s.T_internal_mean_K = sum(C.*s.T_layer_mean_K)/sum(C);
s.T_CCL_mean_K = s.T_layer_mean_K(5);
s.T_cool_out_K = Tin+[ql qr]./Fcp;
s.right_boundary_residual_K = Tface-s.T_surface_K(2);
end
