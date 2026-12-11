function m = thermal_shared_build(p,b)
%THERMAL_SHARED_BUILD Assemble N internals and N+1 physical boards once.
% p: thermal_shared_parameters; b: enabled, positive N+1 kg/s, scalar cp
% J/(kg K), common inlet K. Outputs sparse A(s^-1), B(K/J), U(s^-1),
% interface maps J_L/J_R(W/K), D_L/D_R, with z=T-p.Tref_K and
% zdot=A*z+B*Q+U*(Tin-Tref). No whole-system state, globals or I/O.
% Reuses ONLY prototype internal rate and interface maps, never board rows.
n = p.n; ns = p.n_state; ib = (1:2:ns)'; im = (2:2:ns)';
validateattributes(b.m_dot_kg_s,{'double'},{'vector','numel',n+1,'real','finite','positive'});
validateattributes(b.cp_J_kgK,{'double'},{'scalar','real','finite','positive'});
validateattributes(b.T_in_K,{'double'},{'scalar','real','finite','positive'});
validateattributes(b.enabled,{'logical'},{'scalar'});
m.A = sparse(ns,ns); m.B = sparse(ns,n);
m.J_L = sparse(n,ns); m.J_R = sparse(n,ns); m.CCL_T = sparse(n,ns);
for i = 1:n
    ids = 2*i-1:2*i+1;
    m.A(im(i),ids) = p.local.rate_T_s_inv;
    m.B(im(i),i) = p.local.rate_Q_K_J;
    m.J_L(i,ids) = p.local.flux_T_W_K(1,:);
    m.J_R(i,ids) = p.local.flux_T_W_K(2,:);
    m.CCL_T(i,ids) = p.local.ccl_T;
end
m.D_L = speye(n)*p.local.flux_Q(1); m.D_R = speye(n)*p.local.flux_Q(2);
m.CCL_Q = speye(n)*p.local.ccl_Q_K_W;
% Rows are boards B0..BN: left interface of cell i goes to B(i-1),
% right interface goes to B(i). Interior rows receive two different faces.
m.plate_from_left_T = [sparse(1,ns);m.J_R];
m.plate_from_right_T = [m.J_L;sparse(1,ns)];
m.plate_from_left_Q = [sparse(1,n);m.D_R];
m.plate_from_right_Q = [m.D_L;sparse(1,n)];
F = m.plate_from_left_T+m.plate_from_right_T;
D = m.plate_from_left_Q+m.plate_from_right_Q;
m.flow_cp_W_K = b.m_dot_kg_s(:)*b.cp_J_kgK;
m.G_W_K = zeros(n+1,1);
if b.enabled
    m.G_W_K = m.flow_cp_W_K.*(-expm1(-p.h_W_m2K*p.coolant_area_m2./m.flow_cp_W_K));
end
m.cool_T = sparse(1:n+1,ib,m.G_W_K,n+1,ns);
m.A(ib,:) = (F-m.cool_T)/p.C_B_J_K;
m.B(ib,:) = D/p.C_B_J_K;
m.U = sparse(ib,ones(n+1,1),m.G_W_K/p.C_B_J_K,ns,1);
m.im = im; m.ib = ib; m.C_J_K = p.C_J_K; m.Tref_K = p.Tref_K;
end
