function r = thermal_ref_solve(m, e, t_s, opt, method)
%THERMAL_REF_SOLVE 独立分段恒定热源、冷却入口下的分层热瞬态求解。
% 输入m为build输出；e含edges_s(1x(S+1))、Q_layer_W(Sx7)、
% coolant_inlet_K(Sx2)、initial_K(标量或Nx1)。t_s为包含起止点的递增列。
% opt含RelTol、AbsTol_K、AbsTol_J、MaxStep_s；method为ode15s或modal。
% 输出r包含时间、温度K、热流W、能量J及审计量，均不绘图/保存/打印。
% ode15s同时积分两侧冷却热量；modal为常系数半离散系统的指数解对照。
% 分段边界处温度、累计能量连续，瞬时热源按右连续约定输出。
% 初始温度平移仅改善数值尺度；时间推进不修改输入，不使用global。
t_s = t_s(:); edges = e.edges_s(:);
validateattributes(t_s,{'double'},{'vector','real','finite','increasing'});
validateattributes(edges,{'double'},{'vector','real','finite','increasing'});
if t_s(1)~=edges(1) || t_s(end)~=edges(end)
    error('ThermalRef:TimeRange','Output times must include the experiment endpoints.');
end
nseg = numel(edges)-1; N = m.n_state;
validateattributes(e.Q_layer_W,{'double'},{'size',[nseg 7],'real','finite'});
validateattributes(e.coolant_inlet_K,{'double'},{'size',[nseg 2],'real','finite','positive'});
T0 = e.initial_K(:);
if isscalar(T0), T0 = repmat(T0,N,1); end
validateattributes(T0,{'double'},{'size',[N 1],'real','finite','positive'});
validateattributes(opt.RelTol,{'double'},{'scalar','positive','finite'});
validateattributes(opt.AbsTol_K,{'double'},{'scalar','positive','finite'});
validateattributes(opt.AbsTol_J,{'double'},{'scalar','positive','finite'});
validateattributes(opt.MaxStep_s,{'double'},{'scalar','positive','finite'});
Tref = T0(1);
t_s = unique([t_s;edges]);
Yall = zeros(numel(t_s),N+2);
y0 = [T0-Tref;0;0];
Dinv = spdiags(1./m.C_J_K,0,N,N);
A = -Dinv*m.K_W_K;
cool_selector = sparse([1;2],m.plates(:),m.cool_G_W_K,2,N);
Aaug = [A sparse(N,2);cool_selector sparse(2,2)];
stats.accepted_steps = zeros(nseg,1);
if strcmpi(method,'modal')
    isqrtC = 1./sqrt(m.C_J_K);
    D = spdiags(isqrtC,0,N,N);
    Asym = full(-D*m.K_W_K*D);
    [U,E] = eig((Asym+Asym')/2);
    lambda = diag(E);
    if any(lambda>=0)
        error('ThermalRef:NonDissipative','Positive-flow cooling must give strictly decaying thermal modes.');
    end
elseif ~strcmpi(method,'ode15s')
    error('ThermalRef:Method','Method must be ode15s or modal.');
end
for s = 1:nseg
    a = edges(s); b = edges(s+1);
    mask = t_s>=a & t_s<=b;
    tq = t_s(mask);
    f = m.source_map*e.Q_layer_W(s,:).' ...
        +m.cool_map*(e.coolant_inlet_K(s,:).'-Tref);
    offset_cool = m.cool_G_W_K.*(Tref-e.coolant_inlet_K(s,:).');
    if strcmpi(method,'ode15s')
        faug = [Dinv*f;offset_cool];
        settings = odeset('RelTol',opt.RelTol, ...
            'AbsTol',[repmat(opt.AbsTol_K,N,1);repmat(opt.AbsTol_J,2,1)], ...
            'MaxStep',opt.MaxStep_s,'Jacobian',Aaug);
        sol = ode15s(@(~,y) Aaug*y+faug,[a b],y0,settings);
        Y = deval(sol,tq).';
        stats.accepted_steps(s) = numel(sol.x)-1;
    else
        tau = (tq-a).';
        z0 = U'*(sqrt(m.C_J_K).*y0(1:N));
        u = U'*(isqrtC.*f);
        x = lambda*tau;
        phi1 = bsxfun(@rdivide,expm1(x),lambda);
        phi2 = bsxfun(@rdivide,expm1(x)-x,lambda.^2);
        z = bsxfun(@times,exp(x),z0)+bsxfun(@times,phi1,u);
        iz = bsxfun(@times,phi1,z0)+bsxfun(@times,phi2,u);
        theta = bsxfun(@times,isqrtC,U*z);
        int_theta = bsxfun(@times,isqrtC,U*iz);
        ecool = bsxfun(@plus,y0(N+1:N+2), ...
            cool_selector*int_theta+offset_cool*tau);
        Y = [theta;ecool].';
        stats.accepted_steps(s) = NaN; % 指数解不使用时间步积分。
    end
    Yall(mask,:) = Y;
    y0 = Y(end,:).';
end
r = thermal_ref_observe(m,e,t_s,Tref,Yall(:,1:N),Yall(:,N+1:N+2));
r.method = method; r.solver_options = opt; r.solver_stats = stats;
end
