function r = thermal4_solve(m,e,opt,method,keep_field)
%THERMAL4_SOLVE 相同输入下推进全阶/降阶线性热系统并形成公共观测。
% m为build输出（modal路径另需prepare_modal）；e为case输出；opt沿用阶段3。
% method='ode15s'或'modal'。keep_field逻辑值，是否重构并保存完整厚度场。
% 输出r：时间s、温度K、热流W、能量J；数组按时间为行。输入右连续。
% 附加积分状态为两侧累计冷却热和累计输入，不以输入减储能替代冷却。
% 保留负热流；无绘图、保存、打印、global；求解失败直接抛错。
if nargin<5, keep_field = true; end
N = m.n_state; t = e.t_s(:); nt = numel(t);
if strcmp(e.initial_mode,'uniform')
    z0 = zeros(N,1);
elseif strcmp(e.initial_mode,'steady100')
    ui = zeros(9,1); ui(5) = 100;
    z0 = -(m.A\(m.B*ui));
else
    error('Thermal4:Initial','Unsupported initial mode.');
end
initial = z0;
y0 = [z0;zeros(3,1)]; Y = zeros(nt,N+3);
Uall = zeros(nt,9); analytic_input = zeros(nt,1);
steps = zeros(numel(e.omega),1);
timer = tic;
for s = 1:numel(e.omega)
    a = e.edges_s(s); b = e.edges_s(s+1);
    mask = t>=a & t<=b; tq = t(mask); tau = (tq-a)';
    u = e.u0(s,:)'; uc = e.uc(s,:)'; omega = e.omega(s);
    if strcmp(method,'ode15s')
        settings = odeset('RelTol',opt.RelTol,'AbsTol', ...
            [repmat(opt.AbsTol_K,N,1);repmat(opt.AbsTol_J,3,1)], ...
            'MaxStep',min(opt.MaxStep_s,b-a),'Jacobian',m.Aaug);
        f0 = m.Baug*u; fc = m.Baug*uc;
        sol = ode15s(@(tt,yy) m.Aaug*yy+f0+fc*cos(omega*(tt-a)),[a b],y0,settings);
        Ys = deval(sol,tq)'; steps(s) = numel(sol.x)-1;
    elseif strcmp(method,'modal')
        lam = m.modal_lambda; V = m.modal_V;
        z = m.modal_W*y0(1:N); b0 = m.modal_B*u; bc = m.modal_B*uc;
        x = lam*tau; ex = exp(x);
        p1 = expm1(x)./lam; p2 = (expm1(x)-x)./(lam.^2);
        if omega==0
            pc = p1; ic = p2; intcos = tau;
        else
            % 复指数卷积与积分，在小t用expm1减少相减损失。
            iw = 1i*omega;
            pc = real((expm1(iw*tau)-expm1(x))./(iw-lam));
            ic = real((expm1(iw*tau)/iw-p1)./(iw-lam));
            intcos = sin(omega*tau)/omega;
        end
        state = V*(ex.*z+p1.*b0+pc.*bc);
        istate = V*(p1.*z+p2.*b0+ic.*bc);
        iu = u*tau+uc*intcos;
        ecool = y0(N+1:N+2)+m.O(7:8,:)*istate+m.P(7:8,:)*iu;
        ein = y0(N+3)+sum(iu(1:7,:),1);
        Ys = [state;ecool;ein]'; steps(s) = NaN;
    else
        error('Thermal4:Method','Use ode15s or modal.');
    end
    Y(mask,:) = Ys; y0 = Ys(end,:)';
    % 后一段覆盖事件点，保证输入及代数重构右连续。
    Uall(mask,:) = (u+uc*cos(omega*tau))';
    elapsed = max(0,min(t,b)-a);
    if omega==0, intc = elapsed; else, intc = sin(omega*elapsed)/omega; end
    analytic_input = analytic_input+sum(u(1:7))*elapsed+sum(uc(1:7))*intc;
end
Z = Y(:,1:N); obs = Z*m.O'+Uall*m.P';
dz = Z*m.A'+Uall*m.B';
denergy = (Z-initial')*m.C_energy_J_K;
r = struct('name',e.name,'kind',m.kind,'method',method,'t_s',t, ...
    'state_theta_K',Z,'input',Uall,'solver_steps',steps);
r.T_internal_mean_K = obs(:,1)+m.Tref_K;
r.T_CCL_mean_K = obs(:,2)+m.Tref_K;
r.T_plate_K = obs(:,3:4)+m.Tref_K;
r.Q_to_plate_W = obs(:,5:6); r.Q_cool_W = obs(:,7:8);
r.T_cool_out_K = obs(:,9:10)+m.Tref_K;
r.T_cool_in_K = Uall(:,8:9)+m.Tref_K;
r.Q_input_W = sum(Uall(:,1:7),2);
r.E_input_J = Y(:,N+3); r.E_input_analytic_J = analytic_input;
r.E_cool_side_J = Y(:,N+1:N+2); r.E_cool_J = sum(r.E_cool_side_J,2);
r.delta_E_solid_J = denergy;
r.energy_residual_J = r.E_input_J-r.E_cool_J-denergy;
r.input_integral_error_J = r.E_input_J-analytic_input;
r.total_balance_residual_W = dz*m.C_energy_J_K-r.Q_input_W+sum(r.Q_cool_W,2);
r.delta_E_internal_J = m.full.C_internal_J_K*(Z-initial')*m.O(1,:)';
r.storage_internal_W = dz*m.O(1,:)'*m.full.C_internal_J_K;
r.internal_balance_residual_W = r.storage_internal_W-r.Q_input_W+sum(r.Q_to_plate_W,2);
r.plate_balance_residual_W = (dz*m.O(3:4,:)').*m.full.C_plate_J_K-r.Q_to_plate_W+r.Q_cool_W;
r.elapsed_common_output_s = toc(timer);
r.T_K = [];
if keep_field
    r.T_K = Z*m.R'+Uall*m.D'+m.Tref_K;
end
end
