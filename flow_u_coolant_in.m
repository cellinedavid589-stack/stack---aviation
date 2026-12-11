function [Q_x, Q_in, delt_P_stack, info] = flow_u_coolant_in(Q_coolant_in, solver_options)
% solver_options.single_stack (logical, default false) uses one independent
% stack and a fixed inlet flow. Q_coolant_in is L/min; outputs kg/s and Pa.
% info.distribution is rebuilt at the final Q_in iterate, even on an
% iteration-limit exit, and includes Re and separated channel losses.
% converged retains the existing velocity-correction criterion; pressure
% residual warnings remain separately reported. Output occurs only if verbose.
%% 计算共用进气歧管 U型：冷却液侧
% 输入参数说明：Q_coolant_in 为入口体积流量 L/min（旧入口单位）；输出 kg/s。
% 输出参数说明：q_x 每片单电池内的冷却液质量流量 kg/s；q_in 沿着流动方向歧管的质量流量

%%  第1步：对变量进行初始化
% 获取/返回Stack的运行参数
global n_coolant coolant_dens coolant_visc Lx_co nch_co width_co height_co 
% 子模型相关全局参数
global rx_l rx_f rx_in rx_out rml_in rml_out rmf_in rmf_out
global DH_x deq_x nc Ax 
global DH_in DH_out Le deq_in deq_out ratio_S_x ratio_S_out M_in M_out

if nargin < 2 || isempty(solver_options)
    solver_options = struct();
end
if ~isfield(solver_options, 'tolerance')
    solver_options.tolerance = 1.0e-6;
end
if ~isfield(solver_options, 'max_iterations')
    solver_options.max_iterations = 10000;
end
if ~isfield(solver_options, 'verbose')
    solver_options.verbose = true;
end
if ~isfield(solver_options, 'residual_warning_limit'), solver_options.residual_warning_limit = 1.0; end
validateattributes(solver_options.tolerance, {'numeric'}, {'scalar','real','finite','positive'}, mfilename, 'solver_options.tolerance');
validateattributes(solver_options.max_iterations, {'numeric'}, {'scalar','real','finite','integer','positive'}, mfilename, 'solver_options.max_iterations');
validateattributes(solver_options.verbose, {'logical','numeric'}, {'scalar'}, mfilename, 'solver_options.verbose');
validateattributes(solver_options.residual_warning_limit, {'numeric'}, {'scalar','real','finite','nonnegative'}, mfilename, 'solver_options.residual_warning_limit');
solver_options.verbose = logical(solver_options.verbose);
single_stack = isfield(solver_options,'single_stack') && solver_options.single_stack;
share = 2-double(single_stack);

Le=4.3e-3;                        %  相邻歧管间隔长度   m
nc=nch_co;                        %  每个双极板的流道个数
width_x=width_co(1);              %  coolant流道的宽度 m
height_x=height_co(1);            %  coolant流道的高度 m
width_in=width_co(2);             %  coolant进气歧管的宽度 m
height_in=height_co(2);           %  coolant进气歧管的高度 m
width_out=width_co(3);            %  coolant出气歧管的宽度 m
height_out=height_co(3);          %  coolant出气歧管的高度 m
%P_exit=0.0;                      %  排气侧压力 
ERR=nan(solver_options.max_iterations+1,1); % 误差
ERR(1)=1;
e_limit=solver_options.tolerance; % 误差限值

Ax=width_x*height_x;              %  coolant流道的截面积 m2
DH_x=2*Ax/(width_x+height_x);     %  coolant流道的水力学直径 m（计算雷诺数）
M_in=width_in*height_in;          %  coolant进气歧管的截面积   m2
M_out=width_out*height_out;       %  coolant排气歧管的截面积   m2
DH_in=2*M_in/(width_in+height_in);       %  进气歧管的水力学直径 m
DH_out=2*M_out/(width_out+height_out);   %  排气歧管的水力学直径 m
ratio_S_x=M_in/(nc*Ax);                  %  进气歧管截面积/双极板总截面积
ratio_S_xin_local=M_in/(nc*Ax);          %  局部阻力面积比按冷却液几何显式传入
ratio_S_xout_local=M_out/(nc*Ax);
ratio_S_out=M_in/M_out;                  %  进气歧管截面积/排气歧管截面积
deq_in=1.3*M_in^0.625/(pi*DH_in)^0.25;   %  进气歧管的当量直径 m（计算压损）
deq_out=1.3*M_out^0.625/(pi*DH_out)^0.25;%  排气歧管的当量直径 m（计算压损）
deq_x=1.3*Ax^0.625/nthroot(pi*DH_x,4);       %  双极板流道当量直径 m（计算压损）

%% 计算冷却液的相关物性参数
Q_coolant=Q_coolant_in/60000*coolant_dens;             % 电堆进口冷却液的体积流量 m3/s
Q_x=zeros(n_coolant,1);                   %  每个电池单元的质量流量 kg/s
Q_in=zeros(n_coolant,1);                  %  每段进气歧管的质量流量 kg/s
Q_out=zeros(n_coolant,1);                 %  每段排气歧管的质量流量 kg/s
u_x=zeros(n_coolant,1);                   %  每个双极板流道的流速
u_out=zeros(n_coolant,1);                 %  每段排气歧管的流速 
u_in=zeros(n_coolant+1,1);                  %  每段进气歧管的流速 
Re_x=zeros(n_coolant,1);                  %  每个双极板流道的雷诺数
Re_out=zeros(n_coolant,1);                %  每段排气歧管的雷诺数
Re_in=zeros(n_coolant,1);                 %  每段进气歧管的雷诺数

a_factor=ones(n_coolant,1);               %  每个双极板的配流不均匀性系数
itest=0;                                  %  test

%% 计算双极板内单相流压降函数拟合系数A、B以及其余阻力系数
A=7516;  % 过渡桥到活化区的压降以及活化区到过渡桥
B=8.587e+04;                % 双极板内转弯以及摩擦阻力系数Au_x^2.0+Bu_x
        
rx_in=zeros(n_coolant,1);                 %  双极板流道的进口局部压降损失系数
rx_out=zeros(n_coolant,1);                %  双极板流道的出口局部压降损失系数
f_f_x=zeros(n_coolant,1);
f_f_in=zeros(n_coolant,1);                %  进气歧管的摩擦系数
f_f_out=zeros(n_coolant,1);               %  排气歧管的摩擦系数
rml_in=zeros(n_coolant,1);                %  进气歧管的局部压降损失系数
rml_out=zeros(n_coolant,1);               %  排气歧管的局部压降损失系数

P_out=zeros(n_coolant,1);                 %  每段排气歧管的压力
P_inlet=zeros(n_coolant,1);               %  每段进气歧管的压力
delt_P_stack = 0;                         %  电堆内coolant流道的整体压降
delt_P_x=zeros(n_coolant,1);              %  每个双极板的压力损失
delt_P_x_f=zeros(n_coolant,1);            %  每个双极板流场内的流动摩擦压力损失
%delt_P_x_u=zeros(n_coolant,1);            %  每个双极板由于氧气消耗的动量压降
delt_P_x_l=zeros(n_coolant,1);            %  每个双极板内的的进出口局部压力损失
delt_P_out=zeros(n_coolant,1);            %  每段排气歧管的压力损失  
delt_P_out_f=zeros(n_coolant,1);          %  每段排气歧管的流动摩擦压力损失
delt_P_out_l=zeros(n_coolant,1);          %  每段排气歧管的局部压力降压力损失
delt_P_in=zeros(n_coolant,1);             %  每段进气歧管的压力损失
delt_P_in_f=zeros(n_coolant,1);           %  每段进气歧管的流动摩擦压力损失
delt_P_in_l=zeros(n_coolant,1);           %  每段进气歧管的局部压力降压力损失
loop_P=zeros(n_coolant-1,1);              %  每个相邻闭式回路中的能量守恒压力误差（r水管阻力计算）
delt_p_uin=zeros(n_coolant,1);
delt_p_uout=zeros(n_coolant,1);
delt_p_ux=zeros(n_coolant,1);

rx_l=zeros(n_coolant,1);    % 每个双极板流场内的局部阻力损失系数 u^2
rx_f=zeros(n_coolant,1);    % 每个双极板流场内的摩擦阻力损失系数 u
rx_in=zeros(n_coolant,1);   % 每个双极板进口分流的局部阻力损失系数 u^2
rx_out=zeros(n_coolant,1);  % 每个双极板出口汇流的局部阻力损失系数 u^2
rml_in=zeros(n_coolant,1);  % 每个歧管节点处的分流局部阻力损失系数 u^2
rml_out=zeros(n_coolant,1); % 每个歧管节点处的汇流局部阻力损失系数 u^2
rmf_in=zeros(n_coolant,1);  % 每级歧管内的摩擦阻力损失系数 u^2
rmf_out=zeros(n_coolant,1); % 每级歧管内的摩擦阻力损失系数 u^2

J=zeros(n_coolant-1,n_coolant);
delt_u=zeros(n_coolant,1);
u_new=zeros(n_coolant,1);

%% 第2步：猜测的每个燃料电池的质量流量、参考点压降
% Step 2: Initial guess of cell flow rates and a reference inlet pressured 
Sum_a_factor=a_factor(n_coolant);
for i=n_coolant-1:-1:1
    a_factor(i)=a_factor(i+1)*1.0001;
    Sum_a_factor=Sum_a_factor+a_factor(i);
end
Q_in(1) = Q_coolant;
for i=1:n_coolant
   Q_x(i)=Q_coolant/share*a_factor(i)/Sum_a_factor;  % 共用进气歧管时每级进口歧管之间有两片电池
end
Q_in(n_coolant)=share*Q_x(n_coolant);
for i=n_coolant-1:-1:1
   Q_in(i)=Q_in(i+1)+share*Q_x(i);
end

numerical_failure_detected = false;

while ERR(itest+1)>=e_limit && itest < solver_options.max_iterations
    itest=itest+1;
%% 第3步：计算进排气歧管的流量、速度、雷诺数
% Step 3: Calculate flow rates and linear velocity in manifolds and Reynolds numbers
% 初始化
for i=1:n_coolant
    Q_x(i)=0.0;
    Q_out(i)=0.0;
end
% 计算最后一段电池的进出口分歧管处的质量流量 kg/s
Q_x(n_coolant)=Q_in(n_coolant)/share;
Q_out(n_coolant)=Q_x(n_coolant);
% 计算其余各段电池的进出口分歧管处的质量流量 kg/s
for i=n_coolant-1:-1:1
   Q_x(i)=(Q_in(i)-Q_in(i+1))/share;
   Q_out(i)=Q_out(i+1)+Q_x(i);   % 共用进气歧管时均等分为两个排气歧管
end   
% 计算各电池单元双极板内部以及进出口分歧管处的湿空气流速 m/s
for i=1:n_coolant
   u_x(i)=Q_x(i)/coolant_dens/(nc*Ax);             % 第i级双极板进口流速 m/s
   u_in(i)=Q_in(i)/coolant_dens/M_in;
   u_out(i)=Q_out(i)/coolant_dens/M_out;     
end
%% 计算各电池单元双极板内部以及进出口分歧管处的雷诺数 Re
% 计算各段进气歧管处的摩擦系数 f_f_in
% 计算各段出气气歧管处的摩擦系数 f_f_out
% 计算各双极板内进出口的局部压降系数 f_l_x
for i=1:n_coolant
   Re_x(i)=u_x(i)*coolant_dens*DH_x*1.0/coolant_visc; 
   Re_in(i)=u_in(i)*coolant_dens*DH_in*1.0/coolant_visc;    
   Re_out(i)=u_out(i)*coolant_dens*DH_out*1.0/coolant_visc;
   f_f_x(i)=calculate_friction_co(Re_x(i));  
   f_f_in(i)=calculate_friction_co(Re_in(i));               
   f_f_out(i)=calculate_friction_co(Re_out(i));
end
% 计算各段进出口进气歧管处的局部压降系数 
for i=1:n_coolant-1
    rml_in(i+1)=share*abs(calculate_R_s_in(Q_in(i+1)/Q_in(i)));
    rml_out(i+1)=abs(calculate_R_s_out(Q_out(i+1)/Q_out(i), ratio_S_xout_local));
    rx_in(i)=abs(calculate_R_c_in(Q_in(i+1)/Q_in(i), ratio_S_xin_local))*(u_in(i)/u_x(i))^2.0;
    rx_out(i)=abs(calculate_R_c_out(Q_out(i+1)/Q_out(i), ratio_S_xout_local))*(u_out(i)/u_x(i))^2.0;
    rmf_in(i)=f_f_in(i)*Le/DH_in;
    rmf_out(i)=f_f_out(i)*Le/DH_out;
end
rml_in(1)=0;
rml_out(1)=0;
rml_in(n_coolant)=2*rml_in(n_coolant-1)^3/rml_in(n_coolant-2)^3*rml_in(n_coolant-3);
rml_out(n_coolant)=2*rml_out(n_coolant-1)^3/rml_out(n_coolant-2)^3*rml_out(n_coolant-3);  % 按照比例系数进行简单估算

%% 第4步：计算各双极板内的压力降
% Step 4: Calculate total pressure loss in BPs
rx_f=B*ones(n_coolant,1);
for i=1:n_coolant
    delt_P_x_f(i)=rx_f(i)*u_x(i);
    rx_l(i)=A+0.5*coolant_dens*(rx_in(i)+rx_out(i));
    delt_P_x_l(i)=rx_l(i)*u_x(i)^2;
    delt_P_x(i)=delt_P_x_l(i)+delt_P_x_f(i);
end

%% 第5步：计算排气歧管outlet manifold的压力
% Step 5: Calculate outlet manifold pressure
   
for i=1:n_coolant
    delt_P_out_f(i)=rmf_out(i)*coolant_dens*u_out(i)^2/2.0;
    delt_P_out_l(i)=rml_out(i)*coolant_dens*u_out(i)^2/2.0;
end

for i=1:n_coolant
    delt_P_out(i)=delt_P_out_l(i)+delt_P_out_f(i);
end
P_out(n_coolant)=0;
for i=n_coolant:-1:2
    P_out(i-1)=P_out(i)+delt_P_out(i);
end

%% 第6步：计算进气歧管inlet manifold的压力
% Step 6: Calculate inlet manifold pressure
for i=1:n_coolant
    delt_P_in_f(i)=coolant_dens*rmf_in(i)*u_in(i)^2/2.0;
    delt_P_in_l(i)=coolant_dens*rml_in(i)*u_in(i)^2/2.0;           %%%%blend待补充
    delt_P_in(i)=delt_P_in_l(i)+delt_P_in_f(i);
    P_inlet(i)=delt_P_x(i); %初始化
end
P_inlet(n_coolant)=delt_P_in(n_coolant);
for i=n_coolant:-1:2
    P_inlet(i-1)=P_inlet(i)+delt_P_in(i);
end
%% 第7步：计算每个闭式回路中能量守恒式的压力误差
% Step 7: Calculate the pressure error energy balance in the closed ajacent loops
% 均表示为 u_in变量的表达式

if single_stack
[loop_P,J,delt_p_ux,delt_p_uin,delt_p_uout] = single_stack_flow_loop( ...
    u_in(1:n_coolant),coolant_dens,ratio_S_x,ratio_S_out,0, ...
    rml_in+rmf_in,rml_out+rmf_out,rx_in,rx_out,A,rx_f);
else
for i=1:n_coolant
    delt_p_ux(i)=(0.5*ratio_S_x*(u_in(i)-u_in(i+1)))^2*rx_l(i) + (0.5*ratio_S_x*(u_in(i)-u_in(i+1)))*rx_f(i);
    delt_p_uin(i)=0.5*coolant_dens*(rml_in(i)+rmf_in(i))*u_in(i)^2.0;
    delt_p_uout(i)=0.5*coolant_dens*(rml_out(i)+rmf_out(i))*(ratio_S_out/2*u_in(i))^2.0;
end

for i= 2:n_coolant
xishu=zeros(1,8);
qiujie=zeros(8,1);

xishu(1)=-(ratio_S_x/2)^2*rx_l(i-1);
xishu(2)=0.5*coolant_dens*(rml_in(i)+rmf_in(i)+(ratio_S_out/2)^2*(rmf_out(i)+rml_out(i)))+...
    (ratio_S_x/2)^2*(rx_l(i)-rx_l(i-1));
xishu(3)=(ratio_S_x/2)^2*rx_l(i);
xishu(4)=(ratio_S_x)^2*rx_l(i-1)/2;
xishu(5)=-(ratio_S_x)^2*rx_l(i)/2;
xishu(6)=-ratio_S_x/2*rx_f(i-1);
xishu(7)=ratio_S_x/2*(rx_f(i-1)+rx_f(i));
xishu(8)=-ratio_S_x/2*rx_f(i);

if i==n_coolant
    qiujie(1)=u_in(i-1)^2.0;
    qiujie(2)=u_in(i)^2.0;
    qiujie(3)=0;
    qiujie(4)=u_in(i-1)*u_in(i);
    qiujie(5)=0;
    qiujie(6)=u_in(i-1);
    qiujie(7)=u_in(i);
    qiujie(8)=0;    
    loop_p(i-1)=xishu*qiujie;

    J(i-1,i-1)=xishu(1)*2*u_in(i-1)+xishu(4)*u_in(i)+xishu(6);
    J(i-1,i)=xishu(2)*2*u_in(i)+xishu(4)*u_in(i-1)+xishu(7);
else
    qiujie(1)=u_in(i-1)^2.0;
    qiujie(2)=u_in(i)^2.0;
    qiujie(3)=u_in(i+1)^2.0;
    qiujie(4)=u_in(i-1)*u_in(i);
    qiujie(5)=u_in(i)*u_in(i+1);
    qiujie(6)=u_in(i-1);
    qiujie(7)=u_in(i);
    qiujie(8)=u_in(i+1);    
    loop_p(i-1)=xishu*qiujie;                                   

    J(i-1,i-1)=xishu(1)*2*u_in(i-1)+xishu(4)*u_in(i)+xishu(6);
    J(i-1,i)=xishu(2)*2*u_in(i)+xishu(4)*u_in(i-1)+xishu(5)*u_in(i+1)+xishu(7);
    J(i-1,i+1)=xishu(3)*2*u_in(i+1)+xishu(5)*u_in(i)+xishu(8);
end
end
for i = 1:n_coolant-1
    loop_P(i)=delt_p_uin(i+1)+delt_p_uout(i+1)+delt_p_ux(i+1)-delt_p_ux(i);
end

end
    % 计算修正的歧管处的delt_u
% 带列置换的QR分解（MATLAB自动优化列顺序）
if single_stack
    % Prescribed single-stack coolant inlet: keep the first velocity fixed.
    delt_u=zeros(n_coolant,1);
    delt_u(2:end)=J(:,2:end)\loop_P;
else
[Q, R, p] = qr(J, 'econ', 'vector');  % Q: (N-1)x(N-1), R: (N-1)xN

% 计算有效秩（基于R的对角线元素）
tol = max(size(J)) * eps(norm(R, 'fro'));
rank_J = find(abs(diag(R)) > tol, 1, 'last');  % 最后一个有效秩位置

% 截断到有效秩（R_eff: rank_J x rank_J, Q_eff: (N-1)xrank_J）
R_eff = R(1:rank_J, 1:rank_J);
Q_eff = Q(:, 1:rank_J);

% 最小范数解（需处理置换顺序）
delt_u_eff = R_eff \ (Q_eff' * loop_P);  % 核心方程

% 恢复解向量到原始列顺序并补零
delt_u = zeros(n_coolant, 1);  % 结果维度 Nx1
delt_u(p(1:rank_J)) = delt_u_eff;  % 按列置换索引填充有效部分

end
%% 第8步：计算误差
% Step 8: Check convergence   
    ERR(itest+1) = max(abs(delt_u));
    if ~isfinite(ERR(itest+1))
        numerical_failure_detected = true;
        break
    end
    if single_stack && ERR(itest+1)<e_limit, delt_u(:)=0; end
    if ERR(itest+1)<1.0e-03
        for i=1:n_coolant
            u_new(i)=u_in(i)-0.05*delt_u(i);
            Q_in(i)=u_new(i)*coolant_dens*M_in;
        end
    elseif ERR(itest+1)<1.0e-04
        for i=1:n_coolant
            u_new(i)=u_in(i)-0.001*delt_u(i);
            Q_in(i)=u_new(i)*coolant_dens*M_in;
        end
    elseif ERR(itest+1)<1.0e-05
        for i=1:n_coolant
            u_new(i)=u_in(i)-0.0001*delt_u(i);
            Q_in(i)=u_new(i)*coolant_dens*M_in;
        end
    elseif ERR(itest+1)>ERR(itest)
        for i=1:n_coolant
            u_new(i)=u_in(i)-0.01*delt_u(i);
            Q_in(i)=u_new(i)*coolant_dens*M_in;
        end
    else
        for i=1:n_coolant
            u_new(i)=u_in(i)-0.1*delt_u(i);
            Q_in(i)=u_new(i)*coolant_dens*M_in;
        end
    end
end

%% 第9步：计算进气歧管inlet cmanifold、双极板、排气歧管exit的压力以及各段流量并输出
% Step 9: Calculate and output pressure decrease P_in/delt_P_x/P_out q_in/q_x 
for i=1:n_coolant
    delt_P_in_f(i)=coolant_dens*rmf_in(i)*u_in(i)^2/2.0;
    delt_P_in_l(i)=coolant_dens*rml_in(i)*u_in(i)^2/2.0;          
    delt_P_in(i)=delt_P_in_l(i)+delt_P_in_f(i);

    delt_P_out_f(i)=rmf_out(i)*coolant_dens*u_out(i)^2/2.0;
    delt_P_out_l(i)=rml_out(i)*coolant_dens*u_out(i)^2/2.0;
    delt_P_out(i)=delt_P_out_l(i)+delt_P_out_f(i);
    
end
P_inlet(1)=delt_P_x(1);
P_out(1)=0;
for i=2:n_coolant
    P_inlet(i)=P_inlet(i-1)-delt_P_in(i);
    P_out(i)=P_out(i-1)+delt_P_out(i);
end
delt_P_stack = P_inlet(1);
% 当冷却液流道设置为n+2
%Q_x(n_coolant-1)=Q_x(n_coolant-1)+Q_x(n_coolant);
%Q_x(n_coolant)=0;
%Q_in(n_coolant-1)=Q_in(n_coolant-1)+Q_in(n_coolant);
%Q_in(n_coolant)=0;

final_error = ERR(itest+1);
final_state = evaluate_coolant_final_state(Q_in);
% Rebuild returned arrays at the same final iterate used by the audit.
% In particular, a max-iteration exit may have updated Q_in after Q_x.
if final_state.valid
    Q_x=final_state.distribution.Q_cell_kg_s;
    Q_out=final_state.distribution.Q_manifold_out_kg_s;
    delt_P_stack=final_state.distribution.P_cell_inlet_gauge_Pa(1);
end
info = struct();
info.single_stack = single_stack;
info.converged = final_state.valid && isfinite(final_error) && final_error < e_limit;
info.iterations = itest;
info.final_error = final_error;
info.tolerance = e_limit;
info.max_iterations = solver_options.max_iterations;
info.final_residual = final_state.residual_norm;
info.final_residual_vector = final_state.residual_vector;
info.residual_warning_limit = solver_options.residual_warning_limit;
info.residual_warning = ~isfinite(info.final_residual) || info.final_residual > info.residual_warning_limit;
info.warm_started = false;
info.fallback_to_cold = false;
info.reused = false;
info.reuse_reason = 'network_solved';
info.source_iteration = 0;
info.source_iterations = info.iterations;
info.distribution = struct( ...
    'Q_cell_kg_s',Q_x, ...
    'Q_manifold_in_kg_s',Q_in, ...
    'Q_manifold_out_kg_s',Q_out, ...
    'P_cell_inlet_gauge_Pa',P_inlet, ...
    'P_cell_outlet_gauge_Pa',P_out, ...
    'channel_dp_total_Pa',delt_P_x, ...
    'channel_dp_friction_Pa',delt_P_x_f, ...
    'channel_dp_local_Pa',delt_P_x_l, ...
    'manifold_in_dp_total_Pa',delt_P_in, ...
    'manifold_in_dp_friction_Pa',delt_P_in_f, ...
    'manifold_in_dp_local_Pa',delt_P_in_l, ...
    'manifold_out_dp_total_Pa',delt_P_out, ...
    'manifold_out_dp_friction_Pa',delt_P_out_f, ...
    'manifold_out_dp_local_Pa',delt_P_out_l);
if final_state.valid
    info.distribution=final_state.distribution;
end
if info.converged
    info.stop_reason = 'converged';
elseif numerical_failure_detected || ~isfinite(final_error)
    info.stop_reason = 'numerical_failure';
else
    info.stop_reason = 'max_iterations';
end

if solver_options.verbose
    fprintf('[coolant] final delt_u error = %.3e, final pressure residual = %.3e Pa\n',info.final_error,info.final_residual);
end
if solver_options.verbose && info.residual_warning
    fprintf('[coolant] WARNING: final pressure residual %.3e Pa exceeds %.2f Pa\n',info.final_residual,info.residual_warning_limit);
end

function trial = evaluate_coolant_final_state(Q_in_trial)
trial = struct('valid',false,'residual_norm',NaN,'residual_vector',[]);
Q_in_trial=Q_in_trial(:);
nn=n_coolant;
if numel(Q_in_trial)~=nn || any(~isfinite(Q_in_trial)) || any(Q_in_trial<=0), return, end
Qx=zeros(nn,1); Qo=zeros(nn,1);
Qx(nn)=Q_in_trial(nn)/share; Qo(nn)=Qx(nn);
for jj=nn-1:-1:1
    Qx(jj)=(Q_in_trial(jj)-Q_in_trial(jj+1))/share;
    Qo(jj)=Qo(jj+1)+Qx(jj);
end
if any(Qx<=0) || any(Qo<=0), return, end
ux=Qx/coolant_dens/(nc*Ax);
ui=zeros(nn+1,1); ui(1:nn)=Q_in_trial/coolant_dens/M_in;
uo=Qo/coolant_dens/M_out;
Rex=ux*coolant_dens*DH_x/coolant_visc;
Rei=ui(1:nn)*coolant_dens*DH_in/coolant_visc;
Reo=uo*coolant_dens*DH_out/coolant_visc;
if any(~isfinite([Q_in_trial;Qx;Qo;ux;ui;uo;Rex;Rei;Reo])), return, end
try
    ffx=zeros(nn,1); ffi=zeros(nn,1); ffo=zeros(nn,1);
    for jj=1:nn
        ffx(jj)=calculate_friction_co(Rex(jj));
        ffi(jj)=calculate_friction_co(Rei(jj));
        ffo(jj)=calculate_friction_co(Reo(jj));
    end
    rmi=zeros(nn,1); rmo=zeros(nn,1); rxi=zeros(nn,1); rxo=zeros(nn,1); rfi=zeros(nn,1); rfo=zeros(nn,1);
    for jj=1:nn-1
        rmi(jj+1)=share*abs(calculate_R_s_in(Q_in_trial(jj+1)/Q_in_trial(jj)));
        rmo(jj+1)=abs(calculate_R_s_out(Qo(jj+1)/Qo(jj),ratio_S_xout_local));
        rxi(jj)=abs(calculate_R_c_in(Q_in_trial(jj+1)/Q_in_trial(jj),ratio_S_xin_local))*(ui(jj)/ux(jj))^2;
        rxo(jj)=abs(calculate_R_c_out(Qo(jj+1)/Qo(jj),ratio_S_xout_local))*(uo(jj)/ux(jj))^2;
        rfi(jj)=ffi(jj)*Le/DH_in;
        rfo(jj)=ffo(jj)*Le/DH_out;
    end
    rmi(nn)=2*rmi(nn-1)^3/rmi(nn-2)^3*rmi(nn-3);
    rmo(nn)=2*rmo(nn-1)^3/rmo(nn-2)^3*rmo(nn-3);
    rxf=B*ones(nn,1);
    % 与求解循环一致：入口、出口局部阻力系数相加。
    rxl=A+0.5*coolant_dens*(rxi+rxo);
if single_stack
    loop_t=single_stack_flow_loop(ui(1:nn),coolant_dens,ratio_S_x,ratio_S_out, ...
        0,rmi+rfi,rmo+rfo,rxi,rxo,A,rxf);
else
    dpux=(0.5*ratio_S_x*(ui(1:nn)-ui(2:nn+1))).^2.*rxl ...
        +(0.5*ratio_S_x*(ui(1:nn)-ui(2:nn+1))).*rxf;
    dpi=0.5*coolant_dens*(rmi+rfi).*ui(1:nn).^2;
    dpo=0.5*coolant_dens*(rmo+rfo).*(ratio_S_out/2*ui(1:nn)).^2;
    loop_t=dpi(2:nn)+dpo(2:nn)+dpux(2:nn)-dpux(1:nn-1);
end
    if any(~isfinite([ffx;ffi;ffo;rmi;rmo;rxi;rxo;rfi;rfo;rxf;rxl;loop_t])), return, end
    trial.valid=true;
    trial.residual_norm=norm(loop_t,inf);
    trial.residual_vector=loop_t;
    dx_f=B*ux;
    dx_fit=A*ux.^2;
    dx_entry=0.5*coolant_dens*rxi.*ux.^2;
    dx_exit=0.5*coolant_dens*rxo.*ux.^2;
    dx_l=dx_fit+dx_entry+dx_exit; dx=dx_f+dx_l;
    di_f=0.5*coolant_dens*rfi.*ui(1:nn).^2;
    di_l=0.5*coolant_dens*rmi.*ui(1:nn).^2;
    do_f=0.5*coolant_dens*rfo.*uo.^2;
    do_l=0.5*coolant_dens*rmo.*uo.^2;
    di=di_f+di_l; dout=do_f+do_l;
    pi_final=dx(1)-[0;cumsum(di(2:end))];
    po_final=[0;cumsum(dout(2:end))];
    trial.distribution=struct('Q_cell_kg_s',Qx, ...
        'Q_manifold_in_kg_s',Q_in_trial,'Q_manifold_out_kg_s',Qo, ...
        'P_cell_inlet_gauge_Pa',pi_final,'P_cell_outlet_gauge_Pa',po_final, ...
        'channel_dp_total_Pa',dx,'channel_dp_friction_Pa',dx_f, ...
        'channel_dp_local_Pa',dx_l,'channel_dp_fit_quadratic_Pa',dx_fit, ...
        'channel_dp_entry_Pa',dx_entry,'channel_dp_exit_Pa',dx_exit, ...
        'manifold_in_dp_total_Pa',di,'manifold_in_dp_friction_Pa',di_f, ...
        'manifold_in_dp_local_Pa',di_l,'manifold_out_dp_total_Pa',dout, ...
        'manifold_out_dp_friction_Pa',do_f,'manifold_out_dp_local_Pa',do_l, ...
        'Re_channel',Rex,'Re_manifold_in',Rei,'Re_manifold_out',Reo, ...
        'velocity_channel_m_s',ux,'velocity_manifold_in_m_s',ui(1:nn), ...
        'velocity_manifold_out_m_s',uo);
catch
    return
end
end
 end
