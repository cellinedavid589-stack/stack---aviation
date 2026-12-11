function [Q_x, Q_in, delt_P_stack, info] = flow_u_air_in(P_inlet_ca, solver_options)
% solver_options.single_stack (logical, default false) removes mirror flow
% and its junction multiplier; Pa input, N-by-1 kg/s outputs, Pa pressure drop.
%% 计算U型，阴极侧，空气侧，共用进气歧管
% 输入参数说明: P_inlet 阴极侧进口压力 Pa
% 输出参数说明：q_x 每片单电池内阳极氢气的质量流量 kg/s, Q_in 每级进气歧管的入口流量 kg/s；
% 输出参数说明：P_in 每级进气歧管的口压力 Pa，delt_P_x 每级流场板内的压力降 Pa，
% 输出参数说明：St_a 每级单电池的化学当量比

%%  第1步：对变量进行初始化
format longE
% 获取/返回Stack的运行参数
global i_current A_act RH_cathode Stoich_air_in T_cell P_sat_in Stoich_air nch_gas width_ca height_ca 
global P_inlet_air RH_cathode
% 子模型相关全局参数
global n nc Ax M_out Mix_dens Mix_visc water_visc ratio_S_xin ratio_S_out Qrxn ratio_S_xout
global rx rx_l rx_f rx_in rx_out rml_in rml_out rmf_in rmf_out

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
if ~isfield(solver_options, 'initial_Q_in'), solver_options.initial_Q_in = []; end
if ~isfield(solver_options, 'use_warm_start'), solver_options.use_warm_start = true; end
if ~isfield(solver_options, 'fix_inlet_flow'), solver_options.fix_inlet_flow = false; end
if ~isfield(solver_options, 'inlet_mass_flow_temperature_K'), solver_options.inlet_mass_flow_temperature_K = []; end
if ~isfield(solver_options, 'residual_warning_limit'), solver_options.residual_warning_limit = 1.0; end
validateattributes(solver_options.tolerance, {'numeric'}, {'scalar','real','finite','positive'}, mfilename, 'solver_options.tolerance');
validateattributes(solver_options.max_iterations, {'numeric'}, {'scalar','real','finite','integer','positive'}, mfilename, 'solver_options.max_iterations');
validateattributes(solver_options.verbose, {'logical','numeric'}, {'scalar'}, mfilename, 'solver_options.verbose');
validateattributes(solver_options.use_warm_start, {'logical','numeric'}, {'scalar'}, mfilename, 'solver_options.use_warm_start');
validateattributes(solver_options.fix_inlet_flow, {'logical','numeric'}, {'scalar'}, mfilename, 'solver_options.fix_inlet_flow');
if ~isempty(solver_options.inlet_mass_flow_temperature_K)
    validateattributes(solver_options.inlet_mass_flow_temperature_K, {'numeric'}, ...
        {'scalar','real','finite','positive'}, mfilename, ...
        'solver_options.inlet_mass_flow_temperature_K');
end
validateattributes(solver_options.residual_warning_limit, {'numeric'}, {'scalar','real','finite','nonnegative'}, mfilename, 'solver_options.residual_warning_limit');
solver_options.verbose = logical(solver_options.verbose);
single_stack = isfield(solver_options,'single_stack') && solver_options.single_stack;
share = 2-double(single_stack);
solver_options.use_warm_start = logical(solver_options.use_warm_start);
solver_options.fix_inlet_flow = logical(solver_options.fix_inlet_flow);

Le=4.3e-3;                        %  相邻歧管间隔长度   m
nc=nch_gas;                       %  每个双极板的流道个数
width_x=width_ca(1);              %  cathode双极板的宽度 m
rib_x=width_x+0.2e-3;             %  cathode双极板直流道间肋板间隔距离 m 
height_x=height_ca(1);            %  cathode双极板的高度 m
width_in=width_ca(2);             %  cathode进气歧管的宽度 m
height_in=height_ca(2);           %  cathode进气歧管的高度 m
width_out=width_ca(3);            %  cathode出气歧管的宽度 m
height_out=height_ca(3);          %  cathode出气歧管的高度 m
%P_exit=0.0;                      %  排气侧压力 
ERR=nan(solver_options.max_iterations+1,1); % 误差
ERR(1)=1;
e_limit=solver_options.tolerance; % 误差限值

Ax=width_x*height_x;              %  cathode双极板流道的截面积 m2
DH_x=2*Ax/(width_x+height_x);     %  cathode双极板流道的水力学直径 m（计算雷诺数）
Lx=0.254;                         %  cathode双极板流道的长度   m
M_in=width_in*height_in;          %  cathode进气歧管的截面积   m2
M_out=width_out*height_out;              %  cathode排气歧管的截面积   m2
DH_in=2*M_in/(width_in+height_in);       %  进气歧管的水力学直径 m
DH_out=2*M_out/(width_out+height_out);   %  排气歧管的水力学直径 m
ratio_S_xin=M_in/(nc*Ax);                %  进气歧管截面积/双极板总截面积
ratio_S_xout=M_out/(nc*Ax);                  %  进气歧管截面积/双极板总截面积
ratio_S_xin_local=M_in/(nc*Ax);          %  局部阻力面积比按空气侧几何显式传入
ratio_S_xout_local=M_out/(nc*Ax);
ratio_S_out=M_in/M_out;                  %  进气歧管截面积/排气歧管截面积
deq_in=1.3*M_in^0.625/(pi*DH_in)^0.25;   %  进气歧管的当量直径 m（计算压损）
deq_out=1.3*M_out^0.625/(pi*DH_out)^0.25;%  排气歧管的当量直径 m（计算压损）
deq_x=1.3*Ax^0.625/(pi*DH_x)^0.25;       %  双极板流道当量直径 m（计算压损）

%% 计算干空气以及湿空气相关物性参数
F=96485.3383;       % 法拉第常数 C/mol
Rg = 8314;          % 气体常数
MOL_o2=32;          % 氧气摩尔质量 g/mol
MOL_n2 =28.02;      % 氮气的摩尔质量 g/mol
MOL_air = 28.97;    % 空气的平均摩尔质量 g/mol
MOL_h2o=18.02;      % 水蒸气的摩尔质量 g/mol
P_g=P_inlet_ca-RH_cathode*P_sat_in; % 气侧分压 pa
o2_dens=P_g*0.21*MOL_o2/Rg/T_cell;                              %  氧气的密度 kg/m3
Mix_dens=(MOL_air*P_g+MOL_h2o*RH_cathode*P_sat_in)/Rg/T_cell;      %  混合湿空气气体密度  kg/m3
water_dens=970;                                                 %  液态水密度  kg/m3
Mix_visc=4.842e-7*power(T_cell,0.6392);                     % 混合湿空气气体粘性系数  kg/(m*s)
water_visc=2.414e-5*10^(247.8/(T_cell-140));                    %  液态水的气体粘性系数 kg/(m*s)

%% 计算双极板内单相流压降函数拟合系数A、B以及其余阻力系数
A=0;                       % 原始值：1703/2.7278*Mix_dens（随混合气体密度变化）
B=2728*2.7278/Mix_dens; % 摩擦阻力系数u

rx_in=zeros(n,1);               %  双极板流道的进口局部压降损失系数
rx_out=zeros(n,1);              %  双极板流道的出口局部压降损失系数
f_f_x=zeros(n,1);
f_f_in=zeros(n,1);                %  进气歧管的摩擦系数
f_f_out=zeros(n,1);               %  排气歧管的摩擦系数
rml_in=zeros(n,1);                %  进气歧管的局部压降损失系数
rml_out=zeros(n,1);               %  排气歧管的局部压降损失系数
Q_x=zeros(n,1);                   %  每个电池单元的流量
Q_in=zeros(n,1);                  %  每段进气歧管的流量
Q_out=zeros(n,1);                 %  每段排气歧管的流量
% 每级双极板流速 
u_x=zeros(n,1);                   %  平均
u_x_in=zeros(n,1);                %  进口
u_x_out=zeros(n,1);               %  出口

u_in=zeros(n+1,1);                %  每段进气歧管的流速
u_out=zeros(n,1);                 %  每段排气歧管的流速
Re_x=zeros(n,1);                  %  每个双极板流道的雷诺数
Re_in=zeros(n,1);                 %  每段进气歧管的雷诺数
Re_out=zeros(n,1);                %  每段排气歧管的雷诺数
P_out=zeros(n,1);                 %  每段排气歧管的压力
P_inlet_air=zeros(n,1);               %  每段进气歧管的压力
a_factor=ones(n,1);               %  每个双极板的配流不均匀性系数
Stoich_air = zeros(n,1);          %  每级单电池内的化学当量比
itest=0;                          %  test
delt_P_stack = 0;                 %  电堆内阴极流道的整体压降
delt_P_x=zeros(n,1);              %  每个双极板的压力损失
delt_P_x_f=zeros(n,1);            %  每个双极板内的的两相流流动摩擦压力损失
delt_P_x_u=zeros(n,1);            %  每个双极板由于氧气消耗的动量压降
delt_P_x_l=zeros(n,1);            %  每个双极板内的的进出口局部压力损失
delt_P_out=zeros(n,1);            %  每段排气歧管的压力损失  
delt_P_out_f=zeros(n,1);          %  每段排气歧管的流动摩擦压力损失
delt_P_out_l=zeros(n,1);          %  每段排气歧管的局部压力降压力损失
delt_P_in=zeros(n,1);             %  每段进气歧管的压力损失
delt_P_in_f=zeros(n,1);           %  每段进气歧管的流动摩擦压力损失
delt_P_in_l=zeros(n,1);           %  每段进气歧管的局部压力降压力损失c
loop_P=zeros(n-1,1);              %  每个相邻闭式回路中的能量守恒压力误差（r水管阻力计算）
delt_p_uin=zeros(n,1);
delt_p_uout=zeros(n,1);
delt_p_ux=zeros(n,1);

rx_l=zeros(n,1);    % 每个双极板内的两相流局部阻力损失系数 u^2
rx_f=zeros(n,1);    % 每个双极板内的两相流摩擦阻力损失系数 u
rx_in=zeros(n,1);   % 每个双极板进口分流的局部阻力损失系数 u^2
rx_out=zeros(n,1);  % 每个双极板出口汇流的局部阻力损失系数 u^2
rml_in=zeros(n,1);  % 每个歧管节点处的分流局部阻力损失系数 u^2
rml_out=zeros(n,1); % 每个歧管节点处的汇流局部阻力损失系数 u^2
rmf_in=zeros(n,1);  % 每级歧管内的摩擦阻力损失系数 u^2
rmf_out=zeros(n,1); % 每级歧管内的摩擦阻力损失系数 u^2

J=zeros(n-1,n);
delt_u=zeros(n,1);
u_new=zeros(n,1);


%% 计算通入电堆总湿空气质量流量 kg/s
% 考虑电堆工作时，单片电池内阴生成氧气、产生水蒸气的质量流量q_o2 kg/s
q_o2=i_current*A_act*MOL_o2/4000/F;     % 在工作电流密度下，单电池消耗的氧气质量流量 kg/s
q_h2o=i_current*A_act*MOL_h2o/2000/F;   % 在工作电流密度下，单电池产生的水蒸气质量流量 kg/s
Qrxn=q_o2/Mix_dens;                     % 单片电池消耗的氧气体积流量 m3/s
Q_air=Stoich_air_in*n*q_o2/(0.21*MOL_o2/(0.21*MOL_o2+0.79*MOL_n2))*share;         % 根据阴极侧的化学单量比，计算进口干空气的质量流量 kg/s（共用进气歧管*2）
P_sat_inlet_flow = P_sat_in;
T_inlet_flow = T_cell;
if ~isempty(solver_options.inlet_mass_flow_temperature_K)
    T_inlet_flow = solver_options.inlet_mass_flow_temperature_K;
    T_C_inlet_flow = T_inlet_flow-273.15;
    P_sat_inlet_flow = 10^(1.4454e-7*T_C_inlet_flow^3 ...
        -9.1837e-5*T_C_inlet_flow^2+0.02953*T_C_inlet_flow-2.1794)*101325;
end
if P_inlet_ca <= RH_cathode*P_sat_inlet_flow
    error('flow_u_air_in:InvalidHumidInletBoundary', ...
        'Cathode inlet pressure must exceed the inlet water-vapor partial pressure.');
end
Qf=Q_air*(1+MOL_h2o*RH_cathode*P_sat_inlet_flow/MOL_air/(P_inlet_ca-RH_cathode*P_sat_inlet_flow));     % 考虑入口温度与相对湿度，计算湿空气质量流量 kg/s
if isfield(solver_options,'inlet_composition')
    Qf=compute_target_inlet_mass_flow('air',i_current,P_inlet_ca, ...
        T_inlet_flow,RH_cathode,Stoich_air_in,n,A_act,solver_options.inlet_composition);
end

%% 第2步：猜测的每个燃料电池的质量流量、参考点压降
% Step 2: Initial guess of cell flow rates and a reference inlet pressured 
Sum_a_factor=a_factor(n);
for i=n-1:-1:1
    a_factor(i)=a_factor(i+1)*1.0001;
    Sum_a_factor=Sum_a_factor+a_factor(i);
end
Q_in(1) = Qf;
for i=1:n
   if solver_options.fix_inlet_flow
       Q_x(i)=Qf/share*a_factor(i)/Sum_a_factor;
   else
       Q_x(i)=(Qf-share*n*q_o2)/share*a_factor(i)/Sum_a_factor; % Legacy initialization.
   end
end
Q_in(n)=share*Q_x(n);
for i=n-1:-1:1
   Q_in(i)=Q_in(i+1)+share*Q_x(i);
end

cold_Q_in = Q_in;
warm_start_requested = solver_options.use_warm_start && ~isempty(solver_options.initial_Q_in);
warm_started = false;
fallback_to_cold = false;
if warm_start_requested
    initial_Q_in = solver_options.initial_Q_in(:);
    if numel(initial_Q_in)==n && all(isfinite(initial_Q_in)) && all(initial_Q_in>0)
        Q_in_guess = initial_Q_in*(Qf/initial_Q_in(1));
        Q_in_guess(1) = Qf;
        warm_state = evaluate_air_final_state(Q_in_guess);
        if warm_state.valid
            Q_in = Q_in_guess;
            warm_started = true;
        else
            Q_in = cold_Q_in;
            fallback_to_cold = true;
        end
    else
        Q_in = cold_Q_in;
        fallback_to_cold = true;
    end
end
Q_in_start = Q_in;
numerical_failure_detected = false;

while ERR(itest+1)>=e_limit && itest < solver_options.max_iterations
    itest=itest+1;
%% 第3步：计算进排气歧管的流量、速度、雷诺数
% Step 3: Calculate flow rates and linear velocity in manifolds and Reynolds numbers
% 初始化
for i=1:n
    Q_x(i)=0.0;
    Q_out(i)=0.0;
end
% 计算最后一段电池的进出口分歧管处的质量流量 kg/s
Q_x(n)=Q_in(n)/share;
Q_out(n)=Q_x(n)-q_o2;
% 计算其余各段电池的进出口分歧管处的质量流量 kg/s
for i=n-1:-1:1
   Q_x(i)=(Q_in(i)-Q_in(i+1))/share;
   Q_out(i)=Q_out(i+1)+Q_x(i)-q_o2;   % 共用进气歧管时均等分为两个排气歧管
end   
% 计算各电池单元双极板内部以及进出口分歧管处的湿空气流速 m/s
for i=1:n
   u_x_in(i)=Q_x(i)/Mix_dens/(nc*Ax);           % 第i级双极板进口流速 m/s
   u_x_out(i)=(Q_x(i)-q_o2)/Mix_dens/(nc*Ax);   % 第i级双极板出口流速 m/s
   u_x(i)=(u_x_in(i)+u_x_out(i))/2;             % 第i级双极板平均流速 m/s
   u_in(i)=Q_in(i)/Mix_dens/M_in;
   u_out(i)=Q_out(i)/Mix_dens/M_out;     
end
%% 计算各电池单元双极板内部以及进出口分歧管处的雷诺数 Re
% 计算各段进气歧管处的摩擦系数 f_f_in
% 计算各段出气气歧管处的摩擦系数 f_f_out
% 计算各双极板内进出口的局部压降系数 f_l_x
for i=1:n
   Re_x(i)=u_x(i)*Mix_dens*DH_x*1.0/Mix_visc; 
   Re_in(i)=u_in(i)*Mix_dens*DH_in*1.0/Mix_visc;    
   Re_out(i)=u_out(i)*Mix_dens*DH_out*1.0/Mix_visc;
   f_f_x(i)=calculate_friction_co(Re_x(i))*calculate_friction_xiu(Re_x(i),width_x/height_x);  
   f_f_in(i)=calculate_friction_co(Re_in(i))*calculate_friction_xiu(Re_in(i),width_in/height_in);               
   f_f_out(i)=calculate_friction_co(Re_out(i))*calculate_friction_xiu(Re_out(i),width_out/height_out); 
end
% 计算各段进出口进气歧管处的局部压降系数 
for i=1:n-1
    rml_in(i+1)=share*abs(calculate_R_s_in(Q_in(i+1)/Q_in(i)));
    rml_out(i+1)=abs(calculate_R_s_out(Q_out(i+1)/Q_out(i), ratio_S_xout_local));
    rx_in(i)=abs(calculate_R_c_in(Q_in(i+1)/Q_in(i), ratio_S_xin_local))*(u_in(i)/u_x_in(i))^2.0;
    rx_out(i)=abs(calculate_R_c_out(Q_out(i+1)/Q_out(i), ratio_S_xout_local))*(u_out(i)/u_x_out(i))^2.0;
    rmf_in(i)=f_f_in(i)*Le/DH_in;
    rmf_out(i)=f_f_out(i)*Le/DH_out;
end
rml_in(1)=0;
rml_out(1)=0;
% 最后一段歧管为封闭端，后续流量比 x=Q(n+1)/Q(n)=0
rmf_in(n)=f_f_in(n)*Le/DH_in;
rmf_out(n)=f_f_out(n)*Le/DH_out;
rml_in(n)=share*abs(calculate_R_s_in(0));
rml_out(n)=abs(calculate_R_s_out(0, ratio_S_xout_local));
rx_in(n)=abs(calculate_R_c_in(0, ratio_S_xin_local))*(u_in(n)/u_x_in(n))^2.0;
rx_out(n)=abs(calculate_R_c_out(0, ratio_S_xout_local))*(u_out(n)/u_x_out(n))^2.0;

%% 第4步：计算各双极板内的压力降（其中流动摩擦损失考虑两相流动，采用LM法进行计算）
% Step 4: Calculate total pressure loss in BPs
TP_mutiplier_x = zeros(n,2);               % 保存两相流乘数用于诊断输出
for i=1:n
    TP_x_tmp=TP_mutiplier(u_x(i),f_f_x(i),Re_x(i),rib_x+width_x,DH_x,q_h2o);     % 考虑两相流后的摩擦、局部乘积因子
    rx_f(i)=B*TP_x_tmp(1);
    rx_l(i)=A*TP_x_tmp(2);
    TP_mutiplier_x(i,:)=TP_x_tmp;
    delt_P_x_f(i)=rx_f(i)*u_x(i);
    delt_P_x_l(i)=rx_l(i)*u_x(i)^2+0.5*Mix_dens*(rx_in(i)*u_x_in(i)^2+rx_out(i)*u_x_out(i)^2);
    delt_P_x_u(i)=0.5*Mix_dens*(u_x_out(i)^2-u_x_in(i)^2);
    delt_P_x(i)=delt_P_x_l(i)+delt_P_x_f(i)+delt_P_x_u(i);
end

%% 第5步：计算进气歧管inlet manifold的压力
% Step 5: Calculate inlet manifold pressure
for i=1:n
    P_inlet_air(i)=0.0; %初始化
    delt_P_in_f(i)=Mix_dens*rmf_in(i)*u_in(i)^2/2.0;
    delt_P_in_l(i)=Mix_dens*rml_in(i)*u_in(i)^2/2.0;           %%%%blend待补充
    delt_P_in(i)=delt_P_in_l(i)+delt_P_in_f(i);
end
P_inlet_air(1)=P_inlet_ca-delt_P_in(1);
for i=2:n
    P_inlet_air(i)=P_inlet_air(i-1)-delt_P_in(i);
end

%% 第6步：计算排气歧管outlet manifold的压力
% Step 6: Calculate outlet manifold pressure
   
for i=1:n
    delt_P_out_f(i)=rmf_out(i)*Mix_dens*u_out(i)^2/2.0;
    delt_P_out_l(i)=rml_out(i)*Mix_dens*u_out(i)^2/2.0;
end

for i=1:n
    delt_P_out(i)=delt_P_out_l(i)+delt_P_out_f(i);
end
P_out(1)=P_inlet_air(1)-delt_P_x(1);
for i=2:n
    P_out(i)=P_out(i-1)+delt_P_out(i);
end

%% 第7步：计算每个闭式回路中能量守恒式的压力误差
% Step 7: Calculate the pressure error energy balance in the closed ajacent loops
% 均表示为u_in变量的表达式
if single_stack
[loop_P,J,delt_p_ux,delt_p_uin,delt_p_uout] = single_stack_flow_loop( ...
    u_in(1:n),Mix_dens,ratio_S_xin,ratio_S_out,Qrxn/(nc*Ax), ...
    rml_in+rmf_in,rml_out+rmf_out,rx_in,rx_out,rx_l,rx_f);
else
rx = Qrxn/nc/Ax;
for i=1:n
    delt_p_ux(i)=0.5*Mix_dens*((0.5*ratio_S_xin*(u_in(i)-u_in(i+1)))^2*rx_in(i)+(0.5*ratio_S_xin*(u_in(i)-u_in(i+1))-rx)^2*rx_out(i)-rx*(ratio_S_xin*(u_in(i)-u_in(i+1))-rx)) ...
        + rx_l(i)*(ratio_S_xin*(u_in(i)-u_in(i+1))-rx)^2/4.0 + rx_f(i)*(ratio_S_xin*(u_in(i)-u_in(i+1))-rx)/2.0;
%ux1(i)=ratio_S_x/2*(u_in(i)-u_in(i+1))-rx/2;
end
%delt_p_ux(n)=0.5*Mix_dens*((0.5*ratio_S_x*u_in(n))^2*rx_in(n)+(0.5*ratio_S_x*u_in(n)-rx)^2*rx_out(n)+rx*(ratio_S_x*u_in(n)-rx)) ...
%        + rx_l(n)*(ratio_S_x*(u_in(n)-rx))^2/4.0 + rx_f(n)*(ratio_S_x*u_in(n)-rx)/2.0;
for i = 1:n
    delt_p_uin(i)=0.5*Mix_dens*(rml_in(i)+rmf_in(i))*u_in(i)^2.0;
    delt_p_uout(i)=0.5*Mix_dens*(rml_out(i)+rmf_out(i))*(ratio_S_out/2*u_in(i)-(n-i+1)*Qrxn/M_out)^2.0;
end
for i= 1:n-1
xishu=zeros(1,10);
qiujie=zeros(10,1);
xishu_diff=zeros(1,8);

xishu(1)=0.5*Mix_dens*(rml_in(i+1)+rmf_in(i+1));
xishu(2)=-1/8*Mix_dens*(rx_in(i)-1)*ratio_S_xin^2.0;
xishu(3)=-1/4*rx_l(i);
xishu(4)=-1/2*rx_f(i);
xishu(5)=-0.5*Mix_dens*(rx_out(i)+1);
xishu(6)=0.5*Mix_dens*(rml_out(i+1)+rmf_out(i+1));
xishu(7)=1/8*Mix_dens*(rx_in(i+1)-1)*ratio_S_xin^2.0;
xishu(8)=1/4*rx_l(i+1);
xishu(9)=1/2*rx_f(i+1);
xishu(10)=0.5*Mix_dens*(rx_out(i+1)+1);
if i==n-1
    qiujie(1)=u_in(i+1)^2.0;
    qiujie(2)=(u_in(i)-u_in(i+1))^2.0;
    qiujie(3)=(ratio_S_xin*(u_in(i)-u_in(i+1))-rx)^2.0;
    qiujie(4)=(ratio_S_xin*(u_in(i)-u_in(i+1))-rx);
    qiujie(5)=(0.5*ratio_S_xin*(u_in(i)-u_in(i+1))-rx)^2.0;
    qiujie(6)=(0.5*ratio_S_out*u_in(i+1)-(n-i)*Qrxn/M_out)^2.0;
    qiujie(7)=u_in(i+1)^2.0;
    qiujie(8)=(ratio_S_xin*u_in(i+1)-rx)^2.0;
    qiujie(9)=(ratio_S_xin*u_in(i+1)-rx);
    qiujie(10)=(0.5*ratio_S_xin*u_in(i+1)-rx)^2.0;
    loop_p(i)=xishu*qiujie;
    xishu_diff(1)=xishu(2)+xishu(3)*ratio_S_xin^2.0+xishu(5)*(0.5*ratio_S_xin)^2.0;           % x2
    xishu_diff(2)=xishu(1)+xishu_diff(1)+xishu(6)*(0.5*ratio_S_out)^2.0...
        +xishu(7)+ratio_S_xin^2.0*xishu(8)+(0.5*ratio_S_xin)^2*xishu(10);                     % y2
    xishu_diff(4)=-2*xishu(2)-2*ratio_S_xin^2*xishu(3)-2*(0.5*ratio_S_xin)^2.0*xishu(5);      % xy
    xishu_diff(6)=-2*rx*ratio_S_xin*xishu(3)+ratio_S_xin*xishu(4)-ratio_S_xin*rx*xishu(5);      % x
    xishu_diff(8)=-ratio_S_out*(n-i)*Qrxn/M_out*xishu(6)-xishu_diff(6)...
        -2*ratio_S_xin*rx*xishu(8)+ratio_S_xin*xishu(9)-ratio_S_xin*rx*xishu(10);               % y
    J(i,i)=xishu_diff(1)*2*u_in(i)+xishu_diff(4)*u_in(i+1)+xishu_diff(6);
    J(i,i+1)=xishu_diff(2)*2*u_in(i+1)+xishu_diff(4)*u_in(i)+xishu_diff(8);
else
    qiujie(1)=u_in(i+1)^2.0;
    qiujie(2)=(u_in(i)-u_in(i+1))^2.0;
    qiujie(3)=(ratio_S_xin*(u_in(i)-u_in(i+1))-rx)^2.0;
    qiujie(4)=(ratio_S_xin*(u_in(i)-u_in(i+1))-rx);
    qiujie(5)=(0.5*ratio_S_xin*(u_in(i)-u_in(i+1))-rx)^2.0;
    qiujie(6)=(0.5*ratio_S_out*u_in(i+1)-(n-i)*Qrxn/M_out)^2.0;
    qiujie(7)=(u_in(i+1)-u_in(i+2))^2.0;
    qiujie(8)=(ratio_S_xin*(u_in(i+1)-u_in(i+2))-rx)^2.0;
    qiujie(9)=(ratio_S_xin*(u_in(i+1)-u_in(i+2))-rx);
    qiujie(10)=(0.5*ratio_S_xin*(u_in(i+1)-u_in(i+2))-rx)^2.0;
    loop_p(i)=xishu*qiujie;

    xishu_diff(1)=xishu(2)+xishu(3)*ratio_S_xin^2.0+xishu(5)*(0.5*ratio_S_xin)^2.0;           % x2
    xishu_diff(3)=xishu(7)+xishu(8)*ratio_S_xin^2+xishu(10)*(0.5*ratio_S_xin)^2.0;            % z2
    xishu_diff(2)=xishu(1)+xishu_diff(1)+xishu_diff(3)+xishu(6)*(0.5*ratio_S_out)^2.0;        % y2
    xishu_diff(4)=-2*xishu(2)-2*ratio_S_xin^2*xishu(3)-2*(0.5*ratio_S_xin)^2.0*xishu(5);      % xy
    xishu_diff(5)=-2*xishu(7)-2*ratio_S_xin^2*xishu(8)-2*(0.5*ratio_S_xin)^2.0*xishu(10);     % yz
    xishu_diff(6)=-2*rx*ratio_S_xin*xishu(3)+ratio_S_xin*xishu(4)-ratio_S_xin*rx*xishu(5);      % x
    xishu_diff(7)=2*rx*ratio_S_xin*xishu(8)-ratio_S_xin*xishu(9)+ratio_S_xin*rx*xishu(10);      % z
    xishu_diff(8)=-ratio_S_out*(n-i)*Qrxn/M_out*xishu(6)-xishu_diff(6)-xishu_diff(7);     % y

    J(i,i)=xishu_diff(1)*2*u_in(i)+xishu_diff(4)*u_in(i+1)+xishu_diff(6);
    J(i,i+1)=xishu_diff(2)*2*u_in(i+1)+xishu_diff(4)*u_in(i)+xishu_diff(5)*u_in(i+2)+xishu_diff(8);
    J(i,i+2)=xishu_diff(3)*2*u_in(i+2)+xishu_diff(5)*u_in(i+1)+xishu_diff(7);
end
end
for i = 1:n-1
    loop_P(i)=delt_p_uin(i+1)+delt_p_uout(i+1)+delt_p_ux(i+1)-delt_p_ux(i);
end

end
    % 计算修正的歧管处的delt_u
    % 使用 QR 求解
    if solver_options.fix_inlet_flow
        % Close the n-1 loop equations with the prescribed inlet flow.
        [Q, R] = qr(J(:,2:n), 0);
        delt_u = zeros(n,1);
        delt_u(2:n) = R\(Q'*loop_P);
    else
        [Q, R] = qr(J, 0);  % Legacy minimum-norm correction.
        delt_u = R\(Q'*loop_P);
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
        for i=1:n
            u_new(i)=u_in(i)-0.05*delt_u(i);
            Q_in(i)=u_new(i)*Mix_dens*M_in;
        end
    elseif ERR(itest+1)<1.0e-04
        for i=1:n
            u_new(i)=u_in(i)-0.00001*delt_u(i);
            Q_in(i)=u_new(i)*Mix_dens*M_in;
        end
    elseif ERR(itest+1)<1.0e-05
        for i=1:n
            u_new(i)=u_in(i)-0.0001*delt_u(i);
            Q_in(i)=u_new(i)*Mix_dens*M_in;
        end
    elseif ERR(itest+1)>ERR(itest)
        for i=1:n
            u_new(i)=u_in(i)-0.01*delt_u(i);
            Q_in(i)=u_new(i)*Mix_dens*M_in;
        end
    else
        for i=1:n
            u_new(i)=u_in(i)-0.1*delt_u(i);
            Q_in(i)=u_new(i)*Mix_dens*M_in;
        end
    end
end

%% 第9步：计算进气歧管inlet cmanifold、双极板、排气歧管exit的压力并输出
% Step 9: Calculate and output pressure decrease P_in/delt_P_x/P_out
for i=1:n
    delt_P_in_f(i)=Mix_dens*rmf_in(i)*u_in(i)^2/2.0;
    delt_P_in_l(i)=Mix_dens*rml_in(i)*u_in(i)^2/2.0;           %%%%blend待补充
    delt_P_in(i)=delt_P_in_l(i)+delt_P_in_f(i);

    delt_P_out_f(i)=rmf_out(i)*Mix_dens*u_out(i)^2/2.0;
    delt_P_out_l(i)=rml_out(i)*Mix_dens*u_out(i)^2/2.0;
    delt_P_out(i)=delt_P_out_l(i)+delt_P_out_f(i);
    
end
P_inlet_air(1)=P_inlet_ca-delt_P_in(1);
P_out(1)=P_inlet_air(1)-delt_P_x(1);
for i=2:n
    P_inlet_air(i)=P_inlet_air(i-1)-delt_P_in(i);
    P_out(i)=P_out(i-1)+delt_P_out(i);
end
delt_P_stack = P_inlet_ca-P_out(1);

%% 诊断输出：压降组成详细分析
if solver_options.verbose
half_n = round(n/2);
% 两相流乘数（最终收敛后重新计算）
for i=1:n
    TP_mutiplier_x(i,:) = TP_mutiplier(u_x(i),f_f_x(i),Re_x(i),rib_x+width_x,DH_x,q_h2o);
end

fprintf('\n=== 压降组成详细分析 ===\n');
fprintf('delt_P_stack = P_inlet_ca - P_out(1) = %.2f Pa\n', delt_P_stack);
fprintf('  (物理意义: 第1段进气歧管 + 第1片电池通道)\n');
fprintf('  = delt_P_in(1) + delt_P_x(1) = %.2f + %.2f = %.2f Pa\n', delt_P_in(1), delt_P_x(1), delt_P_in(1)+delt_P_x(1));

fprintf('\n--- 进/出口压力 ---\n');
fprintf('P_inlet_ca     = %.2f Pa (%.3f atm)\n', P_inlet_ca, P_inlet_ca/101325);
fprintf('P_inlet_air(1) = %.2f Pa (%.3f atm)\n', P_inlet_air(1), P_inlet_air(1)/101325);
fprintf('P_inlet_air(n) = %.2f Pa (%.3f atm)\n', P_inlet_air(n), P_inlet_air(n)/101325);
fprintf('P_out(1)       = %.2f Pa (%.3f atm)\n', P_out(1), P_out(1)/101325);
fprintf('P_out(n)       = %.2f Pa (%.3f atm)\n', P_out(n), P_out(n)/101325);
fprintf('进气歧管总压降 = P_inlet_ca - P_inlet_air(n) = %.2f Pa\n', P_inlet_ca - P_inlet_air(n));
fprintf('通道压降 Cell1 = P_inlet_air(1) - P_out(1) = %.2f Pa\n', P_inlet_air(1) - P_out(1));
fprintf('通道压降 Celln = P_inlet_air(n) - P_out(n) = %.2f Pa\n', P_inlet_air(n) - P_out(n));

fprintf('\n--- 通道压降分项 (delt_P_x) ---\n');
fprintf('Cell 1: friction=%.2f, local=%.2f, momentum=%.2f, total=%.2f Pa\n', ...
    delt_P_x_f(1), delt_P_x_l(1), delt_P_x_u(1), delt_P_x(1));
fprintf('Cell %d: friction=%.2f, local=%.2f, momentum=%.2f, total=%.2f Pa\n', ...
    half_n, delt_P_x_f(half_n), delt_P_x_l(half_n), delt_P_x_u(half_n), delt_P_x(half_n));
fprintf('Cell n: friction=%.2f, local=%.2f, momentum=%.2f, total=%.2f Pa\n', ...
    delt_P_x_f(n), delt_P_x_l(n), delt_P_x_u(n), delt_P_x(n));
fprintf('  sum(friction) = %.2f Pa\n', sum(delt_P_x_f));
fprintf('  sum(local)    = %.2f Pa\n', sum(delt_P_x_l));
fprintf('  sum(momentum) = %.2f Pa\n', sum(delt_P_x_u));
fprintf('  max(delt_P_x) = %.2f Pa (at cell %d)\n', max(delt_P_x), find(delt_P_x==max(delt_P_x),1));
fprintf('  min(delt_P_x) = %.2f Pa (at cell %d)\n', min(delt_P_x), find(delt_P_x==min(delt_P_x),1));
fprintf('  mean(delt_P_x)= %.2f Pa\n', mean(delt_P_x));

fprintf('\n--- 进气歧管压降分项 (delt_P_in) ---\n');
fprintf('  sum(friction) = %.2f Pa\n', sum(delt_P_in_f));
fprintf('  sum(local)    = %.2f Pa\n', sum(delt_P_in_l));
fprintf('  sum(total)    = %.2f Pa\n', sum(delt_P_in));
fprintf('  max(delt_P_in)= %.2f Pa\n', max(delt_P_in));
fprintf('  进气歧管实测总压降 = %.2f Pa\n', P_inlet_ca - P_inlet_air(n));

fprintf('\n--- 排气歧管压降分项 (delt_P_out) ---\n');
fprintf('  sum(friction) = %.2f Pa\n', sum(delt_P_out_f));
fprintf('  sum(local)    = %.2f Pa\n', sum(delt_P_out_l));
fprintf('  sum(total)    = %.2f Pa\n', sum(delt_P_out));
fprintf('  max(delt_P_out)= %.2f Pa\n', max(delt_P_out));
fprintf('  排气歧管实测压差 = P_out(n) - P_out(1) = %.2f Pa\n', P_out(n) - P_out(1));

fprintf('\n--- 两相流乘数 ---\n');
fprintf('Cell 1: TP_fric=%.4f, TP_local=%.4f\n', TP_mutiplier_x(1,1), TP_mutiplier_x(1,2));
fprintf('Cell %d: TP_fric=%.4f, TP_local=%.4f\n', half_n, TP_mutiplier_x(half_n,1), TP_mutiplier_x(half_n,2));
fprintf('Cell n: TP_fric=%.4f, TP_local=%.4f\n', TP_mutiplier_x(n,1), TP_mutiplier_x(n,2));
fprintf('  max(TP_fric) = %.4f, max(TP_local) = %.4f\n', max(TP_mutiplier_x(:,1)), max(TP_mutiplier_x(:,2)));

fprintf('\n--- 典型流速 ---\n');
fprintf('u_x(1)=%.3f m/s, u_x(n)=%.3f m/s, mean=%.3f m/s\n', u_x(1), u_x(n), mean(u_x));
fprintf('u_in(1)=%.3f m/s, u_in(n)=%.3f m/s\n', u_in(1), u_in(n));
fprintf('u_out(1)=%.3f m/s, u_out(n)=%.3f m/s\n', u_out(1), u_out(n));

fprintf('\n--- 压降组成汇总 ---\n');
total_ref = sum(delt_P_x) + sum(delt_P_in) + abs(sum(delt_P_out));
fprintf('  通道摩擦压降总和 = %.2f Pa (%.1f%%)\n', sum(delt_P_x_f), sum(delt_P_x_f)/total_ref*100);
fprintf('  通道局部压降总和 = %.2f Pa (%.1f%%)\n', sum(delt_P_x_l), sum(delt_P_x_l)/total_ref*100);
fprintf('  通道动量压降总和 = %.2f Pa (%.1f%%)\n', sum(delt_P_x_u), sum(delt_P_x_u)/total_ref*100);
fprintf('  进气歧管总压降   = %.2f Pa (%.1f%%)\n', sum(delt_P_in), sum(delt_P_in)/total_ref*100);
fprintf('  排气歧管总压降   = %.2f Pa (%.1f%%)\n', abs(sum(delt_P_out)), abs(sum(delt_P_out))/total_ref*100);
fprintf('=== 压降分析结束 ===\n\n');
end

%% 第10步：计算每片单电池的化学当量比并输出（计算单电池的电压输出需要）
% Step 10: Calculate and output St-ca
Stoich_air = Stoich_air_in*Q_x/(Qf/n/share);

final_error = ERR(itest+1);
final_state = evaluate_air_final_state(Q_in);
info = struct();
info.single_stack = single_stack;
info.converged = isfinite(final_error) && final_error < e_limit;
info.iterations = itest;
info.final_error = final_error;
info.tolerance = e_limit;
info.max_iterations = solver_options.max_iterations;
info.final_residual = final_state.residual_norm;
info.final_residual_vector = final_state.residual_vector;
info.residual_warning_limit = solver_options.residual_warning_limit;
info.residual_warning = ~isfinite(info.final_residual) || info.final_residual > info.residual_warning_limit;
info.warm_started = warm_started;
info.fallback_to_cold = fallback_to_cold;
info.warm_start_stop_reason = '';
info.warm_start_iterations = 0;
info.initial_Q_in_used = Q_in_start;
info.inlet_flow_target = Qf;
info.inlet_flow_actual = Q_in(1);
info.inlet_flow_residual = Q_in(1)-Qf;
info.fix_inlet_flow = solver_options.fix_inlet_flow;
info.inlet_mass_flow_temperature_K = T_inlet_flow;
info.inlet_mass_flow_saturation_pressure_Pa = P_sat_inlet_flow;
info.distribution = struct( ...
    'Q_cell_kg_s',Q_x, ...
    'Q_manifold_in_kg_s',Q_in, ...
    'Q_manifold_out_kg_s',Q_out, ...
    'u_x_in',u_x_in, ...
    'u_x_out',u_x_out, ...
    'u_x',u_x, ...
    'u_in',u_in, ...
    'u_out',u_out, ...
    'Re_x',Re_x, ...
    'Re_in',Re_in, ...
    'Re_out',Re_out, ...
    'u_cell_inlet_m_s',u_x_in, ...
    'u_cell_outlet_m_s',u_x_out, ...
    'u_cell_mean_m_s',u_x, ...
    'u_manifold_in_m_s',u_in(1:n), ...
    'u_manifold_out_m_s',u_out, ...
    'Re_cell',Re_x, ...
    'Re_manifold_in',Re_in, ...
    'Re_manifold_out',Re_out, ...
    'P_cell_inlet_Pa',P_inlet_air, ...
    'P_cell_outlet_Pa',P_out, ...
    'Stoich_local',Stoich_air, ...
    'channel_dp_total_Pa',delt_P_x, ...
    'channel_dp_friction_Pa',delt_P_x_f, ...
    'channel_dp_local_Pa',delt_P_x_l, ...
    'channel_dp_fitting_local_Pa',rx_l.*u_x.^2, ...
    'channel_dp_inlet_local_Pa',0.5*Mix_dens*rx_in.*u_x_in.^2, ...
    'channel_dp_outlet_local_Pa',0.5*Mix_dens*rx_out.*u_x_out.^2, ...
    'channel_dp_momentum_Pa',delt_P_x_u, ...
    'manifold_in_dp_total_Pa',delt_P_in, ...
    'manifold_in_dp_friction_Pa',delt_P_in_f, ...
    'manifold_in_dp_local_Pa',delt_P_in_l, ...
    'manifold_out_dp_total_Pa',delt_P_out, ...
    'manifold_out_dp_friction_Pa',delt_P_out_f, ...
    'manifold_out_dp_local_Pa',delt_P_out_l);
if info.converged
    info.stop_reason = 'converged';
elseif numerical_failure_detected || ~isfinite(final_error)
    info.stop_reason = 'numerical_failure';
else
    info.stop_reason = 'max_iterations';
end

if warm_started && ~info.converged
    warm_info = info;
    cold_options = solver_options;
    cold_options.use_warm_start = false;
    cold_options.initial_Q_in = [];
    [Q_x,Q_in,delt_P_stack,cold_info] = flow_u_air_in(P_inlet_ca,cold_options);
    cold_info.iterations = warm_info.iterations+cold_info.iterations;
    cold_info.warm_started = true;
    cold_info.fallback_to_cold = true;
    cold_info.warm_start_stop_reason = warm_info.stop_reason;
    cold_info.warm_start_iterations = warm_info.iterations;
    info = cold_info;
end

if solver_options.verbose
    fprintf('[air] final delt_u error = %.3e, final pressure residual = %.3e Pa\n',info.final_error,info.final_residual);
end
if info.residual_warning
    fprintf('[air] WARNING: final pressure residual %.3e Pa exceeds %.2f Pa\n',info.final_residual,info.residual_warning_limit);
end

function trial = evaluate_air_final_state(Q_in_trial)
trial = struct('valid',false,'residual_norm',NaN,'residual_vector',[]);
Q_in_trial = Q_in_trial(:);
if numel(Q_in_trial)~=n || any(~isfinite(Q_in_trial)) || any(Q_in_trial<=0), return, end
Q_x_t = zeros(n,1); Q_out_t = zeros(n,1);
Q_x_t(n)=Q_in_trial(n)/share;
Q_out_t(n)=Q_x_t(n)-q_o2;
for ii=n-1:-1:1
    Q_x_t(ii)=(Q_in_trial(ii)-Q_in_trial(ii+1))/share;
    Q_out_t(ii)=Q_out_t(ii+1)+Q_x_t(ii)-q_o2;
end
if any(Q_x_t<0) || any(Q_x_t-q_o2<0) || any(Q_out_t<0), return, end
u_x_in_t=Q_x_t/Mix_dens/(nc*Ax);
u_x_out_t=(Q_x_t-q_o2)/Mix_dens/(nc*Ax);
u_x_t=(u_x_in_t+u_x_out_t)/2;
u_in_t=zeros(n+1,1); u_in_t(1:n)=Q_in_trial/Mix_dens/M_in;
u_out_t=Q_out_t/Mix_dens/M_out;
Re_x_t=u_x_t*Mix_dens*DH_x/Mix_visc;
Re_in_t=u_in_t(1:n)*Mix_dens*DH_in/Mix_visc;
Re_out_t=u_out_t*Mix_dens*DH_out/Mix_visc;
if any(~isfinite([Q_in_trial;Q_x_t;Q_out_t;u_x_in_t;u_x_out_t;u_x_t;u_in_t;u_out_t;Re_x_t;Re_in_t;Re_out_t])), return, end
try
    ffx=zeros(n,1); ffi=zeros(n,1); ffo=zeros(n,1);
    for ii=1:n
        ffx(ii)=calculate_friction_co(Re_x_t(ii))*calculate_friction_xiu(Re_x_t(ii),width_x/height_x);
        ffi(ii)=calculate_friction_co(Re_in_t(ii))*calculate_friction_xiu(Re_in_t(ii),width_in/height_in);
        ffo(ii)=calculate_friction_co(Re_out_t(ii))*calculate_friction_xiu(Re_out_t(ii),width_out/height_out);
    end
    rmi=zeros(n,1); rmo=zeros(n,1); rxi=zeros(n,1); rxo=zeros(n,1); rfi=zeros(n,1); rfo=zeros(n,1);
    for ii=1:n-1
        rmi(ii+1)=share*abs(calculate_R_s_in(Q_in_trial(ii+1)/Q_in_trial(ii)));
        rmo(ii+1)=abs(calculate_R_s_out(Q_out_t(ii+1)/Q_out_t(ii),ratio_S_xout_local));
        rxi(ii)=abs(calculate_R_c_in(Q_in_trial(ii+1)/Q_in_trial(ii),ratio_S_xin_local))*(u_in_t(ii)/u_x_in_t(ii))^2;
        rxo(ii)=abs(calculate_R_c_out(Q_out_t(ii+1)/Q_out_t(ii),ratio_S_xout_local))*(u_out_t(ii)/u_x_out_t(ii))^2;
        rfi(ii)=ffi(ii)*Le/DH_in;
        rfo(ii)=ffo(ii)*Le/DH_out;
    end
    rfi(n)=ffi(n)*Le/DH_in; rfo(n)=ffo(n)*Le/DH_out;
    rmi(n)=share*abs(calculate_R_s_in(0));
    rmo(n)=abs(calculate_R_s_out(0,ratio_S_xout_local));
    rxi(n)=abs(calculate_R_c_in(0,ratio_S_xin_local))*(u_in_t(n)/u_x_in_t(n))^2;
    rxo(n)=abs(calculate_R_c_out(0,ratio_S_xout_local))*(u_out_t(n)/u_x_out_t(n))^2;
    rxf=zeros(n,1); rxl=zeros(n,1);
    for ii=1:n
        tp=TP_mutiplier(u_x_t(ii),ffx(ii),Re_x_t(ii),rib_x+width_x,DH_x,q_h2o);
        rxf(ii)=B*tp(1); rxl(ii)=A*tp(2);
    end
if single_stack
    loop_t=single_stack_flow_loop(u_in_t(1:n),Mix_dens,ratio_S_xin,ratio_S_out, ...
        Qrxn/(nc*Ax),rmi+rfi,rmo+rfo,rxi,rxo,rxl,rxf);
else
    rx_vol=Qrxn/nc/Ax;
    dpux=zeros(n,1); dpi=zeros(n,1); dpo=zeros(n,1);
    for ii=1:n
        du=ratio_S_xin*(u_in_t(ii)-u_in_t(ii+1));
        dpux(ii)=0.5*Mix_dens*((0.5*du)^2*rxi(ii)+(0.5*du-rx_vol)^2*rxo(ii)-rx_vol*(du-rx_vol)) ...
            +rxl(ii)*(du-rx_vol)^2/4+rxf(ii)*(du-rx_vol)/2;
        dpi(ii)=0.5*Mix_dens*(rmi(ii)+rfi(ii))*u_in_t(ii)^2;
        dpo(ii)=0.5*Mix_dens*(rmo(ii)+rfo(ii))*(ratio_S_out/2*u_in_t(ii)-(n-ii+1)*Qrxn/M_out)^2;
    end
    loop_t=dpi(2:n)+dpo(2:n)+dpux(2:n)-dpux(1:n-1);
end
    if any(~isfinite([ffx;ffi;ffo;rmi;rmo;rxi;rxo;rfi;rfo;rxf;rxl;loop_t])), return, end
    trial.valid=true;
    trial.residual_norm=norm(loop_t,inf);
    trial.residual_vector=loop_t;
catch
    return
end
end

end
