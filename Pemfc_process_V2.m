function [CV_V,Q_cathode_in,T_max,Outpower_net,Lamda_min,S_max,eff_ac] = Pemfc_process_V2(h_input,i_current_test,Q_coolant_in_test,P_inlet_cathode_test,Stoich_air_in_test,RH_cathode_test)
%% PEMFC电堆模型预处理 %%
% 输入模型的工作参数
% 多添加了高度影响、多输出了Qcathode in
% 综合计算电堆每个单片电池的初始化流动、温度以及电压参数
global A_act i_current n n_coolant Lx_gas Lx_co nch_gas nch_co  
global width_co height_co width_an height_an width_ca height_ca
global Stoich_air_in Stoich_hyd_in P_sat_in T_mea RH_cathode RH_anode
global Stoich_air Stoich_hyd T_cell P_inlet_air P_inlet_hyd
global coolant_dens coolant_visc 
global delt_P_hyd delt_P_coolant delt_P_air
global T_in_air T_in_hyd T_in_coolant V
global m_coolant m_air m_hyd m_intake_coolant m_intake_air m_intake_hyd T_intake_coolant T_intake_air T_intake_hyd

 %% Step1: 获取各通道相关流动参数
format longE 
% 电堆、流场结构参数
n = 350;                            % 电堆的电池片数
n_coolant = n+1;                    % 电堆内部冷却流道的片数
A_act = 0.034925;                   % 单片电池的有效化学活性面积 m2
Lx_gas = 0.254;                     % 气体流道流道长度 m
Lx_co = 0.1375;                     % 气体流道流道长度 m
nch_gas = 115;                      % 单电池内流场气体的流道个数
nch_co = 50;                        % 单电池内流场冷却液的流道个数
% coolant/cathode/anode的宽度、高度流道结构参数 m (依次channel/mani_in/mani_out)
width_co=[0.8 254 254]*1e-3;       
height_co=[0.3 35 20]*1e-3;
width_ca=[0.5 95 95]*1e-3;
height_ca=[0.4 40 25]*1e-3;
width_an=[0.5 45 45]*1e-3;
height_an=[0.4 25 40]*1e-3;

% 运行操作条件
i_current = i_current_test;                      % 电堆的工作电流密度A/m2
T_in_air = 75+273.15;               % 电堆进口空气工作温度 K
T_in_hyd = 75+273.15;               % 电堆进口氢气工作温度 K 
T_in_coolant = 75+273.15;           % 电堆进口冷却液工作温度 K 
Q_coolant_in = Q_coolant_in_test;                 % 通入电堆进口的冷却液体积流量L/min
P_inlet_ca =101325*P_inlet_cathode_test;          % 电堆阴极通道进口压力
P_inlet_an = P_inlet_ca+10000;      % 电堆阳极通道进口压力 Pa
RH_cathode = RH_cathode_test;                     % 阴极通道相对湿度 100%
Stoich_air_in = Stoich_air_in_test;               % 阴极侧空气的化学当量比
RH_anode=1.0;                       % 阳极相对湿度 100%
Stoich_hyd_in=1.8;                  % 阳极侧空气的化学当量比
i_input = A_act*i_current;          % 电堆的工作电流 A

% 初始化阴极空气流道运行参数
m_air = zeros(n,1);                 % 每片单电池进口空气的质量流量 kg/s
m_intake_air = zeros(n,1);          % 每级进气歧管的入口流量 kg/s
delt_P_air = 0;                     % 电堆整体空气流道的压力降 Pa
Stoich_air = zeros(n,1);            % 每片单电池的进口空气当量比
% 初始化阳极氢气流道运行参数
m_hyd = zeros(n,1);                 % 每片单电池进口氢气的质量流量 kg/s
m_intake_hyd = zeros(n,1);          % 每级氢气进气歧管的入口流量 kg/s
delt_P_hyd = 0;                     % 电堆整体进氢气流道的压力降 Pa
Stoich_hyd = zeros(n,1);            % 每片单电池的进口氢气当量比
% 初始化冷却液流道运行参数
coolant_visc = physical_par_weg(T_in_coolant,4);           % 冷却液的液体粘性系数 kg/(m·s)
coolant_dens = physical_par_weg(T_in_coolant,1);           % 冷却液的密度  kg/m3
m_coolant = Q_coolant_in*coolant_dens/n_coolant/60000*ones(n_coolant,1);                 % 每片单电池进口冷却液的质量流量 kg/s
m_intake_coolant = zeros(n_coolant+1,1);        % 每级氢气进气歧管的入口流量 kg/s
delt_P_coolant = 0;                             % 电堆整体冷却液流道的压降 Pa

%% Step2:初始化求解每级单电池的输出电压
e_limit = 1.0e-05;                 % 设置各级电压收敛标准
V_new=ones(n,1)*0.6;               % 初始化每级电池更新电压 V
T_cell =353.15;                    % 计算初步预测的电堆温度 K
P_sat_in=power(10,(1.4454e-7*power(T_cell-273.15,3)-9.1837e-5*power(T_cell-273.15,2)+0.02953*(T_cell-273.15)-2.1794))*101325; % 相对温度下，饱和湿蒸汽压力 Pa

% 相对温度下，饱和湿蒸汽压力 Pa
[m_air,m_intake_air,delt_P_air] = flow_u_air_in(P_inlet_ca);       % 调用空气侧流动分配模型
[m_hyd,m_intake_hyd,delt_P_hyd] = flow_u_hyd_out(P_inlet_an);      % 调用氢气侧流动分配模型
[m_coolant,m_intake_coolant,delt_P_coolant] = flow_u_coolant_in(Q_coolant_in); % 调用冷却液侧流动分配模型

%% Step3:迭代求解每级单电池的输出电压、以及工作电压
max_error_V = 1;                       % 初始化最大电压差
times = 0;
while max_error_V >= e_limit
    V = V_new;                 % 初始化
% 计算每个单片电池的膜电极的温度
    T_mea = zeros(n,1);                          % 初始化每片单电池的膜电极温度 K
    dT_total_manifold = zeros(3,1);              % 初始化每个歧管通道的总温度增量 K 
% 说明：1-3:进口歧管 4-7：出口歧管 顺序：coolant\anode\cathode
    dT_coolant_manifold = zeros(n,1);            % 初始化每级歧管处的冷却液流道温度增量 K
    dT_hyd_manifold = zeros(n-1,1);
    dT_air_manifold = zeros(n-1,1);
    T_intake_coolant = zeros(n_coolant,1);       % 初始化各电池片进口温度 K
    T_intake_hyd = zeros(n,1);
    T_intake_air = zeros(n,1);
    T_intake_coolant(1)=T_in_coolant;
    T_intake_hyd(1)=T_in_hyd;
    T_intake_air(1)=T_in_air;
    
    for i=1:n
        output_t_total=Output_T(i,m_coolant(i),m_coolant(i+1),m_air(i),m_hyd(i),m_intake_coolant(i+1),m_intake_air(i),m_intake_hyd(i),T_intake_coolant(i),T_intake_air(i),T_intake_hyd(i),V(i));
        T_mea(i)=output_t_total(1);
        dT_total_manifold=output_t_total(6:8);
        T_intake_hyd(i+1)=T_intake_hyd(i)+dT_total_manifold(2);
        T_intake_air(i+1)=T_intake_air(i)+dT_total_manifold(3);
        T_intake_coolant(i+1)=T_intake_coolant(i)+dT_total_manifold(1);
    end

    tic
    V_new =Output_V(T_mea); 
    toc

    T_cell_new = sum(T_mea)/n;   % 更新电堆的整体工作温度
    times=times+1;
    max_error_V=max(abs(V-V_new));
    % 更新电堆的运行工作参数
    T_cell = T_cell_new;
    P_sat_in=power(10,(1.4454e-7*power(T_cell-273.15,3)-9.1837e-5*power(T_cell-273.15,2)+0.02953*(T_cell-273.15)-2.1794))*101325;
    [m_air,m_intake_air,delt_P_air] = flow_u_air_in(P_inlet_ca);       % 调用空气侧流动分配模型
    [m_hyd,m_intake_hyd,delt_P_hyd] = flow_u_hyd_out(P_inlet_an);      % 调用氢气侧流动分配模型
    [m_coolant,m_intake_coolant,delt_P_coolant] = flow_u_coolant_in(Q_coolant_in); % 调用冷却液侧流动分配模型

end
V = V_new;

%% Step4 : 计算收敛后的电堆运行状态
% Output T 电堆内部的温度分布
dT_coolant1 = zeros(n_coolant,1);   % 初始化每片单电池的冷却液流道温度增量 K
dT_coolant2 = zeros(n_coolant,1);   % 初始化每片单电池的冷却液流道温度增量 K
dT_hyd = zeros(n,1);                % 初始化每片单电池的氢气流道温度增量 K
dT_air = zeros(n,1);                % 初始化每片单电池的空气流道温度增量 K
T_c_coolant = zeros(n_coolant,1);   % 初始化单电池内冷却流道出口温度 K
T_c_hyd = zeros(n,1);               % 初始化单电池内氢气流道出口温度 K
T_c_air = zeros(n,1);               % 初始化单电池内空气流道出口温度 K
T_out_coolant = zeros(n_coolant,1); % 初始化冷却液歧管出口出口温度 K
T_out_hyd = zeros(n,1);             % 初始化氢气歧管出口出口温度 K
T_out_air = zeros(n,1);             % 初始化空气歧管出口出口温度 K
dT_total_channel = zeros(3,1);      % 初始化每个双极板通道的总温度增量 K
dT_total_manifold_in = zeros(3,1);  % 初始化每个进气歧管的总温度增量 K
dT_total_manifold_out = zeros(3,1); % 初始化每个排气歧管的总温度增量 K
%说明：顺序：coolant\anode\cathode

  for i=1:n
        output_t_total=Output_T(i,m_coolant(i),m_coolant(i+1),m_air(i),m_hyd(i),m_intake_coolant(i+1),m_intake_air(i),m_intake_hyd(i),T_intake_coolant(i),T_intake_air(i),T_intake_hyd(i),V(i));
        T_mea(i)=output_t_total(1);
        dT_total_manifold_in=output_t_total(6:8);
        T_intake_hyd(i+1)=T_intake_hyd(i)+dT_total_manifold_in(2);
        T_intake_air(i+1)=T_intake_air(i)+dT_total_manifold_in(3);
        T_intake_coolant(i+1)=T_intake_coolant(i)+dT_total_manifold_in(1);
        dT_total_channel=output_t_total(2:5);
        dT_coolant1(i)=dT_total_channel(1);
        dT_coolant2(i+1)=dT_total_channel(2);
        dT_hyd(i)=dT_total_channel(3);
        dT_air(i)=dT_total_channel(4);
        dT_total_manifold_out=output_t_total(9:11);
        dT_coolant_manifold_out(i)=dT_total_manifold_out(1);
        dT_hyd_manifold_out(i)=dT_total_manifold_out(2);
        dT_air_manifold_out(i)=dT_total_manifold_out(3);
  end
T_c_coolant = T_intake_coolant+ (dT_coolant1+dT_coolant2)/2;
T_c_hyd = T_in_hyd + dT_hyd/2;
T_c_air = T_in_air + dT_air/2;

%假设各物性参数不变(之后可以进行修改)，均等配比
T_out_coolant(n_coolant) = T_intake_coolant(n_coolant)+dT_coolant2(n_coolant);
T_out_air(n) = T_intake_air(n)+ dT_air(n);
T_out_hyd(n) = T_intake_hyd(n)+ dT_hyd(n);

for i=n_coolant-1:-1:1
    T_out_coolant(i)=(m_intake_coolant(i+1)*(T_out_coolant(i+1)+dT_coolant_manifold_out(i))+2*m_coolant(i)*(T_intake_coolant(i)+dT_coolant1(i)+dT_coolant2(i)))/m_intake_coolant(i);
end
for i=n-1:-1:1
    T_out_air(i)=(m_intake_air(i+1)*(T_out_air(i+1)+dT_air_manifold_out(i+1))+2*m_air(i)*(T_intake_air(i)+dT_air(i)))/m_intake_air(i);
    T_out_hyd(i)=(m_intake_hyd(i+1)*(T_out_hyd(i+1)+dT_hyd_manifold_out(i+1))+m_hyd(i)*(T_intake_hyd(i)+dT_hyd(i)))/m_intake_hyd(i);
end
%  计算电堆内部的电压分布、水饱和含量、膜态水含量、反应气浓度、温度
V_matrix = zeros(n,4);      % 初始化各输出电压
% 1-4分别为输出电压\欧姆极化\阴极极化\阳极极化损失 V

S_matrix = zeros(n,8);
% liquid water saturation 1—4:cgdl cmpl ccl ccl/pem ; 5-8:pem/acl acl ampl agdl

Cgas_matrix = zeros(n,8);
% gas concentration mol/m3 1—4:cgc cgdl cmpl ccl ; 5-8:acl ampl agdl agc

Lamda_matrix = zeros(n,3);
% membrane water content 1:ccl 2:mem 3:acl

T_matrix = zeros(n,6);
% temperature of MEA 1:cgdl-cmpl 2:cmpl-ccl 3:ccl-pem 4:acl-pem 5:ampl-acl 6:agdl-ampl

Cvap_matrix = zeros(n,8);
% water vapour concentration mol/m3 1—4:cgc cgdl cmpl ccl ; 5-8:acl ampl agdl agc

[V_matrix,S_matrix,Lamda_matrix,Cgas_matrix,Cvap_matrix,T_matrix]=Post_Output_V(T_mea);
     
%% Step5: 计算重要的输出结果 目标条件CV以及其余4个约束条件
% 1. 计算氢耗
hydrogen_cons = 350*0.034925*1.05*i_current/96485.3383; 
% 2. 计算标准差
Average_v = mean(V);        % 电堆内膜电极的平均工作电压
CV_V = sqrt(sum(((Average_v-V)/Average_v).^2.0)/n)*100;     % CV 电压的输出变异值 

% 计算功率
Outpower_all = 4*i_current*A_act*sum(V);
% 冷却液路水泵耗功 W
power_pump = 2/coolant_dens*delt_P_coolant/0.7*4;      % 冷却液的水泵耗功 模块化设计
% 空压机耗功 W 暂时不考虑-power_ac
% 高空飞行条件
h = h_input;    % 高空飞行海拔 m
Q_cathode_in = 4*sum(m_air); % 电堆阴极进口流量质量 kg/s
[power_ac,eff_ac] = enviroment_ac(h,P_inlet_ca,Q_cathode_in);  % 空压机耗功（考虑效率）

Outpower_net = Outpower_all-power_pump-power_ac;  % 系统净输出功率
S_max = max(S_matrix(:,4));                       % 最高液态水量（于cathode侧）
Lamda_min = min(Lamda_matrix(:,3));               % 最低膜态水含量（于anode侧）
T_max = max(T_mea)-273.15;                        % 膜的最高温度
obj = [hydrogen_cons,CV_V];
constraints = [Outpower_net,S_max,Lamda_min,T_max];
    
%% Step 6: 将数据传输到表中
formatSpec = "%dAm2-%datm-%dRH-%dSt-%dslpm_Qc";
var = sprintf(formatSpec, i_current_test, P_inlet_cathode_test, RH_cathode_test, Stoich_air_in_test, Q_coolant_in_test); 
filename = strcat(var, '.mat');
folderPath = 'optimized_result';  % 移除冗余的.\，更简洁

% === 新增：确保目录存在 ===
if ~exist(folderPath, 'dir')
    mkdir(folderPath);    % 若目录不存在则创建
end

% === 安全拼接路径（跨平台兼容）===
fullPath = fullfile(folderPath, filename);

% 保存数据
save(fullPath, 'obj', 'constraints','T_mea','P_inlet_air','P_inlet_hyd', 'm_intake_air','m_intake_hyd','Q_cathode_in','V_matrix', 'S_matrix', 'Lamda_matrix', 'Cgas_matrix', 'Cvap_matrix', 'T_matrix');
disp(['mat文件已成功写入', fullPath]);  

end
