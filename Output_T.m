function output = Output_T(i,m_coolant_total1,m_coolant_total2,m_cathode_total,m_anode_total,m_coolant_manifold,m_cathode_manifold,m_anode_manifold,T_in_coolant,T_in_cathode,T_in_anode,V)
%%% 热阻网络模型 %%
% 参考文献：J. Ramousse,et al.Modelling of heat, mass and charge transfer in a PEMFC single cell/
% Choi.et al. A comparison of temperature distribution in PEMFC with single-phase water cooling and two-phase HFE-7100 cooling methods by numerical study 
% 建立单电池模型 %
% 需要进一步考虑阴阳极反应气体的相对湿度问题，把水蒸气的相关参数写进去
% 输入参数说明：单位：kg/s 、K
% m_coolant_total：相邻前侧流道内总Coolant质量流量,
% m_cathode_total：本级阴极流道的总流量,m_anode_total：本级阳极流道的总流量,
% m_coolant_manifold：本级歧管Coolant流道的流量,T_in_coolant：本级Coolant进口温度
% m_cathode_manifold：本级歧管Cathode流道的流量,T_in_cathode：本级Cathode进口温度
% m_anode_manifold：本级歧管Anode流道的流量,T_in_anode：本级Anode进口温度
% V 本级单电池的工作电压 V 

global i_current A_act
global Lx_gas Lx_co nch_co nch_gas width_co height_co width_an height_an width_ca height_ca
global coolant_dens coolant_visc P_sat_in P_inlet_air P_inlet_hyd
%% Step 1：相关电堆的固定物理结构参数
Q = i_current*A_act*(1.23-V);                   % 电堆的产热 W
L_BP =  [Lx_co Lx_gas Lx_gas];          % 流动通道长度 m coolant/cathode/anode/
thick_BP = 4.3e-3;                   % BP 双极板厚度 m
k_bp = 52;                           % BP 双极板的热导率 W/(m·K)
k_bl = 0.21;                         % Backing Layer 后衬层的热导率 W/(m·K)
% 流道、歧管水力直径计算
% coolant
Peri_co= 2*(width_co(1)+height_co(1));        % 计算coolant流道周长 m
d_h_co = 4*height_co(1)*width_co(1)/Peri_co;  % 计算coolant水力直径 m
Din_h_co = 2*width_co(2)*height_co(2)/(width_co(2)+height_co(2));     % 进口歧管处coolant的水力直径 m
Dout_h_co = 2*width_co(3)*height_co(3)/(width_co(3)+height_co(3));    % 进口歧管处coolant的水力直径 m
A_sec_co = nch_co*height_co(1)*width_co(1);   % 单个双极板内coolant流道的流通横截面积 m2
Ain_sec_co = width_co(2)*height_co(2);        % 进口歧管处的coolant流道的流通横截面积 m2
Aout_sec_co = width_co(3)*height_co(3);       % 出口歧管处的coolant流道的流通横截面积 m2
A_co = nch_co*width_co(1)*L_BP(1);          % coolant流道的换热面积 m2
Ain_co = width_co(2)*thick_BP;                % 进口歧管处的coolant流道的换热面积 m2
Aout_co = width_co(2)*thick_BP;               % 出口歧管处的coolant流道的换热面积 m2
% cathode
Peri_ca = 2*(height_ca(1)+width_ca(1));       % cathode流道周长 m
d_h_ca = 4*height_ca(1)*width_ca(1)/Peri_ca;  % cathode流道水力直径 m
Din_h_ca= 2*(width_ca(2)*height_ca(2))/(width_ca(2)+height_ca(2));  % 进口歧管cathode水力直径 m     
Dout_h_ca= 2*(width_ca(3)*height_ca(3))/(width_ca(3)+height_ca(3)); % 出口歧管cathode水力直径 m 
A_ca = nch_gas*width_ca(1)*L_BP(2);           % cathode流道的换热面积 m2
Ain_ca = width_ca(2)*thick_BP;                % cathode进口歧管的换热面积 m2
Aout_ca = width_ca(3)*thick_BP;               % cathode进口歧管的换热面积 m2
% anode
Peri_an = 2*(height_an(1)+width_an(1));       % anode流道周长 m
d_h_an = 4*height_an(1)*width_an(1)/Peri_an;  % anode流道水力直径 m
Din_h_an= 2*(width_an(2)*height_an(2))/(width_an(2)+height_an(2));  % 进口歧管anode水力直径 m     
Dout_h_an= 2*(width_an(3)*height_an(3))/(width_an(3)+height_an(3)); % 出口歧管anode水力直径 m 
A_an = nch_gas*width_an(1)*L_BP(3);           % anode流道的换热面积 m2
Ain_an = width_an(2)*thick_BP;                % anode进口歧管的换热面积 m2
Aout_an = width_an(3)*thick_BP;               % anode出口歧管的换热面积 m2

Nu_gas = 3.61;                                % 气体流道的Nu数 （根据流道长宽比）
m_coolant1 = m_coolant_total1/nch_co;
m_coolant2 = m_coolant_total2/nch_co;
m_cathode = m_cathode_total/nch_gas;
m_anode = m_anode_total/nch_gas;

% Area 换热面积说明  1-4:流动通道 5-7:进口歧管 8-10:出口歧管  顺序：coolant\anode\cathode m2
A = zeros(9,1);             % 初始各流道的换热面积
A(1) = A_co;
A(2) = A_co;
A(3) = A_an;
A(4) = A_ca;
A(5) = Ain_co;
A(6) = Ain_an;
A(7) = Ain_ca;
A(8) = Aout_co;
A(9) = Aout_an;
A(10) = Aout_ca;

%% Step 2：相关运行物性参数
cp_coolant = physical_par_weg(T_in_coolant,2)/1000;      % 冷却液的比热容 kJ/(kg·K)
k_coolant = physical_par_weg(T_in_coolant,3);            % 冷却液的导热系数 W/(m·K)
cp_hyd = calculate_hyd_parameter(T_in_anode,3);        % 氢气的比热容 kJ/(kg·K)
k_hyd =calculate_hyd_parameter(T_in_anode,4) ;         % 氢气的导热系数  W/(m·K)
cp_air = calculate_air_parameter(T_in_cathode,3);      % 空气的比热容 kJ/(kg·K)
k_air = calculate_air_parameter(T_in_cathode,4);       % 空气的导热系数 W/(m·K)
cp_vap = 1.85;  % 水蒸气的比热容 kJ/(kg·K)
k_vap = 0.0198; % 水蒸气的导热系数 W/(m·K)

% 计算电堆反应气体的相关物性
P_hyd = P_inlet_hyd(i)-P_sat_in;
P_air = P_inlet_air(i)-P_sat_in;
w_hyd = P_hyd*2.016/(P_hyd*2.016+P_sat_in*18.02); % 阳极氢气质量分数
w_vap_an = 1-w_hyd;   % 阳极水蒸气质量分数
w_air = P_air*28.97/(P_air*28.97+P_sat_in*18.02); % 阴极空气质量分数
w_vap_ca = 1-w_air;   % 阴极水蒸气质量分数
cp_an = w_hyd*cp_hyd+w_vap_an*cp_vap;  % 湿氢气的比热容 kJ/(kg·K)
k_an = w_hyd*k_hyd+w_vap_an*k_vap;     % 湿氢气的导热系数 W/(m·K)
cp_ca = w_air*cp_air+w_vap_ca*cp_vap;  % 湿空气的比热容 kJ/(kg·K)
k_ca = w_air*k_air+w_vap_ca*k_vap;     % 湿空气的导热系数 W/(m·K)

% h传热系数说明 1-3:流动通道 4-6:进口歧管 7-9:出口歧管 顺序：coolant\anode\cathode
h = zeros(10,1);      % 初始化各通道内的传热系数 W/(m^2·K)
h(1) = 0.023*(m_coolant_total1/A_sec_co)^0.8*k_coolant^0.6*(cp_coolant*1000/coolant_dens/coolant_visc)^0.4/(d_h_co^0.2);    % 冷却液的对流换热系数 W/(m^2·K)\
h(2) = 0.023*(m_coolant_total1/A_sec_co)^0.8*k_coolant^0.6*(cp_coolant*1000/coolant_dens/coolant_visc)^0.4/(d_h_co^0.2);    % 冷却液的对流换热系数 W/(m^2·K)
h(3) = k_an*Nu_gas/d_h_an;                   % 阳极氢气侧的对流换热系数 W/(m^2·K)
h(4) = k_ca*Nu_gas/d_h_ca;                   % 阴极空气侧的对流换热系数 W/(m^2·K)
h(5) = 0.023*(m_coolant_manifold/Ain_sec_co)^0.8*k_coolant^0.6*(cp_coolant*1000/coolant_dens/coolant_visc)^0.4/Din_h_co^0.2;      % 进口歧管内冷却液的对流换热系数 W/(m^2·K)
h(6) = k_hyd*Nu_gas/Din_h_an;                 % 阳极空气进口歧管
h(7) = k_an*Nu_gas/Din_h_ca;                 % 阴极空气进口歧管
h(8) = 0.023*(m_coolant_manifold/2/Aout_sec_co)^0.8*k_coolant^0.6*(cp_coolant*1000/coolant_dens/coolant_visc)^0.4/Dout_h_co^0.2;      % 进口歧管内冷却液的对流换热系数 W/(m^2·K)
h(9) = k_an*Nu_gas/Dout_h_an;                 % 阳极空气进口歧管
h(10) = k_ca*Nu_gas/Dout_h_ca;                % 阴极空气进口歧管

%% Step 3: 计算相关的传热系数、有效系数
U = zeros(10,1);              % 初始化各通道内的总传热系数 W/(m^2·K)
U = h;               
U(1) = U(1)+k_bp/thick_BP;    % 冷却液侧的总传热系数 W/(m^2·K)
U(2) = U(2)+k_bp/thick_BP;    % 冷却液侧的总传热系数 W/(m^2·K)

% cp比热容说明  1-3:流动通道 4-6:进口歧管 7-9:出口歧管  顺序：coolant\anode\cathode
cp = zeros(10,1);             % 初始化各流动通道内的比热容  kJ/(kg·K)
cp(1) = cp_coolant;
cp(2) = cp_coolant;
cp(3) = cp_an;
cp(4) = cp_ca;
cp(5) = cp(1);
cp(6) = cp(2);
cp(7) = cp(3);
cp(8) = cp(1);
cp(9) = cp(2);
cp(10) = cp(3);

% m 质量流量说明 1-3:流动通道 4-6:进口歧管 7-9:出口歧管  顺序：coolant\anode\cathode
m = zeros(10,1);             % 初始化各流动通道内的质量流量 kg/s
m(1) = m_coolant_total1;
m(2) = m_coolant_total2;
m(3) = m_anode_total;
m(4) = m_cathode_total;
m(5) = m_coolant_manifold;
m(6) = m_anode_manifold;
m(7) = m_cathode_manifold;
m(8) = m_coolant_manifold/2;
m(9) = m_anode_manifold*2;
m(10) = m_cathode_manifold/2;

NTU = zeros(10,1);            % 初始化各流动通道内的传热单元数（无量纲）
NTU = U.*A./(cp.*m*1000);

eff = zeros(10,1);            % 初始化各流动通道的传热有效系数 
eff = 1-exp(-NTU);

% T_in 进口歧管温度说明 1-3:流动通道 4-6:进口歧管 7-9:出口歧管  顺序：coolant\anode\cathode
T_in = zeros(10,1);      %  初始化各流动通道的进口温度 K
T_in(1) = T_in_coolant;
T_in(2) = T_in_coolant;
T_in(3) = T_in_anode;
T_in(4) = T_in_cathode;
T_in(5) = T_in(1);
T_in(6) = T_in(2);
T_in(7) = T_in(3);
T_in(8) = T_in(2)+5;    %   假设每个介质流经双极板后进升温为 5K
T_in(9) = T_in(3)+5;
T_in(10) = T_in(4)+5;

%% Step 4：计算膜电极的工作温度以及热源与各通道的交换热量
k=0;
b=0;
for i=1:10
    k=k+eff(i)*m(i)*cp(i)*1000;
    b=b+eff(i)*m(i)*cp(i)*T_in(i)*1000;
end
T_mea = (Q+b)/k;             % 计算求解单电池的质子交换膜的温度 K
H = zeros(10,1);             % 初始各流道与MEA热源的单位时间的交换热量 W
H = eff.*m.*cp.*(T_mea-T_in)*1000;

%% Step 5:计算各通道出口温度增量
% 此处假设各通道组分保持不变，没有氢气、氧气的消耗，水的生成
% 后续是否需要考虑，经过计算以后发现
dT = zeros(10,1);             % 初始化各流道的温度增量 K 
dT = H./cp./m/1000;      
% 初始参数说明 T_mea 以及各流道的温度增量 2-5:流动通道 6-11:歧管  顺序：coolant\anode\cathode
output=[T_mea;dT(1:10)];
end
