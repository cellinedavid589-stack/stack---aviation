%% 对电堆运行运行数据分析
%% 修改确认相关电堆参数、操作条件
n=350;
n_coolant=350+1;
i_current=18000;    % 10000A/m2
A_act = 0.034925;   % m2
% 高空飞行条件
h = 8000;    % 高空飞行海拔 m
P_inlet_ca = 101325.0*1.5;   % 电堆阴极通道进口压力 Pa

%% Step1:计算重的输出结果 总输出功率、FUI、TUI、VUI
Average_flow_coolant = mean(m_coolant);       % 双极板内冷却液流量的平均值 kg/s
Average_flow_anode = mean(m_hyd);             % 双极板内阳极流道内流量的平均值 kg/s
Average_flow_cathode = mean(m_air);           % 双极板内阴极流道内流量的平均值 kg/s
Deviation_flow_coolant = (m_coolant-Average_flow_coolant)./Average_flow_coolant*100;  % 计算每一冷却液通道的偏差值 %
Deviation_flow_anode = (m_hyd-Average_flow_anode)./Average_flow_anode*100;            % 计算每一级阳极通道内的偏差值 %
Deviation_flow_cathode = (m_air-Average_flow_cathode)./Average_flow_cathode*100;      % 计算每一级阴极通道内的偏差值 %
FUI_coolant = sqrt(sum(((m_coolant-Average_flow_coolant)/Average_flow_coolant).^2.0)/n_coolant);      % coolant的不均匀指数
FUI_anode = sqrt(sum(((m_hyd-Average_flow_anode)/Average_flow_anode).^2.0)/n);                        % Anode的不均匀指数
FUI_cathode = sqrt(sum(((m_air-Average_flow_cathode)/Average_flow_cathode).^2.0)/n);                  % Cathode的不均匀指数
Average_t = mean(T_mea);                                    % 电堆内膜电极的平均工作温度
Average_v = mean(V_matrix(:,1));                            % 电堆内膜电极的平均工作温度
TUI = sum(abs(Average_t-T_mea))/n;                          % 膜电极工作温度的不均匀指数
VUI = sum(abs(Average_v-V_matrix(:,1)))/n;                  % 输出电压的不均匀指数
Average_water_content = mean(Lamda_matrix(:,2));            % 质子交换膜的平均水含量
WUI = sum(abs(Average_water_content-Lamda_matrix(:,2)))/n;  % 膜水含量的不均匀指数

% 奇异值
CV_T = sqrt(sum(((Average_t-T_mea)/Average_t).^2)/n)*100;   % CV 膜电极工作温度的变异值 %
CV_V = sqrt(sum(((Average_v-V_matrix(:,1))/Average_v).^2)/n)*100;     % CV 电压的输出变异值 %
CV_W = sqrt(sum(((Average_water_content-Lamda_matrix(:,2))/Average_water_content).^2)/n)*100;             % CV 膜水含量的变异值 %
SV_T = (max(T_mea)-min(T_mea))/Average_t*100;                   % 膜电极的温度最大偏差率 %
SV_V = (max(V_matrix(:,1))-min(V_matrix(:,1)))/Average_v*100;   % 膜电极的电压最大偏差率 %
SV_W = (max(Lamda_matrix(:,2))-min(Lamda_matrix(:,2)))/Average_water_content*100;   % 膜电极的电压最大偏差率 %

% 计算功率 W
% 冷却液水泵耗功 W
coolant_visc = physical_par_weg(Average_t,4);           % 冷却液的液体粘性系数 kg/(m·s)
coolant_dens = physical_par_weg(Average_t,1);           % 冷却液的密度  kg/m3
power_pump = 2/coolant_dens*delt_P_total(3)/0.7*4;      % 冷却液的水泵耗功 模块化设计
% 空压机耗功 W
Q_cathode_in = 4*sum(m_air); % 电堆阴极进口流量质量 kg/s（需要考虑冗余？）
power_ac = enviroment_ac(h,P_inlet_ca,Q_cathode_in);  % 空压机耗功（考虑效率）

Outpower = i_current*A_act*sum(V_matrix(:,1))*4;        % 燃料电池功率输出 W
Outpower_net = Outpower-power_pump-power_ac; 
para = zeros(1,25); % 初始化
para(1:3) = [Average_flow_cathode,Average_flow_anode,Average_flow_coolant];
para(4:6) = [Average_t,Average_v,Average_water_content];
para(7:9) = [FUI_cathode,FUI_anode,FUI_coolant];
para(10:12) = [TUI,VUI,WUI];
para(13:15) = [CV_T,CV_V,CV_W];
para(16:18) = [SV_T,SV_W,SV_W];
para(19:22) = [Outpower,power_pump,power_ac,Outpower_net];
para(23:25) = delt_P_total;
