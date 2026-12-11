% 计算不同工况下的燃料电池电堆的运行结果
global delt_P_hyd delt_P_coolant delt_P_air RH_cathode Stoich_air_in
global T_in_air T_in_hyd T_in_coolant V
global m_coolant m_air m_hyd m_intake_coolant m_intake_air m_intake_hyd T_intake_coolant T_intake_air T_intake_hyd

P_inlet_ca = [1.8 2.0];
i_current=10000:2000:16000;
Q_coolant_in = 900;
RH_cathode = 0.5;
Stoich_air_in = 1.8;
for i=1:2
for j = 1:2
    [CV_V,T_max,Outpower_net,Lamda_min,S_max] =Pemfc_process(i_current(j),P_inlet_ca(i),Q_coolant_in,RH_cathode,Stoich_air_in);
    %Post_process(i_current(j),P_inlet_ca(i));
end
end