function p = thermal_ref_parameters()
%THERMAL_REF_PARAMETERS 阶段1、2的单片热学常物性参数，全部采用SI单位。
% 调用 p = thermal_ref_parameters()；无输入，不读取旧模型或global。
% 输出p为struct：area_m2标量；layer各数组1x7，顺序AGDL到CGDL；
% plate/contact/coolant各数组1x2，顺序阳极侧、阴极侧。
% 工况、初温、给定热源、离散和时间精度设置由算例层负责。
% 来源：human read/方案一_阶段1_热控制体与典型参数.md及阶段2文档。
p.area_m2 = 0.034925;
p.layer.names = {'AGDL','AMPL','ACL','MEM','CCL','CMPL','CGDL'};
p.layer.thickness_m = [195 20 10 50.8 10 20 195]*1e-6;
p.layer.rho_kg_m3 = [320 1200 1400 1980 1400 1200 320];
p.layer.cp_J_kgK = [710 710 800 900 800 710 710];
p.layer.k_W_mK = [1.3 0.5 0.1 0.2 0.1 0.5 1.3];
% 有效密度和导热率直接使用，不再乘孔隙率修正。
p.plate.thickness_m = [4.3e-3 4.3e-3];
p.plate.solid_fraction = [0.8 0.8];
p.plate.rho_kg_m3 = [1990 1990];
p.plate.cp_J_kgK = [710 710];
p.plate.k_W_mK = [120 120]; % 集总板不另加板内串联热阻，仅保留来源值。
p.contact.R_area_m2K_W = [2e-4 2e-4];
p.coolant.mass_flow_kg_s = [0.01 0.01];
p.coolant.cp_J_kgK = 4200;
p.coolant.rho_kg_m3 = 970;
p.coolant.mu_Pas = 3.5e-4;
p.coolant.k_W_mK = 0.6;
p.coolant.h_W_m2K = [5000 5000];
p.coolant.area_m2 = [0.0055 0.0055];
end
