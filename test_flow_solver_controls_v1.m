function results = test_flow_solver_controls_v1()
%TEST_FLOW_SOLVER_CONTROLS_V1 不运行热/电模型的流动网络受控验证。

global A_act i_current n n_coolant Lx_gas Lx_co nch_gas nch_co
global width_co height_co width_an height_an width_ca height_ca
global Stoich_air_in Stoich_hyd_in P_sat_in T_cell RH_cathode RH_anode
global coolant_dens coolant_visc

n = 350;
n_coolant = n+1;
A_act = 0.034925;
Lx_gas = 0.254;
Lx_co = 0.1375;
nch_gas = 115;
nch_co = 50;
width_co = [0.8 254 254]*1e-3;
height_co = [0.3 35 20]*1e-3;
width_ca = [0.5 95 95]*1e-3;
height_ca = [0.4 40 25]*1e-3;
width_an = [0.5 45 45]*1e-3;
height_an = [0.4 25 40]*1e-3;
i_current = 10000;
Stoich_air_in = 1.8;
Stoich_hyd_in = 1.8;
RH_cathode = 0.5;
RH_anode = 1.0;
T_cell = 353.15;
P_sat_in = saturation_pressure(T_cell);
coolant_dens = physical_par_weg(348.15,1);
coolant_visc = physical_par_weg(348.15,4);

%% 空气冷启动/热启动一致性
base_options = struct('max_iterations',1000,'verbose',false,'residual_warning_limit',1.0);
cold_options = base_options;
cold_options.use_warm_start = false;
[air_qx_cold,air_qin_cold,air_dp_cold,air_cold] = flow_u_air_in(202650,cold_options);
assert(air_cold.converged,'空气冷启动未收敛: %s',air_cold.stop_reason);
warm_options = base_options;
warm_options.use_warm_start = true;
warm_options.initial_Q_in = air_qin_cold;
[air_qx_warm,~,air_dp_warm,air_warm] = flow_u_air_in(202650,warm_options);
assert(air_warm.converged,'空气热启动未收敛: %s',air_warm.stop_reason);
assert(air_warm.iterations<=air_cold.iterations,'空气热启动迭代次数高于冷启动。');
air_flow_relative_error = norm(air_qx_warm-air_qx_cold,inf)/max(norm(air_qx_cold,inf),eps);
air_dp_relative_error = abs(air_dp_warm-air_dp_cold)/max(abs(air_dp_cold),eps);
% 原 n-1 回路方程/n 个入口流量未知量允许总入口流量漂移；这里采用恢复旧方法后的回归容差。
assert(air_flow_relative_error<0.15 && air_dp_relative_error<0.30,'空气冷/热启动结果超出旧方法回归容差。');
assert_residual_fields(air_cold);
assert_residual_fields(air_warm);

%% 非法热启动必须回退冷启动
invalid_options = base_options;
invalid_options.tolerance = 2;
invalid_options.max_iterations = 1;
invalid_options.use_warm_start = true;
invalid_options.initial_Q_in = [-1;NaN];
[~,~,~,air_invalid] = flow_u_air_in(202650,invalid_options);
assert(air_invalid.fallback_to_cold && ~air_invalid.warm_started,'非法 initial_Q_in 未回退冷启动。');

%% 氢气三工况热启动入口缩放与流量可行性
hyd_case_names = ["normal_temp_low_pressure";"high_temp_normal_pressure";"high_temp_low_pressure"];
hyd_T_C = [80;95;95];
hyd_P_an_Pa = [110000;212650;110000];
hyd_scaling_ok = false(3,1);
init_only = struct('tolerance',2,'max_iterations',1,'verbose',false, ...
    'residual_warning_limit',1.0,'use_warm_start',false);
T_cell = 353.15;
P_sat_in = saturation_pressure(T_cell);
[~,hyd_reference_Q] = flow_u_hyd_out(212650,init_only);
for k=1:3
    T_cell = hyd_T_C(k)+273.15;
    P_sat_in = saturation_pressure(T_cell);
    warm_init = init_only;
    warm_init.use_warm_start = true;
    warm_init.initial_Q_in = hyd_reference_Q;
    [~,~,~,hyd_info] = flow_u_hyd_out(hyd_P_an_Pa(k),warm_init);
    qin = hyd_info.initial_Q_in_used;
    qx = [qin(1:end-1)-qin(2:end);qin(end)];
    q_h2 = i_current*A_act*2/2000/96485.3383;
    inlet_ok = abs(qin(1)-hyd_info.inlet_flow_target) <= 1e-12*max(1,hyd_info.inlet_flow_target);
    hyd_scaling_ok(k) = hyd_info.warm_started && inlet_ok && all(qin>0) && all(qx>=0) && all(qx-q_h2>=-1e-14);
    assert(hyd_scaling_ok(k),'%s 的氢气热启动缩放不可行。',hyd_case_names(k));
end
T_cell = 353.15;
P_sat_in = saturation_pressure(T_cell);
[~,~,~,hydrogen_quality] = flow_u_hyd_out(212650,struct( ...
    'max_iterations',10000,'verbose',false,'use_warm_start',false,'residual_warning_limit',1.0));
assert(hydrogen_quality.converged,'氢气网络未按 delt_u 判据收敛。');
assert(hydrogen_quality.tolerance==1.0e-6,'氢气默认 delt_u 收敛阈值不是 1e-6。');
assert_residual_fields(hydrogen_quality);

%% 冷却液首次求解、缓存有效性与禁用复用路径
coolant_options = struct('max_iterations',1000,'verbose',false,'residual_warning_limit',1.0);
[m_coolant,m_intake_coolant,delt_P_coolant,coolant_info] = flow_u_coolant_in(900,coolant_options);
assert(coolant_info.converged,'冷却液未按 delt_u 判据完成首次完整求解。');
assert_residual_fields(coolant_info);
assert(abs(coolant_info.final_residual-0.0976455803)<1e-3 && ~coolant_info.residual_warning, ...
    '冷却液最终残差重建未与求解循环的 rx_in+rx_out 公式保持一致。');
cache = struct('Q_coolant_in',900,'T_in_coolant',348.15, ...
    'coolant_dens',coolant_dens,'coolant_visc',coolant_visc, ...
    'n_coolant',n_coolant,'nch_co',nch_co,'width_co',width_co,'height_co',height_co, ...
    'm_coolant',m_coolant,'m_intake_coolant',m_intake_coolant, ...
    'delt_P_coolant',delt_P_coolant,'info',coolant_info,'source_iteration',0);
[cache_valid,reuse_reason] = coolant_network_cache_is_valid(cache,900,348.15, ...
    coolant_dens,coolant_visc,n_coolant,nch_co,width_co,height_co);
assert(cache_valid && strcmp(reuse_reason,'unchanged_inputs_properties_geometry'),'冷却液缓存应当有效。');
[m_coolant_reused,m_intake_reused,delt_P_reused,coolant_reused_info] = ...
    reuse_coolant_network_cache(cache,reuse_reason);
assert(isequaln(m_coolant_reused,m_coolant) && isequaln(m_intake_reused,m_intake_coolant) && ...
    isequaln(delt_P_reused,delt_P_coolant),'冷却液复用结果与缓存源不一致。');
assert(coolant_reused_info.reused && coolant_reused_info.iterations==0 && ...
    coolant_reused_info.source_iteration==0,'冷却液复用诊断字段不正确。');
[cache_invalid,~] = coolant_network_cache_is_valid(cache,901,348.15, ...
    coolant_dens,coolant_visc,n_coolant,nch_co,width_co,height_co);
assert(~cache_invalid,'冷却液入口变化后缓存不应有效。');
[~,~,~,coolant_recomputed] = flow_u_coolant_in(900,coolant_options);
assert(coolant_recomputed.iterations>0,'关闭复用时应重新进入冷却液内层迭代。');

results = struct();
results.air_cold_iterations = air_cold.iterations;
results.air_warm_iterations = air_warm.iterations;
results.air_flow_relative_error = air_flow_relative_error;
results.air_dp_relative_error = air_dp_relative_error;
results.invalid_air_fallback = air_invalid.fallback_to_cold;
results.hydrogen_cases = table(hyd_case_names,hyd_scaling_ok);
results.air_final_residual = air_cold.final_residual;
results.hydrogen_final_residual = hydrogen_quality.final_residual;
results.coolant_initial_iterations = coolant_info.iterations;
results.coolant_final_residual = coolant_info.final_residual;
results.coolant_cache_valid = cache_valid;
results.coolant_reused = coolant_reused_info.reused;
results.coolant_recomputed_iterations = coolant_recomputed.iterations;
assert(nargin('Pemfc_process')==6 && nargout('Pemfc_process')==8,'Pemfc_process 接口签名不兼容。');
fprintf('受控流动网络测试通过：air cold/warm=%d/%d, coolant solve/recompute=%d/%d。\n', ...
    air_cold.iterations,air_warm.iterations,coolant_info.iterations,coolant_recomputed.iterations);
end

function assert_residual_fields(info)
required = {'final_error','final_residual','residual_warning_limit','residual_warning'};
assert(all(isfield(info,required)),'流动求解器缺少最终残差诊断字段。');
assert(info.residual_warning_limit==1.0,'默认压力残差报警阈值不是 1 Pa。');
expected_warning = ~isfinite(info.final_residual) || info.final_residual>info.residual_warning_limit;
assert(info.residual_warning==expected_warning,'residual_warning 与最终压力残差不一致。');
if info.converged && info.final_residual>info.residual_warning_limit
    assert(info.residual_warning,'压力残差报警不应改变 delt_u 收敛状态。');
end
end

function P_sat = saturation_pressure(T_K)
T_C = T_K-273.15;
P_sat = 10^(1.4454e-7*T_C^3-9.1837e-5*T_C^2+0.02953*T_C-2.1794)*101325;
end
