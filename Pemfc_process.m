function [CV_V,T_max,Outpower_net,Lamda_min,S_max,Q_cathode_in,eff_ac,diagnostics] = Pemfc_process(I_test,P_inlet_cathode_test,Q_coolant_in_test,RH_cathode_test,Stoich_air_in_test,options)
%% PEMFC电堆模型预处理 %%
% 输入模型的工作参数
% 多添加了高度影响、多输出了Q cathode in
% 综合计算电堆每个单片电池的初始化流动、温度以及电压参数
global A_act i_current n n_coolant Lx_gas Lx_co nch_gas nch_co  
global width_co height_co width_an height_an width_ca height_ca
global Stoich_air_in Stoich_hyd_in P_sat_in T_mea RH_cathode RH_anode
global Stoich_air Stoich_hyd T_cell P_inlet_air P_inlet_hyd
global coolant_dens coolant_visc 
global delt_P_hyd delt_P_coolant delt_P_air
global T_in_air T_in_hyd T_in_coolant V
global m_coolant m_air m_hyd m_intake_coolant m_intake_air m_intake_hyd T_intake_coolant T_intake_air T_intake_hyd
global Output_V_internal_diagnostics
global ECSA_factor_cell

if nargin < 6 || isempty(options)
    options = struct();
end

options = normalize_pemfc_options(options);
model_timer = tic;

% 先赋无效值，确保 on_nonconvergence="return" 时所有输出均有定义。
CV_V = NaN;
T_max = NaN;
Outpower_net = NaN;
Lamda_min = NaN;
S_max = NaN;
Q_cathode_in = NaN;
eff_ac = NaN;
diagnostics = struct();
diagnostics.status = 'initializing';
diagnostics.converged = false;
diagnostics.valid_outputs = false;
diagnostics.outer_iterations = 0;
diagnostics.final_voltage_error = NaN;
diagnostics.voltage_error_history = zeros(0,1);
diagnostics.flow = struct('air', struct([]), 'hydrogen', struct([]), 'coolant', struct([]));
diagnostics.electrochemical_checks = struct([]);
diagnostics.electrochemical_failure = struct();
diagnostics.anode_humidity_checks = struct([]);
diagnostics.anode_humidity_failure = struct();
diagnostics.options = options;

 %% Step1: 获取各通道相关流动参数
format longE 
% 电堆、流场结构参数
n = 350;                            % 电堆的电池片数
n_coolant = n+1;                    % 电堆内部冷却流道的片数
A_act = 0.034925;                   % 单片电池的有效化学活性面积 m2
ECSA_factor_cell = normalize_ecsa_factor(options.ECSA_factor_cell,n);
options.ECSA_factor_cell = ECSA_factor_cell;
diagnostics.options = options;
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
i_current = I_test;                  % 电堆的工作电流密度A/m2
 T_in_air = options.T_air_in;         % 电堆进口空气工作温度 K
 T_in_hyd = options.T_hyd_in;         % 电堆进口氢气工作温度 K
 T_in_coolant = options.T_coolant_in; % 电堆进口冷却液工作温度 K
Q_coolant_in = Q_coolant_in_test;                 % 通入电堆进口的冷却液体积流量L/min
P_inlet_ca =101325*P_inlet_cathode_test;          % 电堆阴极通道进口压力
P_inlet_an = P_inlet_ca+10000;      % 电堆阳极通道进口压力 Pa
RH_cathode = RH_cathode_test;                     % 阴极通道相对湿度 100%
Stoich_air_in = Stoich_air_in_test;               % 阴极侧空气的化学当量比
RH_anode=options.RH_anode;          % 阳极相对湿度；未配置时保持原默认值 100%
 Stoich_hyd_in=options.Stoich_hyd_in; % 阳极侧氢气化学当量比；未配置时保持原默认值 1.8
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
 e_limit = options.voltage_tol;      % 设置各级电压收敛标准
 V_new=ones(n,1)*0.6;               % 初始化每级电池更新电压 V
 T_cell = options.T_initial;         % 计算初步预测的电堆温度 K
 P_sat_in=power(10,(1.4454e-7*power(T_cell-273.15,3)-9.1837e-5*power(T_cell-273.15,2)+0.02953*(T_cell-273.15)-2.1794))*101325; % 相对温度下，饱和湿蒸汽压力 Pa

 diagnostics.operating_conditions = struct( ...
     'I_A_m2', I_test, ...
     'P_cathode_atm', P_inlet_cathode_test, ...
     'P_cathode_Pa', P_inlet_ca, ...
     'P_anode_Pa', P_inlet_an, ...
     'Q_coolant_L_min', Q_coolant_in_test, ...
     'RH_cathode', RH_cathode_test, ...
     'RH_anode', RH_anode, ...
     'Stoich_air_in', Stoich_air_in_test, ...
     'Stoich_hyd_in', Stoich_hyd_in, ...
     'T_air_in_K', T_in_air, ...
     'T_hyd_in_K', T_in_hyd, ...
     'T_coolant_in_K', T_in_coolant, ...
     'T_initial_K', T_cell);

% 相对温度下，饱和湿蒸汽压力 Pa
 air_solver_options = select_flow_options(options.flow_options, 'air');
 hydrogen_solver_options = select_flow_options(options.flow_options, 'hydrogen');
 coolant_solver_options = select_flow_options(options.flow_options, 'coolant');
 air_solver_options.use_warm_start = false;
 air_solver_options.initial_Q_in = [];
 hydrogen_solver_options.use_warm_start = false;
 hydrogen_solver_options.initial_Q_in = [];
 anode_humidity_check = capture_anode_humidity_pressure_check( ...
     0,P_inlet_an,RH_anode,P_sat_in,T_cell);
 diagnostics.anode_humidity_checks = anode_humidity_check;
 if ~anode_humidity_check.valid
     diagnostics.status = anode_humidity_check.status;
     diagnostics.anode_humidity_failure = anode_humidity_check;
     diagnostics.elapsed_s = toc(model_timer);
     fprintf(['[steady initial] invalid anode humidity/pressure: ', ...
         'P_anode=%.6e Pa, RH_anode=%.6f, P_sat=%.6e Pa, ', ...
         'p_H2,dry=%.6e Pa\n'],P_inlet_an,RH_anode,P_sat_in, ...
         anode_humidity_check.dry_hydrogen_partial_pressure_Pa);
     handle_nonconvergence(options,diagnostics);
     return
 end
 if options.progress
     fprintf('\n[steady] initial flow solve started: T_cell=%.2f C, P_cathode=%.2f kPa\n', ...
         T_cell-273.15,P_inlet_ca/1000);
 end
 [m_air,m_intake_air,delt_P_air,air_info] = flow_u_air_in(P_inlet_ca,air_solver_options);       % 调用空气侧流动分配模型
 [m_hyd,m_intake_hyd,delt_P_hyd,hydrogen_info] = flow_u_hyd_out(P_inlet_an,hydrogen_solver_options);      % 调用氢气侧流动分配模型
 [m_coolant,m_intake_coolant,delt_P_coolant,coolant_info] = flow_u_coolant_in(Q_coolant_in,coolant_solver_options); % 调用冷却液侧流动分配模型
 coolant_info.reused = false;
 coolant_info.reuse_reason = 'initial_network_solve';
 coolant_info.source_iteration = 0;
 diagnostics.flow.air = air_info;
 diagnostics.flow.hydrogen = hydrogen_info;
 diagnostics.flow.coolant = coolant_info;
 if options.progress
     print_flow_progress('initial',air_info,hydrogen_info,coolant_info);
 end
 coolant_cache = make_coolant_cache(Q_coolant_in,T_in_coolant,coolant_dens,coolant_visc, ...
     n_coolant,nch_co,width_co,height_co,m_coolant,m_intake_coolant,delt_P_coolant,coolant_info);
 T_mea = nan(n,1);
 V = V_new;
 [flow_ok, flow_status] = check_flow_convergence(air_info,hydrogen_info,coolant_info);
 if ~flow_ok
     diagnostics.status = flow_status;
     if options.progress
         fprintf('[steady] stopped before thermal/electrical coupling: %s\n',flow_status);
     end
     diagnostics.final = capture_final_snapshot(V,T_mea,P_inlet_air,P_inlet_hyd,m_air,m_hyd,m_coolant,m_intake_air,m_intake_hyd,m_intake_coolant,Stoich_air,Stoich_hyd,delt_P_air,delt_P_hyd,delt_P_coolant);
     diagnostics.elapsed_s = toc(model_timer);
     handle_nonconvergence(options,diagnostics);
     return
 end

%% Step3:迭代求解每级单电池的输出电压、以及工作电压
 max_error_V = 1;                       % 初始化最大电压差
 times = 0;
 voltage_error_history = nan(options.max_outer_iter,1);
 flow_failed = false;
 while (max_error_V >= e_limit || times < options.min_outer_iter) && times < options.max_outer_iter
    if options.progress
        fprintf('\n[steady outer %d/%d] coupling iteration started\n',times+1,options.max_outer_iter);
    end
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

    Output_V_internal_diagnostics = struct();
    if options.verbose
        tic
        V_new =Output_V(T_mea);
        toc
    else
        V_new =Output_V(T_mea);
    end

    current_outer_iteration = times+1;
    voltage_check = capture_electrochemical_check(current_outer_iteration,V_new,Output_V_internal_diagnostics);
    if isempty(diagnostics.electrochemical_checks)
        diagnostics.electrochemical_checks = voltage_check;
    else
        diagnostics.electrochemical_checks(end+1) = voltage_check;
    end
    fprintf(['[steady outer %d] Output_V check: isreal=%d, all_finite=%d, ', ...
        'max(abs(imag(V_new)))=%.6e V, min(real(V_new))=%.6e V\n'], ...
        current_outer_iteration,voltage_check.isreal_voltage,voltage_check.all_finite_voltage, ...
        voltage_check.max_abs_imag_voltage,voltage_check.min_real_voltage);

    if ~voltage_check.isreal_voltage || ~voltage_check.all_finite_voltage
        times = current_outer_iteration;
        if ~voltage_check.nernst_partial_pressure_valid
            diagnostics.status = 'invalid_nernst_partial_pressure';
        elseif ~voltage_check.isreal_voltage
            diagnostics.status = 'electrochemical_nonreal_voltage';
        else
            diagnostics.status = 'electrochemical_nonfinite_voltage';
        end
        diagnostics.converged = false;
        diagnostics.valid_outputs = false;
        diagnostics.outer_iterations = times;
        diagnostics.final_voltage_error = NaN;
        voltage_error_history(times) = NaN;
        diagnostics.voltage_error_history = voltage_error_history(1:times);
        diagnostics.electrochemical_failure = capture_electrochemical_failure( ...
            voltage_check,V_new,T_mea,P_inlet_air,P_inlet_hyd,Stoich_air,Stoich_hyd);
        diagnostics.final = capture_final_snapshot(V,T_mea,P_inlet_air,P_inlet_hyd, ...
            m_air,m_hyd,m_coolant,m_intake_air,m_intake_hyd,m_intake_coolant, ...
            Stoich_air,Stoich_hyd,delt_P_air,delt_P_hyd,delt_P_coolant);
        diagnostics.final = attach_available_nernst_pressures( ...
            diagnostics.final,voltage_check.output_v_internal.nernst);
        diagnostics.final.V_new_rejected = V_new;
        diagnostics.elapsed_s = toc(model_timer);
        fprintf(['[steady outer %d] Output_V internal: min(real(C_O2))=%.6e mol/m^3, ', ...
            'min(real(C_H2))=%.6e mol/m^3, saturation=[%.6e, %.6e], lambda=[%.6e, %.6e]\n'], ...
            times,voltage_check.min_C_O2,voltage_check.min_C_H2, ...
            voltage_check.liquid_saturation_min,voltage_check.liquid_saturation_max, ...
            voltage_check.membrane_water_content_min,voltage_check.membrane_water_content_max);
        if ~voltage_check.nernst_partial_pressure_valid
            fprintf(['[steady outer %d] invalid Nernst partial pressure: min p_H2=%.6e Pa at cell %g, ', ...
                'min p_O2=%.6e Pa at cell %g\n'],times, ...
                voltage_check.min_p_H2_inlet,voltage_check.min_p_H2_cell_index, ...
                voltage_check.min_p_O2_inlet,voltage_check.min_p_O2_cell_index);
        end
        fprintf('[steady outer %d] stopped before the next Output_T: status=%s\n', ...
            times,diagnostics.status);
        handle_nonconvergence(options,diagnostics);
        return
    end

    T_cell_new = sum(T_mea)/n;   % 更新电堆的整体工作温度
    times=times+1;
    max_error_V=max(abs(V-V_new));
    voltage_error_history(times)=max_error_V;
    if options.progress
        fprintf('[steady outer %d] max cell-voltage change = %.6e V (tol %.1e V), mean T_cell = %.3f C\n', ...
            times,max_error_V,e_limit,T_cell_new-273.15);
        fprintf('[steady outer %d] updating flow networks...\n',times);
    end
    % 更新电堆的运行工作参数
    T_cell = T_cell_new;
    P_sat_in=power(10,(1.4454e-7*power(T_cell-273.15,3)-9.1837e-5*power(T_cell-273.15,2)+0.02953*(T_cell-273.15)-2.1794))*101325;
    anode_humidity_check = capture_anode_humidity_pressure_check( ...
        times,P_inlet_an,RH_anode,P_sat_in,T_cell);
    diagnostics.anode_humidity_checks(end+1) = anode_humidity_check;
    if ~anode_humidity_check.valid
        flow_failed = true;
        diagnostics.status = anode_humidity_check.status;
        diagnostics.anode_humidity_failure = anode_humidity_check;
        fprintf(['[steady outer %d] invalid anode humidity/pressure before flow solve: ', ...
            'P_anode=%.6e Pa, RH_anode=%.6f, P_sat=%.6e Pa, ', ...
            'p_H2,dry=%.6e Pa\n'],times,P_inlet_an,RH_anode,P_sat_in, ...
            anode_humidity_check.dry_hydrogen_partial_pressure_Pa);
        break
    end
    previous_air_Q_in = m_intake_air;
    previous_hydrogen_Q_in = m_intake_hyd;
    previous_air_info = air_info;
    previous_hydrogen_info = hydrogen_info;
    air_iteration_options = air_solver_options;
    air_iteration_options.use_warm_start = options.flow_options.use_warm_start_air && previous_air_info.converged;
    air_iteration_options.initial_Q_in = previous_air_Q_in;
    hydrogen_iteration_options = hydrogen_solver_options;
    hydrogen_iteration_options.use_warm_start = options.flow_options.use_warm_start_hydrogen && previous_hydrogen_info.converged;
    hydrogen_iteration_options.initial_Q_in = previous_hydrogen_Q_in;
    [m_air,m_intake_air,delt_P_air,air_info] = flow_u_air_in(P_inlet_ca,air_iteration_options);       % 调用空气侧流动分配模型
    [m_hyd,m_intake_hyd,delt_P_hyd,hydrogen_info] = flow_u_hyd_out(P_inlet_an,hydrogen_iteration_options);      % 调用氢气侧流动分配模型

    [coolant_cache_valid,coolant_reuse_reason] = coolant_network_cache_is_valid(coolant_cache, ...
        Q_coolant_in,T_in_coolant,coolant_dens,coolant_visc,n_coolant,nch_co,width_co,height_co);
    if options.flow_options.reuse_coolant_solution && coolant_cache_valid
        [m_coolant,m_intake_coolant,delt_P_coolant,coolant_info] = ...
            reuse_coolant_network_cache(coolant_cache,coolant_reuse_reason);
    else
        [m_coolant,m_intake_coolant,delt_P_coolant,coolant_info] = flow_u_coolant_in(Q_coolant_in,coolant_solver_options);
        coolant_info.reused = false;
        if options.flow_options.reuse_coolant_solution
            coolant_info.reuse_reason = coolant_reuse_reason;
        else
            coolant_info.reuse_reason = 'reuse_disabled';
        end
        coolant_info.source_iteration = times;
        coolant_cache = make_coolant_cache(Q_coolant_in,T_in_coolant,coolant_dens,coolant_visc, ...
            n_coolant,nch_co,width_co,height_co,m_coolant,m_intake_coolant,delt_P_coolant,coolant_info);
        coolant_cache.source_iteration = times;
    end
    diagnostics.flow.air(end+1) = air_info;
    diagnostics.flow.hydrogen(end+1) = hydrogen_info;
    diagnostics.flow.coolant(end+1) = coolant_info;
    if options.progress
        print_flow_progress(sprintf('outer %d',times),air_info,hydrogen_info,coolant_info);
    end
    [flow_ok, flow_status] = check_flow_convergence(air_info,hydrogen_info,coolant_info);
    if ~flow_ok
        flow_failed = true;
        diagnostics.status = flow_status;
        break
    end
 end
 V = V_new;
 diagnostics.outer_iterations = times;
 diagnostics.final_voltage_error = max_error_V;
 diagnostics.voltage_error_history = voltage_error_history(1:times);
 diagnostics.converged = ~flow_failed && times >= options.min_outer_iter && isfinite(max_error_V) && max_error_V < e_limit;
 if options.progress
     fprintf('\n[steady] coupling finished: converged=%d, outer_iterations=%d, final voltage change=%.6e V (tol %.1e V)\n', ...
         diagnostics.converged,times,max_error_V,e_limit);
 end
 if ~diagnostics.converged
     if ~flow_failed
         diagnostics.status = 'outer_nonconvergence';
     end
     diagnostics.final = capture_final_snapshot(V,T_mea,P_inlet_air,P_inlet_hyd,m_air,m_hyd,m_coolant,m_intake_air,m_intake_hyd,m_intake_coolant,Stoich_air,Stoich_hyd,delt_P_air,delt_P_hyd,delt_P_coolant);
     diagnostics.elapsed_s = toc(model_timer);
     handle_nonconvergence(options,diagnostics);
     return
 end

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

if options.enable_post_output
    [V_matrix,S_matrix,Lamda_matrix,Cgas_matrix,Cvap_matrix,T_matrix,post_output_diagnostics]=Post_Output_V(T_mea);
    diagnostics.post_output = post_output_diagnostics;
else
    V_matrix(:) = NaN;
    S_matrix(:) = NaN;
    Lamda_matrix(:) = NaN;
    Cgas_matrix(:) = NaN;
    Cvap_matrix(:) = NaN;
    T_matrix(:) = NaN;
    diagnostics.post_output = struct();
end

if options.enable_post_output && isfield(diagnostics.post_output,'nernst') && ...
        ~diagnostics.post_output.nernst.valid
    diagnostics.status = 'invalid_nernst_partial_pressure';
    diagnostics.converged = false;
    diagnostics.valid_outputs = false;
    diagnostics.final = capture_final_snapshot(V,T_mea,P_inlet_air,P_inlet_hyd, ...
        m_air,m_hyd,m_coolant,m_intake_air,m_intake_hyd,m_intake_coolant, ...
        Stoich_air,Stoich_hyd,delt_P_air,delt_P_hyd,delt_P_coolant);
    diagnostics.final = attach_post_output_snapshot(diagnostics.final,V_matrix,S_matrix, ...
        Lamda_matrix,Cgas_matrix,Cvap_matrix,T_matrix,RH_cathode,RH_anode);
    diagnostics.final.nernst = diagnostics.post_output.nernst;
    diagnostics.elapsed_s = toc(model_timer);
    fprintf(['[steady post] invalid Nernst partial pressure: min p_H2=%.6e Pa at cell %g, ', ...
        'min p_O2=%.6e Pa at cell %g\n'], ...
        diagnostics.post_output.nernst.min_p_H2_inlet,diagnostics.post_output.nernst.min_p_H2_cell_index, ...
        diagnostics.post_output.nernst.min_p_O2_inlet,diagnostics.post_output.nernst.min_p_O2_cell_index);
    handle_nonconvergence(options,diagnostics);
    return
end
     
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
h = 0;    % 高空飞行海拔 m
Q_cathode_in = 4*sum(m_air); % 电堆阴极进口流量质量 kg/s
if options.enable_compressor
    [power_ac,eff_ac] = enviroment_ac(h,P_inlet_ca,Q_cathode_in);  % 空压机耗功（考虑效率）
else
    power_ac = 0;
    eff_ac = NaN;
end

Outpower_net = Outpower_all-power_pump-power_ac;  % 系统净输出功率


S_max = max(S_matrix(:,4));                       % 最高液态水量（于cathode侧）
Lamda_min = min(Lamda_matrix(:,3));               % 最低膜态水含量（于anode侧）
T_max = max(T_mea)-273.15;                        % 膜的最高温度
obj = [CV_V,Outpower_net,Lamda_min,S_max,T_max];
output_values = [CV_V,T_max,Outpower_net,Lamda_min,S_max,Q_cathode_in,eff_ac];
diagnostics.valid_outputs = options.enable_post_output && options.enable_compressor && ...
    isreal(output_values) && all(isfinite(output_values));
if diagnostics.valid_outputs
    diagnostics.status = 'converged';
elseif ~options.enable_post_output
    diagnostics.status = 'completed_without_post_output';
elseif ~options.enable_compressor
    diagnostics.status = 'completed_without_compressor';
else
    diagnostics.status = 'invalid_outputs';
end
diagnostics.final = capture_final_snapshot(V,T_mea,P_inlet_air,P_inlet_hyd,m_air,m_hyd,m_coolant,m_intake_air,m_intake_hyd,m_intake_coolant,Stoich_air,Stoich_hyd,delt_P_air,delt_P_hyd,delt_P_coolant);
diagnostics.final = attach_post_output_snapshot(diagnostics.final,V_matrix,S_matrix,Lamda_matrix,Cgas_matrix,Cvap_matrix,T_matrix,RH_cathode,RH_anode);
diagnostics.elapsed_s = toc(model_timer);
    
%% Step 6: 将数据传输到表中
if options.save_results
    formatSpec = "%datm-%dRH-%dSt-%dslpm";
    var = sprintf(formatSpec,P_inlet_cathode_test, RH_cathode_test, Stoich_air_in_test, Q_coolant_in_test);
    if abs(RH_anode-1.0) > eps
        rh_anode_token = regexprep(sprintf('%.6g',RH_anode),'\.','p');
        var = sprintf('%s-RHa%s',var,rh_anode_token);
    end
    if ~isempty(options.case_tag)
        safe_case_tag = regexprep(options.case_tag, '[^A-Za-z0-9_-]', '_');
        var = sprintf('%s-%s', var, safe_case_tag);
    end
    filename = strcat(var, '.mat');
    folderPath = options.output_dir;

    if ~exist(folderPath, 'dir')
        mkdir(folderPath);
    end

    fullPath = fullfile(folderPath, filename);
    save(fullPath, 'obj','T_mea','P_inlet_air','P_inlet_hyd', 'm_intake_air','m_intake_hyd','Q_cathode_in','V_matrix', 'S_matrix', 'Lamda_matrix', 'Cgas_matrix', 'Cvap_matrix', 'T_matrix', 'diagnostics');
    if options.verbose
        disp(['mat文件已成功写入: ', fullPath]);
    end
end

end

function options = normalize_pemfc_options(options)
defaults = struct();
defaults.T_air_in = 75+273.15;
defaults.T_hyd_in = 75+273.15;
defaults.T_coolant_in = 75+273.15;
defaults.T_initial = 353.15;
defaults.RH_anode = 1.0;
defaults.Stoich_hyd_in = 1.8;
defaults.voltage_tol = 8.0e-5;
defaults.min_outer_iter = 11;
defaults.max_outer_iter = 200;
defaults.flow_options = struct();
defaults.save_results = true;
defaults.output_dir = 'sensitivity_data_8000';
defaults.case_tag = '';
defaults.enable_post_output = true;
defaults.enable_compressor = true;
defaults.on_nonconvergence = 'error';
defaults.verbose = true;
defaults.progress = false;
defaults.ECSA_factor_cell = 1;

if ~isstruct(options) || ~isscalar(options)
    error('PemfcSteady:InvalidOptions','options 必须是标量 struct。');
end
option_names = fieldnames(options);
for i = 1:numel(option_names)
    name = option_names{i};
    if ~isfield(defaults,name)
        error('PemfcSteady:UnknownOption','未知 options 字段: %s',name);
    end
    defaults.(name) = options.(name);
end
options = defaults;

validateattributes(options.T_air_in, {'numeric'}, {'scalar','real','finite','positive'}, mfilename, 'options.T_air_in');
validateattributes(options.T_hyd_in, {'numeric'}, {'scalar','real','finite','positive'}, mfilename, 'options.T_hyd_in');
validateattributes(options.T_coolant_in, {'numeric'}, {'scalar','real','finite','positive'}, mfilename, 'options.T_coolant_in');
validateattributes(options.T_initial, {'numeric'}, {'scalar','real','finite','positive'}, mfilename, 'options.T_initial');
validateattributes(options.RH_anode, {'numeric'}, {'scalar','real','finite','>=',0,'<=',1}, mfilename, 'options.RH_anode');
validateattributes(options.Stoich_hyd_in, {'numeric'}, {'scalar','real','finite','positive'}, mfilename, 'options.Stoich_hyd_in');
validateattributes(options.voltage_tol, {'numeric'}, {'scalar','real','finite','positive'}, mfilename, 'options.voltage_tol');
validateattributes(options.min_outer_iter, {'numeric'}, {'scalar','real','finite','integer','nonnegative'}, mfilename, 'options.min_outer_iter');
validateattributes(options.max_outer_iter, {'numeric'}, {'scalar','real','finite','integer','positive'}, mfilename, 'options.max_outer_iter');
validateattributes(options.save_results, {'logical','numeric'}, {'scalar'}, mfilename, 'options.save_results');
validateattributes(options.enable_post_output, {'logical','numeric'}, {'scalar'}, mfilename, 'options.enable_post_output');
validateattributes(options.enable_compressor, {'logical','numeric'}, {'scalar'}, mfilename, 'options.enable_compressor');
validateattributes(options.verbose, {'logical','numeric'}, {'scalar'}, mfilename, 'options.verbose');
validateattributes(options.progress, {'logical','numeric'}, {'scalar'}, mfilename, 'options.progress');
validateattributes(options.ECSA_factor_cell,{'numeric'}, ...
    {'vector','real','finite','positive'},mfilename,'options.ECSA_factor_cell');
if ~isstruct(options.flow_options) || ~isscalar(options.flow_options)
    error('PemfcSteady:InvalidFlowOptions','options.flow_options 必须是标量 struct。');
end

options.save_results = logical(options.save_results);
options.enable_post_output = logical(options.enable_post_output);
options.enable_compressor = logical(options.enable_compressor);
options.verbose = logical(options.verbose);
options.progress = logical(options.progress);
options.output_dir = char(string(options.output_dir));
options.case_tag = char(string(options.case_tag));
options.on_nonconvergence = lower(char(string(options.on_nonconvergence)));
if ~ismember(options.on_nonconvergence, {'error','return'})
    error('PemfcSteady:InvalidNonConvergenceMode','options.on_nonconvergence 必须为 "error" 或 "return"。');
end
if ~isfield(options.flow_options,'max_iterations')
    options.flow_options.max_iterations = 10000;
end
if ~isfield(options.flow_options,'verbose')
    options.flow_options.verbose = options.verbose;
end
if ~isfield(options.flow_options,'use_warm_start_air'), options.flow_options.use_warm_start_air = true; end
if ~isfield(options.flow_options,'use_warm_start_hydrogen'), options.flow_options.use_warm_start_hydrogen = true; end
if ~isfield(options.flow_options,'reuse_coolant_solution'), options.flow_options.reuse_coolant_solution = true; end
if ~isfield(options.flow_options,'residual_warning_limit'), options.flow_options.residual_warning_limit = 1.0; end
if ~isfield(options.flow_options,'progress'), options.flow_options.progress = options.progress; end
if ~isfield(options.flow_options,'progress_interval'), options.flow_options.progress_interval = 250; end
validateattributes(options.flow_options.use_warm_start_air,{'logical','numeric'},{'scalar'},mfilename,'options.flow_options.use_warm_start_air');
validateattributes(options.flow_options.use_warm_start_hydrogen,{'logical','numeric'},{'scalar'},mfilename,'options.flow_options.use_warm_start_hydrogen');
validateattributes(options.flow_options.reuse_coolant_solution,{'logical','numeric'},{'scalar'},mfilename,'options.flow_options.reuse_coolant_solution');
validateattributes(options.flow_options.residual_warning_limit,{'numeric'},{'scalar','real','finite','nonnegative'},mfilename,'options.flow_options.residual_warning_limit');
validateattributes(options.flow_options.progress,{'logical','numeric'},{'scalar'},mfilename,'options.flow_options.progress');
validateattributes(options.flow_options.progress_interval,{'numeric'},{'scalar','real','finite','integer','positive'},mfilename,'options.flow_options.progress_interval');
options.flow_options.use_warm_start_air = logical(options.flow_options.use_warm_start_air);
options.flow_options.use_warm_start_hydrogen = logical(options.flow_options.use_warm_start_hydrogen);
options.flow_options.reuse_coolant_solution = logical(options.flow_options.reuse_coolant_solution);
options.flow_options.progress = logical(options.flow_options.progress);
end

function selected = select_flow_options(flow_options, solver_name)
selected = struct();
common_names = {'tolerance','max_iterations','verbose','residual_warning_limit','progress','progress_interval'};
for i = 1:numel(common_names)
    name = common_names{i};
    if isfield(flow_options,name)
        selected.(name) = flow_options.(name);
    end
end
if isfield(flow_options,solver_name)
    override = flow_options.(solver_name);
    if ~isstruct(override) || ~isscalar(override)
        error('PemfcSteady:InvalidFlowOptions','options.flow_options.%s 必须是标量 struct。',solver_name);
    end
    override_names = fieldnames(override);
    for i = 1:numel(override_names)
        selected.(override_names{i}) = override.(override_names{i});
    end
end
switch solver_name
    case 'air'
        selected.use_warm_start = flow_options.use_warm_start_air;
    case 'hydrogen'
        selected.use_warm_start = flow_options.use_warm_start_hydrogen;
end
end

function [ok,status] = check_flow_convergence(air_info,hydrogen_info,coolant_info)
ok = false;
if ~air_info.converged
    status = ['air_flow_',air_info.stop_reason];
elseif ~hydrogen_info.converged
    status = ['hydrogen_flow_',hydrogen_info.stop_reason];
elseif ~coolant_info.converged
    status = ['coolant_flow_',coolant_info.stop_reason];
else
    ok = true;
    status = 'flow_converged';
end
end

function print_flow_progress(label,air_info,hydrogen_info,coolant_info)
fprintf('[steady %s] air: iter=%d, delt_u=%.3e, residual=%.3e Pa, status=%s, warm=%d, fallback=%d\n', ...
    label,air_info.iterations,air_info.final_error,air_info.final_residual,air_info.stop_reason, ...
    air_info.warm_started,air_info.fallback_to_cold);
fprintf('[steady %s] hydrogen: iter=%d, delt_u=%.3e, residual=%.3e Pa, status=%s, warm=%d, fallback=%d\n', ...
    label,hydrogen_info.iterations,hydrogen_info.final_error,hydrogen_info.final_residual,hydrogen_info.stop_reason, ...
    hydrogen_info.warm_started,hydrogen_info.fallback_to_cold);
fprintf('[steady %s] coolant: iter=%d, delt_u=%.3e, residual=%.3e Pa, status=%s, reused=%d, source_outer=%d\n', ...
    label,coolant_info.iterations,coolant_info.final_error,coolant_info.final_residual,coolant_info.stop_reason, ...
    coolant_info.reused,coolant_info.source_iteration);
end

function check = capture_electrochemical_check(iteration,V_new,internal_diagnostics)
V_values = V_new(:);
finite_real_values = real(V_values(isfinite(real(V_values))));
if isempty(finite_real_values)
    min_real_voltage = NaN;
else
    min_real_voltage = min(finite_real_values);
end
if isempty(V_values)
    max_abs_imag_voltage = NaN;
else
    max_abs_imag_voltage = max(abs(imag(V_values)));
end
internal = normalize_output_v_internal_diagnostics(internal_diagnostics);
check = struct( ...
    'outer_iteration',iteration, ...
    'isreal_voltage',isreal(V_values), ...
    'all_finite_voltage',all(isfinite(real(V_values)) & isfinite(imag(V_values))), ...
    'max_abs_imag_voltage',max_abs_imag_voltage, ...
    'min_real_voltage',min_real_voltage, ...
    'nernst_partial_pressure_valid',internal.nernst.valid, ...
    'nernst_partial_pressure_status',internal.nernst.status, ...
    'min_p_H2_inlet',internal.nernst.min_p_H2_inlet, ...
    'min_p_H2_cell_index',internal.nernst.min_p_H2_cell_index, ...
    'min_p_O2_inlet',internal.nernst.min_p_O2_inlet, ...
    'min_p_O2_cell_index',internal.nernst.min_p_O2_cell_index, ...
    'min_C_O2',internal.C_O2.minimum_real, ...
    'max_abs_imag_C_O2',internal.C_O2.maximum_abs_imag, ...
    'min_C_H2',internal.C_H2.minimum_real, ...
    'max_abs_imag_C_H2',internal.C_H2.maximum_abs_imag, ...
    'liquid_saturation_min',internal.liquid_saturation.minimum_real, ...
    'liquid_saturation_max',internal.liquid_saturation.maximum_real, ...
    'membrane_water_content_min',internal.membrane_water_content.minimum_real, ...
    'membrane_water_content_max',internal.membrane_water_content.maximum_real, ...
    'output_v_internal',internal);
end

function failure = capture_electrochemical_failure(check,V_new,T_mea,P_inlet_air,P_inlet_hyd,Stoich_air,Stoich_hyd)
global RH_cathode RH_anode
failure = check;
failure.V_new = V_new;
failure.T_mea = T_mea;
failure.P_inlet_air = P_inlet_air;
failure.P_inlet_hyd = P_inlet_hyd;
failure.Stoich_air = Stoich_air;
failure.Stoich_hyd = Stoich_hyd;
failure.RH_cathode = RH_cathode;
failure.RH_anode = RH_anode;
end

function internal = normalize_output_v_internal_diagnostics(raw)
empty_summary = struct('minimum_real',NaN,'maximum_real',NaN, ...
    'maximum_abs_imag',NaN,'isreal',false,'all_finite',false,'size',[0 0]);
empty_nernst = struct('valid',true,'status','unavailable', ...
    'p_H2_inlet',zeros(0,1),'p_O2_inlet',zeros(0,1), ...
    'min_p_H2_inlet',NaN,'min_p_H2_cell_index',NaN, ...
    'min_p_O2_inlet',NaN,'min_p_O2_cell_index',NaN, ...
    'invalid_H2_cell_indices',zeros(0,1),'invalid_O2_cell_indices',zeros(0,1), ...
    'nernst_partial_pressure_basis','unavailable');
internal = struct('nernst',empty_nernst,'C_O2',empty_summary,'C_H2',empty_summary, ...
    'liquid_saturation',empty_summary,'membrane_water_content',empty_summary);
if ~isstruct(raw) || ~isscalar(raw)
    return
end
names = fieldnames(internal);
for i = 1:numel(names)
    if isfield(raw,names{i}) && isstruct(raw.(names{i}))
        internal.(names{i}) = raw.(names{i});
    end
end
end

function snapshot = capture_final_snapshot(V,T_mea,P_inlet_air,P_inlet_hyd,m_air,m_hyd,m_coolant,m_intake_air,m_intake_hyd,m_intake_coolant,Stoich_air,Stoich_hyd,delt_P_air,delt_P_hyd,delt_P_coolant)
global RH_cathode RH_anode
snapshot = struct();
snapshot.V = V;
snapshot.T_mea = T_mea;
snapshot.P_inlet_air = P_inlet_air;
snapshot.P_inlet_hyd = P_inlet_hyd;
snapshot.m_air = m_air;
snapshot.m_hyd = m_hyd;
snapshot.m_coolant = m_coolant;
snapshot.m_intake_air = m_intake_air;
snapshot.m_intake_hyd = m_intake_hyd;
snapshot.m_intake_coolant = m_intake_coolant;
snapshot.Stoich_air = Stoich_air;
snapshot.Stoich_hyd = Stoich_hyd;
snapshot.RH_cathode = RH_cathode;
snapshot.RH_anode = RH_anode;
snapshot.delt_P_air = delt_P_air;
snapshot.delt_P_hyd = delt_P_hyd;
snapshot.delt_P_coolant = delt_P_coolant;
end

function check = capture_anode_humidity_pressure_check(iteration,P_anode,RH_anode,P_sat,T_cell)
water_vapor_partial_pressure = RH_anode*P_sat;
dry_hydrogen_partial_pressure = P_anode-water_vapor_partial_pressure;
valid = isfinite(P_anode) && isfinite(RH_anode) && isfinite(P_sat) && ...
    isfinite(T_cell) && dry_hydrogen_partial_pressure>0;
if valid
    status = 'valid';
else
    status = 'invalid_anode_humidity_pressure';
end
check = struct( ...
    'outer_iteration',iteration, ...
    'valid',valid, ...
    'status',status, ...
    'RH_anode',RH_anode, ...
    'T_cell_K',T_cell, ...
    'P_anode_Pa',P_anode, ...
    'P_sat_Pa',P_sat, ...
    'water_vapor_partial_pressure_Pa',water_vapor_partial_pressure, ...
    'dry_hydrogen_partial_pressure_Pa',dry_hydrogen_partial_pressure, ...
    'basis','P_H2,dry=P_anode-RH_anode*P_sat(T_cell); must be positive before flow solve.');
end

function snapshot = attach_post_output_snapshot(snapshot,V_matrix,S_matrix,Lamda_matrix,Cgas_matrix,Cvap_matrix,T_matrix,RH_cathode,RH_anode)
% 保存 Post_Output_V 已有输出，并按其 Get_concentration 假设重建通道平均分压。
% 阴极：p_O2,in = 0.21*(P_air-RH_cathode*P_sat)，
%       p_O2,ch = p_O2,in*(1-0.5/Stoich_air)。
% 阳极：p_H2,in = P_hyd-RH_anode*P_sat，
%       p_H2,ch = p_H2,in*(1-0.5/Stoich_hyd)。
snapshot.V_matrix = V_matrix;
snapshot.S_matrix = S_matrix;
snapshot.Lamda_matrix = Lamda_matrix;
snapshot.Cgas_matrix = Cgas_matrix;
snapshot.Cvap_matrix = Cvap_matrix;
snapshot.T_matrix = T_matrix;

T_local = snapshot.T_mea(:);
P_sat_local = power(10,(1.4454e-7*power(T_local-273.15,3) ...
    -9.1837e-5*power(T_local-273.15,2)+0.02953*(T_local-273.15)-2.1794))*101325;
[~,nernst_diagnostics] = compute_nernst_partial_pressures( ...
    snapshot.P_inlet_hyd,snapshot.P_inlet_air,RH_anode,RH_cathode,P_sat_local,101325);
p_O2_inlet = nernst_diagnostics.p_O2_inlet;
p_H2_inlet = nernst_diagnostics.p_H2_inlet;
snapshot.P_sat_local = P_sat_local;
snapshot.p_O2_inlet = p_O2_inlet;
snapshot.p_H2_inlet = p_H2_inlet;
snapshot.p_O2_channel = p_O2_inlet.*(1-0.5./snapshot.Stoich_air(:));
snapshot.p_H2_channel = p_H2_inlet.*(1-0.5./snapshot.Stoich_hyd(:));
% 保留旧字段别名，避免已有结果读取脚本失效。
snapshot.p_O2 = snapshot.p_O2_channel;
snapshot.p_H2 = snapshot.p_H2_channel;

if size(Cgas_matrix,2)>=10
    snapshot.C_O2_ccl = Cgas_matrix(:,5);
    snapshot.C_H2_acl = Cgas_matrix(:,10);
    snapshot.p_O2_catalyst = snapshot.C_O2_ccl.*8.314.*T_local;
    snapshot.p_H2_catalyst = snapshot.C_H2_acl.*8.314.*T_local;
else
    snapshot.C_O2_ccl = NaN(size(T_local));
    snapshot.C_H2_acl = NaN(size(T_local));
    snapshot.p_O2_catalyst = NaN(size(T_local));
    snapshot.p_H2_catalyst = NaN(size(T_local));
end
snapshot.partial_pressure_basis = ['Entrance partial pressures use local manifold pressure, ', ...
    'humidity and saturation pressure; channel averages multiply entrance values by ', ...
    '(1-0.5/local stoichiometry).'];
snapshot.catalyst_partial_pressure_basis = ['C_O2_ccl=(C_O2(:,3)+C_O2(:,4))/2 and ', ...
    'C_H2_acl=(C_H2(:,3)+C_H2(:,4))/2 from Post_Output_V; p=C*R_gas*T with R_gas=8.314 J/(mol K).'];
snapshot.nernst_partial_pressure_basis = nernst_diagnostics.nernst_partial_pressure_basis;
snapshot.nernst_partial_pressure_diagnostics = nernst_diagnostics;
end

function snapshot = attach_available_nernst_pressures(snapshot,nernst_diagnostics)
if ~isstruct(nernst_diagnostics) || ~isfield(nernst_diagnostics,'p_H2_inlet') || ...
        ~isfield(nernst_diagnostics,'p_O2_inlet')
    return
end
snapshot.p_H2_inlet = nernst_diagnostics.p_H2_inlet;
snapshot.p_O2_inlet = nernst_diagnostics.p_O2_inlet;
snapshot.p_H2_channel = snapshot.p_H2_inlet.*(1-0.5./snapshot.Stoich_hyd(:));
snapshot.p_O2_channel = snapshot.p_O2_inlet.*(1-0.5./snapshot.Stoich_air(:));
snapshot.p_H2 = snapshot.p_H2_channel;
snapshot.p_O2 = snapshot.p_O2_channel;
snapshot.p_H2_catalyst = NaN(size(snapshot.p_H2_inlet));
snapshot.p_O2_catalyst = NaN(size(snapshot.p_O2_inlet));
snapshot.partial_pressure_basis = ['Entrance partial pressures are the raw Nernst inputs; ', ...
    'channel averages multiply them by (1-0.5/local stoichiometry).'];
snapshot.catalyst_partial_pressure_basis = 'Unavailable because Post_Output_V was not reached.';
snapshot.nernst_partial_pressure_basis = nernst_diagnostics.nernst_partial_pressure_basis;
snapshot.nernst_partial_pressure_diagnostics = nernst_diagnostics;
end

function handle_nonconvergence(options,diagnostics)
if strcmp(options.on_nonconvergence,'error')
    error('PemfcSteady:NonConvergence', ...
        '稳态求解未收敛: status=%s, outer_iterations=%d, final_voltage_error=%.6e。', ...
        diagnostics.status, diagnostics.outer_iterations, diagnostics.final_voltage_error);
end
end

function cache = make_coolant_cache(Q,T,density,viscosity,n_coolant,nch_co,width_co,height_co,m_coolant,m_intake_coolant,delt_P_coolant,info)
cache = struct();
cache.Q_coolant_in = Q;
cache.T_in_coolant = T;
cache.coolant_dens = density;
cache.coolant_visc = viscosity;
cache.n_coolant = n_coolant;
cache.nch_co = nch_co;
cache.width_co = width_co;
cache.height_co = height_co;
cache.m_coolant = m_coolant;
cache.m_intake_coolant = m_intake_coolant;
cache.delt_P_coolant = delt_P_coolant;
cache.info = info;
cache.source_iteration = info.source_iteration;
end

function factor = normalize_ecsa_factor(value,n_cell)
if isscalar(value)
    factor = repmat(value,n_cell,1);
elseif numel(value) == n_cell
    factor = value(:);
else
    error('PemfcSteady:InvalidECSAFactor', ...
        'options.ECSA_factor_cell must be scalar or contain %d values.',n_cell);
end
end
