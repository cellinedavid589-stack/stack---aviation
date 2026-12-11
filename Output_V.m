function [V,water_state,diagnostics]=Output_V(T_mea,inlet,electrical_solver,water_parameters)
% Optional explicit inlet: air/hyd p_water_Pa and p_reactant_Pa (Nx1 Pa)
% plus composition provenance. Omitted/[] keeps the original RH boundary.
% T_mea Nx1 K; output V Nx1 V. No physical time advance; caches are guesses.
% Flux-water cached_fast accepts small boundary changes (see human read/64).
% water_parallel_workers=0 is serial; positive M requires an existing process
% pool with at least M workers, created by the experiment layer.
% Optional water_state: explicit final Pl_all/C_vap/lamda_all/lamda/s_a/s_c/
% T_all arrays (Pa, mol/m3, dimensionless, K). Optional diagnostics: same
% observations as Output_V_internal_diagnostics, without reading a global.
% water_parameters: geometry/material from pemfc_water_parameters and
% channel_model ('well_mixed_equilibrium' default, or prescribed local C).
% Optional electrical_solver(b,w) replaces the old electrical equations.
% 2026-12-10: CCL/membrane water-interface diagonal uses the CCL
% diffusivity on the CCL side, matching its adjacent-node flux coefficient.
% 2026-12-10: liquid phase-change sources use porous-layer columns 2:4/6:8;
% upstream cathode layers carry full j/(2F), CCL gradient carries half.
% water_solver='flux_steady' uses explicit local conservation equations and
% rejects failed roots; 'fixed_point' retains the old numerical iteration.
% b: batched SI boundary; w: converged layer water states. Returns voltage,
% ccl, diagnostics, ACL/CCL irreversible heat and membrane Joule heat
% (Nx1 W/m3). Water equations
% use T_mea only, so this callback runs once after water convergence.
if nargin<2, inlet=[]; end
if nargin<3, electrical_solver=[]; end
if nargin<4, water_parameters=[]; end
field_mode=~isempty(electrical_solver);
% calculate Every PEMFC output voltage V
% input 1： ST_a Hydrogen stoichiometry；ST_c Air stoichiometry;
% Input 2: I current density A/m2;T0 ;   % Operating temperature K
global RH_cathode RH_anode i_current Stoich_hyd Stoich_air n P_inlet_air P_inlet_hyd
global P0 Farad R_gas Rho_l MW_w delta_S_a delta_S_c
global Output_V_timing Output_V_timing_verbose Output_V_options Output_V_cache
global Output_V_s_interface_cache Output_V_s_interface_cache_stats
global Output_V_s_interface_cache_read_active
global Output_V_internal_diagnostics
Output_V_internal_diagnostics = struct();
call_timer = tic;
timing = initialize_output_v_timing();
% Flux-water cache tolerances and serial/parallel execution are numerical controls.
opts = get_output_v_options();
timing.mode = opts.mode;
delta_S_a = 130.68;% Anode Entropy change J/molK
delta_S_c = 32.55; % Cathode Entropy change J/molK

global P_in_c P_in_a s_a s_c ...
A_in A_act A_gdl A_c Sh lm_a lm_c K_MEM rho_m EW
if isempty(water_parameters)
    [wg,wm]=pemfc_water_parameters(A_act);
    channel_model='well_mixed_equilibrium';
else
    wg=water_parameters.geometry; wm=water_parameters.material;
    assert(wg.A_act_m2==A_act,'OutputV:WaterArea','Water active area differs from performance.');
    channel_model=get_struct_field(water_parameters,'channel_model','well_mixed_equilibrium');
end
assert(ismember(channel_model,{'prescribed','well_mixed_equilibrium'}),'OutputV:ChannelModel','Invalid channel model.');
mixed_channel=strcmp(channel_model,'well_mixed_equilibrium');
assert(~mixed_channel || strcmp(opts.water_solver,'flux_steady'), ...
    'OutputV:ChannelSolver','Mixed channels require the simultaneous flux_steady solver.');
% Shared explicit water parameters; legacy globals remain only in this bridge.
P0=wm.P_ref_Pa; Farad=wm.F_C_mol; R_gas=wm.R_J_mol_K;
Rho_l=wm.rho_l_kg_m3; MW_w=wm.M_water_kg_mol;
A_in = wg.A_flow_c_m2; % Flow cross-section, not water exchange area.
A_gdl = A_act;     % GDL area m2
A_c = A_act;       % Flow channel area m2
Sh = wm.Sh;
lm_a = 0.25;        % ACL electrolyte volume fraction
lm_c = 0.3;        % CCL electrolyte volume fraction
K_MEM = wm.K_mem_m2;
rho_m = wm.rho_ionomer_kg_m3;
EW = wm.EW_kg_mol;

global alpha_a alpha_c C_H2_ref C_O2_ref Sigma_gdl Sigma_mpl Sigma_cl k_s k_m k_lq k_ga k_gc Kvl Klv Kvd h
% Coefficients and Reference Concentrations
alpha_a = 0.5;       % Anode Electrochemical transfer coefficient
alpha_c = 0.5;       % Cathode Electrochemical transfer coefficient
C_H2_ref = 56.4;     % Reference hydrogen concentration mol/m3
C_O2_ref = 8.583;     % Reference oxygen concentration mol/m3
Sigma_gdl = 7000.0;  % Electronic conductivity of GDL layer S/m
Sigma_mpl = 5000.0;  % Electronic conductivity of MPL layer S/m
Sigma_cl = 5000.0;   % Electronic conductivity of CL layer S/m
k_s = 0.3;           % Themal conductivity of solid J/KgK
k_m = 0.13;          % Themal conductivity of Nafion membrane J/KgK
k_lq = 0.62;         % Themal conductivity of liquid water J/KgK
k_ga = 0.17;         % Themal conductivity of anode gas J/KgK
k_gc = 0.024;        % Themal conductivity of cathode gas J/KgK
Kvl = wm.k_cond_s;
Klv = wm.k_evap_s;
Kvd = wm.k_sorption_s;
h = wm.h_fg_J_mol;

global dh thick por por_all 
% Geometry, Thicknesses and Porosities
dh = wg.dh_m;
thick = wg.L_m;
por = wg.porosity;
por_all = [1 por 1 por];

global theta K0 Pl_all
% Contact Angles and Permeability
theta = wm.contact_angle_deg;
K0 = wm.K_porous_m2;

V = zeros(n,1); 

% Input pressures, stoichiometry, humidity, temperature
P_in_a = P_inlet_hyd/P0;      % Anode inlet pressure atm
P_in_c = P_inlet_air/P0;      % Cathode inlet pressure atm
ST_a = Stoich_hyd;       % Anode inlet stoichimetry
ST_c = Stoich_air;       % Cathode inlet stoichimetry
T0 = T_mea;              % MEA operation temperature K 列向量转行向量

global diff_H2 diff_O2 mu_lq
diff_H2 = 1.055e-4 * (T0 / 333.15).^1.5;     % hydrogen diffusion coefficient m^2/s
diff_O2 = 2.652e-5 * (T0 / 333.15).^1.5;     % oxyogen diffusion coefficient  m^2/s
mu_lq = 2.414e-5 * 10.^(247.8 ./(T0-140.0)); % viscosity of liquid water
if i_current > 17000
    diff_O2=diff_O2/(1.5*(1+(i_current-15000)/12000));
    diff_H2=diff_H2/(1.5*(1+(i_current-15000)/12000));
end
% Iterative Variables - Liquid Water Saturation
s_a = ones(n,4)*0.001;       % Anode saturation
s_c = ones(n,4)*0.1;         % Cathode saturation

% Liquid Water Pressures
Pl_all = zeros(n, 8); 
Pl_all(:, 1:4) = repmat(P_inlet_air,1,4); % 将前4列设为P_in_c
Pl_all(:, 5:8) = repmat(P_inlet_hyd,1,4); % 将后4列设为P_in_a

global P_sat C_vap C_sat lamda lamda_all T_all Sigma_m_all V_eta_a V_eta_c C_vap_in_c C_vap_in_a
% Vapour Concentration and Saturation
P_sat = power(10,(1.4454e-7*power(T0-273.15,3)-9.1837e-5*power(T0-273.15,2)+0.02953*(T0-273.15)-2.1794))*P0;
C_sat = P_sat / R_gas ./ T0;  % Saturated water vapor concentration mol/m3
Get_concentration(T0,ST_a,ST_c,inlet);
electrical_inlet=inlet;
global C_H2_ch_a C_O2_ch_c
if mixed_channel
    if isempty(inlet)
        channel_air=struct('P_pre_abs_Pa',P_inlet_air,'stoich_cell',ST_c,'RH_in',RH_cathode);
        channel_hyd=struct('P_pre_abs_Pa',P_inlet_hyd,'stoich_cell',ST_a,'RH_in',RH_anode);
    else
        channel_air=inlet.air; channel_hyd=inlet.hyd;
    end
    electrical_inlet=struct('mode','well_mixed_channel', ...
        'air',struct('p_reactant_Pa',zeros(n,1)), 'hyd',struct('p_reactant_Pa',zeros(n,1)));
end
C_vap = repmat(C_sat, 1, 8);
% Membrane Water Content
lamda = ones(n,3)*12;
lamda(:,2) = 10.0;
lamda(:,3) = 8.0;
% Membrane water content at interfaces
lamda_all = ones(n,4)*15.0;
lamda_all(:,2) = 11.0;
lamda_all(:,3) = 10.0;
lamda_all(:,4) = 8.0; 
% Temperature zone: 1:cgdl-cmpl 2:cmpl-ccl 3:ccl-pem 4:acl-pem 5:ampl-acl 6:agdl-ampl
T_all = repmat(T0,1,6);
% Membrane conductivity zone 1:ccl 2:mem 3:acl
Sigma_m_all = zeros(n,3);
% Ionc conductivity effective zone 1:cgdl 2:cmpl 3:ccl 4:acl 5:ampl 6:agdl
Sigma_s = zeros(1,6);
% Proton effective conductivity zone 1: ccl 2:mem 3:acl
Sigma_m = zeros(n,3);

% cached_fast 模式会尝试复用上一次 Output_V 收敛后的内部水/温度状态；
% legacy 模式不会复用缓存，保持原始冷启动行为。
[cache_reused, cache_signature] = restore_output_v_cache_if_valid(opts, T0, inlet,wg,wm,channel_model);
initialize_s_interface_cache(opts, cache_reused, n);
timing.cache_reused = cache_reused;
if cache_reused
    timing.min_iter = opts.warm_min_iter;
    timing.max_iter = opts.warm_max_iter;
    % warm-start 已经处在成熟解附近，counter_offset 让分段公式继续走后期分支。
    counter_offset = opts.warm_counter_offset;
else
    timing.min_iter = opts.cold_min_iter;
    timing.max_iter = opts.cold_max_iter;
    counter_offset = opts.cold_counter_offset;
end
timing.counter_offset = counter_offset;

counter = zeros;   % Counter
che = false;
    
% 1:cch-cgdl 2:cgdl-cmpl 3:cmpl-ccl 4:ccl-pem 5:acl-pem 6:ampl-acl 7:agdl-ampl 8:ach-agdl 
x = zeros(n, 8);    % 存储cch/cgdl - sch/sgdl界面处的液态水压力
y = zeros(n, 4);    % 存储每一界面出的膜态水含量
z = zeros(n, 8);    % 存储每一层的水蒸气浓度
t = zeros(n, 6);    % 存储每一界面的温度

if strcmp(opts.water_solver,'flux_steady')
    % This bridge reads existing parameters; the new core has no globals.
    water_timer=tic;
    boundary=struct('T_K',T0(:),'j_A_m2',i_current, ...
        'P_c_Pa',P_inlet_air(:),'P_a_Pa',P_inlet_hyd(:), ...
        'C_channel_c_mol_m3',C_vap_in_c(:),'C_channel_a_mol_m3',C_vap_in_a(:));
    initial=[];
    if cache_reused
        initial=struct('Pl_all',Pl_all,'C_vap',C_vap,'lamda_all',lamda_all);
    end
    ports=[];
    if mixed_channel, ports=struct('air',channel_air,'hyd',channel_hyd); end
    [water_states,water_cells]=pemfc_water_batch(boundary,wg,wm,ports, ...
        opts.water_numerics,initial,opts.water_parallel_workers);
    for cell_id=1:n
        state=water_states{cell_id}; wd=water_cells{cell_id};
        wb=struct('T_K',T0(cell_id),'j_A_m2',i_current, ...
            'P_c_Pa',P_inlet_air(cell_id),'P_a_Pa',P_inlet_hyd(cell_id), ...
            'C_channel_c_mol_m3',C_vap_in_c(cell_id),'C_channel_a_mol_m3',C_vap_in_a(cell_id));
        if ~wd.valid
            Output_V_internal_diagnostics.water=struct('solver','flux_steady','valid',false, ...
                'channel_model',channel_model,'failed_cell',cell_id,'failed_boundary',wb, ...
                'geometry',wg,'material',wm,'cells',{water_cells});
            error('OutputV:WaterNotConverged', ...
                'Cell %d water solve failed: %s, flux residual %.6g, domain=%d.', ...
                cell_id,wd.optimizer_output.reason,wd.scaled_residual_inf,wd.domain_valid);
        end
        Pl_all(cell_id,:)=state.Pl_all; C_vap(cell_id,:)=state.C_vap;
        lamda_all(cell_id,:)=state.lamda_all; lamda(cell_id,:)=state.lamda;
        s_a(cell_id,:)=state.s_a; s_c(cell_id,:)=state.s_c;
        if mixed_channel
            ca=wd.audit.channel{1}; hy=wd.audit.channel{2};
            electrical_inlet.air.p_reactant_Pa(cell_id)=ca.gas_y_mol(1)*wb.P_c_Pa;
            electrical_inlet.hyd.p_reactant_Pa(cell_id)=hy.gas_y_mol(1)*wb.P_a_Pa;
            C_O2_ch_c(cell_id)=electrical_inlet.air.p_reactant_Pa(cell_id)/(R_gas*T0(cell_id));
            C_H2_ch_a(cell_id)=electrical_inlet.hyd.p_reactant_Pa(cell_id)/(R_gas*T0(cell_id));
        end
    end
    counter=max(cellfun(@(d) d.optimizer_output.iterations,water_cells));
    timing.water_flux_solve=toc(water_timer);
    timing.water_solver='flux_steady';
    timing.water_parallel_workers=opts.water_parallel_workers;
    timing.water_channel_model=channel_model;
    timing.water_solver_dimension=16+2*mixed_channel;
    timing.water_function_evaluations=sum(cellfun(@(d) d.optimizer_output.funcCount,water_cells));
    timing.water_residual_inf=max(cellfun(@(d) d.scaled_residual_inf,water_cells));
    timing.min_iter=0; timing.max_iter=get_struct_field(opts.water_numerics,'max_iterations',150);
    timing.counter_offset=0;
    % Counts now refer to flux equations plus prescribed boundary values.
    timing.last_sum_liquid_pressure=8; timing.last_sum_vapor=8; timing.last_sum_membrane_water=4;
    timing.first_liquid_pressure_converged=counter; timing.first_vapor_converged=counter;
    timing.first_membrane_water_converged=counter;
    Output_V_internal_diagnostics.water=struct('solver','flux_steady','valid',true, ...
        'channel_model',channel_model,'max_scaled_flux_residual',timing.water_residual_inf,'cells',{water_cells});
    che=true;
end

while ~che 
    counter = counter+1;
    % counter 是本次调用的迭代次数；model_counter 用于旧公式中的分段参数。
    model_counter = counter + counter_offset;
    sum_pl = 0;
    sum_vap = 0;
    sum_lam = 0;
    sum_t = 0;
    che_pl = true(1,8);
    che_vap = true(1,8);
    che_lam = true(1,4);
    che_t = true(1,6);

% Solve liquid water pressure and 
    stage_timer = tic;
    S_vl = Get_S_vl();
    timing.source_liquid_vapor = timing.source_liquid_vapor + toc(stage_timer);

    stage_timer = tic;
    x = Get_Pl(model_counter,S_vl);
    for m = 1:8
        che_pl(m) = che_pl(m) && check(Pl_all(:,m), x(:,m));
    end
    for m = 1:8 % Update liquid water pressure iterative variables
        Pl_all(:,m) = Pl_all(:,m) + 0.01 * (x(:,m) - Pl_all(:,m));
    end
    timing.liquid_pressure = timing.liquid_pressure + toc(stage_timer);
   
 % Update liquid water saturation
    stage_timer = tic;
    Output_V_s_interface_cache_read_active = cache_reused ...
        && opts.reuse_s_interface ...
        && counter >= timing.min_iter + 1;
    [s_a_target, s_c_target] = Get_saturation_targets(T0);
    s_a = s_a + 0.1 * (s_a_target - s_a);
    s_c = s_c + 0.1 * (s_c_target - s_c);
    timing.saturation = timing.saturation + toc(stage_timer);

    % Sovle water vapour concentration 
    stage_timer = tic;
    z = Get_C_vap(model_counter,T0,S_vl,wg);
    for m = 1:8
        che_vap(m) = che_vap(m) && check(C_vap(:,m),z(:,m));
    end
    for m = 1:8 % Update vapour concentration iterative variables
        C_vap(:,m) = C_vap(:,m) + 0.005 * (z(:,m)-C_vap(:,m));
    end
    timing.vapor_concentration = timing.vapor_concentration + toc(stage_timer);

    % Solve membrane water content   
    stage_timer = tic;
    y = Get_lamda(model_counter, T0);
    for k = 1:4
        che_lam(k) = che_lam(k) && check_lamda(lamda_all(:,k), y(:,k), model_counter, opts);
    end
    for k = 1:4 % Update membrane water content iterative variable
        if model_counter<1000
            lamda_all(:,k) = lamda_all(:,k) + 0.01 * (y(:,k) - lamda_all(:,k));
        else
            lamda_all(:,k) = lamda_all(:,k) + 0.005 * (y(:,k) - lamda_all(:,k));
        end
    end
    timing.membrane_interface_water = timing.membrane_interface_water + toc(stage_timer);

    % Update three layers of membrane water content
    stage_timer = tic;
    if model_counter<1000
        lamda_layer_next = get_lamda_layer_target(model_counter, T0, y, opts, cache_reused);
        lamda = lamda + 0.01 * (lamda_layer_next - lamda);
    else
        lamda_layer_next = get_lamda_layer_target(model_counter, T0, y, opts, cache_reused);
        lamda = lamda + 0.005 * (lamda_layer_next - lamda);
    end
    timing.membrane_layer_water = timing.membrane_layer_water + toc(stage_timer);

    % Update membrane conductivity zone 1:ccl 2:mem 3:acl
    stage_timer = tic;
    Sigma_m_all = (0.5139 * lamda - 0.326).* exp(1268.0 * (1.0 / 303.15 - ones(n,1)./ T0));  
    % Update ionc and proton effective conductivity
    [Sigma_s,Sigma_m]=Conductivity_eff();
    % Update cathode and anode overactive loss
    if ~field_mode
        V_eta_a = Get_eta_a(T0,Sigma_s(4),Sigma_m(:,3));
        V_eta_c = Get_eta_c(T0,Sigma_s(3),Sigma_m(:,1));
    end
    timing.conductivity_activation = timing.conductivity_activation + toc(stage_timer);

    % Solve temperature
    stage_timer = tic;
    if ~field_mode
    ST = Get_ST(T0,S_vl,Sigma_s,Sigma_m);
    t = Get_t(T0 ,ST);
    for k = 1:6
        che_t(k) = che_t(k) && check(T_all(:,k), t(:,k));
    end
    for k = 1:6 % Update membrane water content iterative variable
        T_all(:,k) = T_all(:,k) + 0.1 * (t(:,k) - T_all(:,k));
    end
    end
    timing.layer_temperature = timing.layer_temperature + toc(stage_timer);

 % Check convergence conditions
    stage_timer = tic;
    for m = 1:8
        sum_pl = sum_pl + (che_pl(m));
    end
    for m = 1:8
        sum_vap = sum_vap + (che_vap(m));
    end
    for k = 1:4
        sum_lam = sum_lam + (che_lam(k));
    end
    for k = 1:6
        sum_t = sum_t + (che_t(k));
    end
    if sum_pl == 8 && isnan(timing.first_liquid_pressure_converged)
        timing.first_liquid_pressure_converged = counter;
    end
    if sum_vap == 8 && isnan(timing.first_vapor_converged)
        timing.first_vapor_converged = counter;
    end
    if sum_lam == 4 && isnan(timing.first_membrane_water_converged)
        timing.first_membrane_water_converged = counter;
    end
    if sum_t == 6 && isnan(timing.first_temperature_converged)
        timing.first_temperature_converged = counter;
    end
    if sum_pl == 8 && sum_lam == 4 && sum_vap == 8 && sum_t == 6 && isnan(timing.first_all_converged)
        timing.first_all_converged = counter;
    end
    timing.last_sum_liquid_pressure = sum_pl;
    timing.last_sum_vapor = sum_vap;
    timing.last_sum_membrane_water = sum_lam;
    timing.last_sum_temperature = sum_t;
    if ((sum_pl == 8) && (sum_lam == 4) && (sum_vap == 8) && (sum_t == 6) && counter > timing.min_iter) || counter > timing.max_iter
        che = true;
    else
        che = false;
    end
    timing.convergence_check = timing.convergence_check + toc(stage_timer);
end
    if strcmp(opts.water_solver,'flux_steady')
        Sigma_m_all=(0.5139*lamda-0.326).*exp(1268*(1/303.15-1./T0));
        [Sigma_s,Sigma_m]=Conductivity_eff();
        if ~field_mode
            V_eta_a=Get_eta_a(T0,Sigma_s(4),Sigma_m(:,3));
            V_eta_c=Get_eta_c(T0,Sigma_s(3),Sigma_m(:,1));
            ST=Get_ST(T0,Get_S_vl(),Sigma_s,Sigma_m);
            T_all=solve_layer_temperature(T0,ST,thick,por,lm_a,lm_c,k_lq,k_gc,k_s,k_m,s_a,s_c);
            thermal_residual=max(abs(Get_t(T0,ST)-T_all),[],'all');
            assert(thermal_residual<1e-8,'Output_V:ThermalClosure','Layer temperature closure failed.');
            Output_V_internal_diagnostics.layer_temperature_residual_K=thermal_residual;
        end
    end
    Output_V_internal_diagnostics.reactant_channel=struct('C_O2_mol_m3',C_O2_ch_c, ...
        'C_H2_mol_m3',C_H2_ch_a,'basis',channel_model);
    stage_timer = tic;
    if field_mode
        global ECSA_factor_cell
        b=struct('J_A_m2',i_current,'T_K',T0,'P_a_Pa',P_inlet_hyd, ...
            'P_c_Pa',P_inlet_air,'C_H2_ch',C_H2_ch_a,'C_O2_ch',C_O2_ch_c);
        w=struct('lambda_a',lamda(:,3),'lambda_c',lamda(:,1), ...
            'lambda_m',lamda(:,2),'s_a',s_a(:,1:3),'s_c',s_c(:,1:3));
        electrical_timer=tic;
        e=electrical_solver(b,w);
        timing.electrical_field=toc(electrical_timer);
        V=e.V_cell_V;
        thermal_timer=tic;
        ST=Get_ST(T0,Get_S_vl(),Sigma_s,Sigma_m,e.heat);
        T_all=solve_layer_temperature(T0,ST,thick,por,lm_a,lm_c, ...
            k_lq,k_gc,k_s,k_m,s_a,s_c);
        thermal_residual=max(abs(Get_t(T0,ST)-T_all),[],'all');
        assert(thermal_residual<1e-8,'Output_V:ThermalClosure', ...
            'Direct layer temperature solve failed original equations.');
        timing.layer_temperature=timing.layer_temperature+toc(thermal_timer);
        % Use the same temperature as electrochemistry for the life port.
        ccl=e.ccl;
        ccl.T_ccl_K=T0;
        ccl.T_ccl_internal_diagnostic_K=mean(T_all(:,2:3),2);
        ccl.C_vap_ccl_mol_m3=C_vap(:,4);
        ccl.RH_ccl_unclipped_frac=C_vap(:,4).*R_gas.*T0./saturation_pressure_local(T0,P0);
        ccl.RH_ccl_frac=min(max(ccl.RH_ccl_unclipped_frac,0),1);
        ccl.lambda_ccl=lamda(:,1); ccl.s_ccl=s_c(:,3);
        ccl.ECSA_factor_cell=resolve_ecsa_factor(ECSA_factor_cell,n);
        Output_V_internal_diagnostics.ccl=ccl;
        Output_V_internal_diagnostics.potential=e.diagnostics;
        Output_V_internal_diagnostics.electrical_model='potential_field';
        Output_V_internal_diagnostics.layer_temperature_residual_K=thermal_residual;
        Output_V_internal_diagnostics.layer_heat_sources_W_m3=ST;
        [~,Output_V_internal_diagnostics.nernst]=Get_V_thermo(T0,electrical_inlet);
        Output_V_internal_diagnostics.C_O2=summarize_diagnostic_values(ccl.C_O2_ccl_mol_m3);
        Output_V_internal_diagnostics.C_H2=summarize_diagnostic_values(ccl.C_H2_acl_mol_m3);
        Output_V_internal_diagnostics.liquid_saturation=summarize_diagnostic_values([s_c(:);s_a(:)]);
        Output_V_internal_diagnostics.membrane_water_content=summarize_diagnostic_values(lamda);
        timing.water_iterations=counter;
        timing.first_temperature_converged=NaN; % separately solved, not iterative
        timing.final_voltage=toc(stage_timer);
    else
    [Ohmic_loss,R_s,R_m] = Get_eta_ohmic(Sigma_s,Sigma_m);
    [V_thermo,nernst_diagnostics] = Get_V_thermo(T0,electrical_inlet);
    V = V_thermo - Ohmic_loss - V_eta_a - V_eta_c;
    % 只读诊断：复用本函数现有浓度计算，供外层稳态循环定位非实数电压。
    % 不参与 V、含水量、饱和度或温度的更新。
    C_O2_diagnostic = Get_C_O2();
    C_H2_diagnostic = Get_C_H2();
    Output_V_internal_diagnostics.V_matrix=[V,Ohmic_loss,V_eta_c,V_eta_a,R_s*ones(n,1),R_m];
    Output_V_internal_diagnostics.C_matrix=[C_O2_diagnostic,mean(C_O2_diagnostic(:,3:4),2), ...
        C_H2_diagnostic,mean(C_H2_diagnostic(:,3:4),2)];
    Output_V_internal_diagnostics.nernst = nernst_diagnostics;
    Output_V_internal_diagnostics.C_O2 = summarize_diagnostic_values(C_O2_diagnostic);
    Output_V_internal_diagnostics.C_H2 = summarize_diagnostic_values(C_H2_diagnostic);
    Output_V_internal_diagnostics.liquid_saturation = summarize_diagnostic_values([s_c(:);s_a(:)]);
    Output_V_internal_diagnostics.membrane_water_content = summarize_diagnostic_values(lamda);
    Output_V_internal_diagnostics.ccl = build_ccl_diagnostics( ...
        V,Ohmic_loss,V_eta_a,V_eta_c,V_thermo, ...
        C_O2_diagnostic,C_H2_diagnostic);
    timing.final_voltage = toc(stage_timer);
    end
    if strcmp(opts.water_solver,'flux_steady')
        timing.last_sum_temperature=6;
        timing.first_all_converged=counter;
    end
    timing.iterations = counter;
    timing.total = toc(call_timer);
    timing = collect_s_interface_cache_timing(timing);
    save_output_v_cache(opts, cache_signature);
    Output_V_timing = record_output_v_timing(Output_V_timing, timing);
    if ~isempty(Output_V_timing_verbose) && Output_V_timing_verbose
        print_output_v_timing(timing);
    end
    if nargout>1
        water_state=struct('Pl_all',Pl_all,'C_vap',C_vap,'lamda_all',lamda_all, ...
            'lamda',lamda,'s_a',s_a,'s_c',s_c,'T_all',T_all);
    end
    if nargout>2, diagnostics=Output_V_internal_diagnostics; end
 %   fprintf('Value of voltage is : %f\n', V);
 %   fprintf('The counter is : %f\n', counter);
 %   fprintf('The Ohimic loss : %f\n', Ohmic_loss);

end

function ccl = build_ccl_diagnostics(V,eta_ohm,eta_a,eta_c,E_thermo,C_O2,C_H2)
%BUILD_CCL_DIAGNOSTICS 构造CCL退化接口所需的逐片层平均状态。
global R_gas P0 C_vap lamda s_c T_all ECSA_factor_cell n

% T_all: 2=cmpl-ccl, 3=ccl-pem, 4=acl-pem, 5=ampl-acl。
T_ccl = 0.5 * (T_all(:,2) + T_all(:,3));
T_acl = 0.5 * (T_all(:,4) + T_all(:,5));

% C_vap(:,4) 已由 Get_C_vap 定义为CCL层平均水蒸气浓度。
C_vap_ccl = C_vap(:,4);
P_sat_ccl = saturation_pressure_local(T_ccl,P0);
RH_ccl_raw = C_vap_ccl .* R_gas .* T_ccl ./ P_sat_ccl;
RH_ccl = min(max(RH_ccl_raw,0),1);

C_O2_ccl = 0.5 * (C_O2(:,3) + C_O2(:,4));
C_H2_acl = 0.5 * (C_H2(:,3) + C_H2(:,4));
pO2_ccl = C_O2_ccl .* R_gas .* T_ccl;
pH2_acl = C_H2_acl .* R_gas .* T_acl;

ecsa_factor = resolve_ecsa_factor(ECSA_factor_cell,n);
V_ccl = V + eta_ohm + eta_a;
V_ccl_identity_residual = V_ccl - (E_thermo - eta_c);
ccl = struct( ...
    'V_ccl_rhe_V',V_ccl(:), ...
    'eta_ohm_V',eta_ohm(:), ...
    'eta_a_V',eta_a(:), ...
    'eta_c_V',eta_c(:), ...
    'E_thermo_V',E_thermo(:), ...
    'V_ccl_identity_residual_V',V_ccl_identity_residual(:), ...
    'T_ccl_K',T_ccl(:), ...
    'RH_ccl_frac',RH_ccl(:), ...
    'RH_ccl_unclipped_frac',RH_ccl_raw(:), ...
    'C_vap_ccl_mol_m3',C_vap_ccl(:), ...
    'C_O2_ccl_mol_m3',C_O2_ccl(:), ...
    'C_H2_acl_mol_m3',C_H2_acl(:), ...
    'pO2_ccl_Pa',pO2_ccl(:), ...
    'pH2_acl_Pa',pH2_acl(:), ...
    'lambda_ccl',lamda(:,1), ...
    's_ccl',s_c(:,3), ...
    'ECSA_factor_cell',ecsa_factor(:));
end

function P_sat = saturation_pressure_local(T,P0)
T_c = T - 273.15;
P_sat = power(10, ...
    1.4454e-7 .* power(T_c,3) ...
    - 9.1837e-5 .* power(T_c,2) ...
    + 0.02953 .* T_c ...
    - 2.1794) .* P0;
end

function summary = summarize_diagnostic_values(values)
original_size = size(values);
values = values(:);
finite_real = real(values(isfinite(real(values))));
if isempty(finite_real)
    minimum_real = NaN;
    maximum_real = NaN;
else
    minimum_real = min(finite_real);
    maximum_real = max(finite_real);
end
if isempty(values)
    maximum_abs_imag = NaN;
else
    maximum_abs_imag = max(abs(imag(values)));
end
summary = struct( ...
    'minimum_real',minimum_real, ...
    'maximum_real',maximum_real, ...
    'maximum_abs_imag',maximum_abs_imag, ...
    'isreal',isreal(values), ...
    'all_finite',all(isfinite(real(values)) & isfinite(imag(values))), ...
    'size',original_size);
end

% Function concentration of inlet/outlet mol/m3
function Get_concentration(T,ST_a,ST_c,inlet)
global P_in_c P_in_a  P0 R_gas RH_cathode RH_anode C_sat
global C_vap_in_a C_vap_in_c C_O2_ch_c C_H2_ch_a n
    C_gas_in_a = P0 * P_in_a / R_gas ./ T;
    C_vap_in_a = RH_anode * C_sat;                       % water vapor concentration at anode inlet  
    C_H2_in_a = C_gas_in_a - C_vap_in_a;                 % hydrogen concentration at anode intlet
    if ~isempty(inlet)
        C_vap_in_a=inlet.hyd.p_water_Pa(:)./(R_gas*T);
        C_H2_in_a=inlet.hyd.p_reactant_Pa(:)./(R_gas*T);
    end
    C_H2_out_a = C_H2_in_a .* (1.0 - ones(n,1)./ST_a);   % hydrogen concentration at anode outlet
    C_H2_ch_a = (C_H2_in_a + C_H2_out_a) / 2.0;          % average hydrogen concentration in anode channel
    C_gas_in_c = P0 * P_in_c / R_gas ./ T;
    C_vap_in_c = RH_cathode * C_sat;                     % water vapor concentration at cathode inlet  
    C_O2_in_c = (C_gas_in_c - C_vap_in_c) * 0.21;        % oxygen concentration at cathode intlet
    if ~isempty(inlet)
        C_vap_in_c=inlet.air.p_water_Pa(:)./(R_gas*T);
        C_O2_in_c=inlet.air.p_reactant_Pa(:)./(R_gas*T);
    end
    C_O2_out_c = C_O2_in_c .* (1.0 - ones(n,1)./ST_c);   % oxygen concentration at cathode outlet
    C_O2_ch_c = (C_O2_in_c + C_O2_out_c) / 2.0;          % average oxygen concentration in cathode channel
end
% Function to calculate liquid water pressure
function Pl = Get_Pl(counter,S_vl)
global P0 P_in_a P_in_c Farad thick Rho_l MW_w K0 s_c mu_lq s_a i_current n

    diff_lq_c = zeros(n, 3); % liquid water transport coefficient for cathode layers
    diff_lq_a = zeros(n, 3); % liquid water transport coefficient for anode layers
    for i = 1 : 3
        K_lq_c = zeros(n,1); % permeability of cathode
        K_lq_a = zeros(n,1); % permeability of cathode
        if counter < 10
            K_lq_c = K0(i) * (ones(n,1)*1.0e-4 + s_c(:,i).^3);    
            K_lq_a = K0(i) * max(s_a(:,i).^3, ones(n,1)*1.0e-4);  
        elseif counter < 10000
            K_lq_c = K0(i) * max(s_c(:,i).^3, ones(n,1)*1.0e-6);
            K_lq_a = K0(i) * max(s_a(:,i).^3, ones(n,1)*1.0e-6);
        else
            K_lq_c = K0(i) * max(s_c(:,i).^3, ones(n,1)*1.0e-16);
            K_lq_a = K0(i) * max(s_a(:,i).^3, ones(n,1)*1.0e-3);
        end
        diff_lq_c(:,i) = K_lq_c ./ mu_lq * Rho_l / MW_w / thick(i); % liquid water transport coefficient for cathode layers
        diff_lq_a(:,i) = K_lq_a ./ mu_lq * Rho_l / MW_w / thick(i); % liquid water transport coefficient for anode layers
        
    end
    if i_current > 17000
         diff_lq_a=diff_lq_a/power(1.5,i_current/17000);
         diff_lq_c=diff_lq_c/power(1.5,i_current/17000);
    end

    Pl = zeros(n, 8);
    Pl(:,1) = P_in_c * P0;
    Pl(:,8) = P_in_a * P0;
    Pl(:,2) = Pl(:,1) + (0.5 * S_vl(:,2) * thick(1) + S_vl(:,3) * thick(2) + S_vl(:,4) * thick(3) + i_current / 2.0 / Farad)./ diff_lq_c(:,1);
    Pl(:,3) = Pl(:,2) + (0.5 * S_vl(:,3) * thick(2) + S_vl(:,4) * thick(3) + i_current / 2.0 / Farad) ./ diff_lq_c(:,2);
    Pl(:,4) = Pl(:,3) + (0.5 * S_vl(:,4) * thick(3) + i_current / 4.0 / Farad) ./ diff_lq_c(:,3);
    Pl(:,7) = Pl(:,8) + (0.5 * S_vl(:,6) * thick(1) + S_vl(:,7) * thick(2) + S_vl(:,8) * thick(3))./ diff_lq_a(:,1);
    Pl(:,6) = Pl(:,7) + (0.5 * S_vl(:,7) * thick(2) + S_vl(:,8) * thick(3)) ./ diff_lq_a(:,2);
    Pl(:,5) = Pl(:,6) + (0.5 * S_vl(:,8) * thick(3)) ./ diff_lq_a(:,3);
end


% Inverse hyperbolic cosine function
function result = acosh(x)
    if x >= 1
        result = log(x + sqrt(x * x - 1));
    else
        result = -1; % Will handle this case similarly but could raise a warning
    end
end

% Function to calculate water content in membrane
function lam = water_content(act)
global n    
    lam = zeros(n,1);
        for m =1:n
                if act(m) >= 0.0 && act(m) <= 1.0
                    lam(m) = pemfc_water_sorption(act(m));
                elseif act(m) > 1.0 && act(m) <= 3.0
                    lam(m) = pemfc_water_sorption(act(m));
                elseif act(m) > 3.0
                    STR = ['The ',num2str(m), ' th water content: act is big'];
                    disp(STR);
                    lam(m) = 16.8;
                else
                    STR = ['The ',num2str(m),' th water content: act is small'];
                    disp(STR);
                    lam(m) = 0.043;
                end
        end
end

% Water diffusivity in m2/s; shared relation with the explicit water core.
function Dm = Water_Membrane_Diffusivity(counter, T0)
% zone: 1-ccl 2-mem 3-acl. Preserve the old global lambda cap here;
% the shared constitutive function itself never modifies caller state.
global lamda lm_c lm_a
    q=lamda>=4; lamda(q)=min(lamda(q),25);
    Dm=pemfc_water_diffusivity(lamda,T0(:));
    if counter >= 1000000
        Dm(:,1) = Dm(:,1) * lm_c^(1.5);
        Dm(:,3) = Dm(:,3) * lm_a^(1.5);
    end
end

% Function to get water liquid source term for a given zone
function S_vl_zone = Get_S_vl()
global s_a s_c Kvl Klv n C_sat C_vap por_all
   s_all = zeros(n,8);
   s_all(:,2) = s_c(:,1);
   s_all(:,3) = s_c(:,2);
   s_all(:,4) = s_c(:,3);
   s_all(:,6) = s_a(:,1);
   s_all(:,7) = s_a(:,2);
   s_all(:,8) = s_a(:,3);
   for i = 1:8
       for j =1:n
       if C_vap(j,i)>C_sat(j)
           S_vl_zone(j,i) = Kvl*por_all(i)*(1-s_all(j,i))*(C_vap(j,i)-C_sat(j));
       else
           S_vl_zone(j,i) = Klv*por_all(i)*s_all(j,i)*(C_vap(j,i)-C_sat(j));
       end
       end
   end
end

% Function to get membrane water source term for a given zone
function S_vm_zone = Get_S_vm(zone, counter, T)
global s_a s_c Kvd rho_m EW lamda R_gas P_sat C_vap n
    rh_a = C_vap(:,8) * R_gas .* T ./ P_sat;
    rh_c = C_vap(:,4) * R_gas .* T ./ P_sat;
    act_a = min(rh_a, ones(n,1)) + 2.0 * s_a(:,3);
    act_c = min(rh_c, ones(n,1)) + 2.0 * s_c(:,3);
    lam_a = water_content(act_a);
    lam_c = water_content(act_c);

    S_vm = zeros(n, 2);
    S_vm(:,1) = Kvd * (lam_c - lamda(:,1)) * rho_m / EW;
    S_vm(:,2) = Kvd * (lam_a - lamda(:,3)) * rho_m / EW;

    if counter < 500
        S_vm_zone = 0.001 * S_vm(:,zone);
    else
        S_vm_zone = S_vm(:,zone);
    end
end

% Function to solve for membrane water content
function lam = Get_lamda(counter, T)
    global thick rho_m EW lamda_all Farad Pl_all K_MEM Rho_l MW_w lamda mu_lq i_current n
    diff_lq_m = K_MEM ./ mu_lq * Rho_l / MW_w / thick(4); % PEM liquid water transport coefficient
    drag = 2.5 * lamda(:,3) / 22.0; % osmotic drag coefficient
    lam = zeros(n, 4);
    water_membrane_diff = zeros(n,3);
    water_membrane_diff = Water_Membrane_Diffusivity(counter, T); 
    lam(:,1) = 0.5 * Get_S_vm(1, counter, T) * thick(3)^2 ./ water_membrane_diff(:,1) * EW / rho_m + lamda_all(:,2);
    lam(:,2) = ones(n,1)./ (rho_m / EW  * (water_membrane_diff(:,1) / thick(3) + water_membrane_diff(:,2) / thick(4))) .*...
        (rho_m / EW * (water_membrane_diff(:,1) / thick(3) .* lam(:,1) + water_membrane_diff(:,2) / thick(4) .* lamda_all(:,3)) + ...
        0.5 * Get_S_vm(1, counter, T) * thick(3) - diff_lq_m .* (Pl_all(:,4) - Pl_all(:,5)) +...
        drag * i_current / Farad);
    lam(:,3) = ones(n,1) ./ (rho_m / EW * (water_membrane_diff(:,2) / thick(4) +...
        water_membrane_diff(:,3) / thick(3))) .* (rho_m / EW * (water_membrane_diff(:,2) / thick(4) .* lam(:,2) +...
        water_membrane_diff(:,3) / thick(3) .* lamda_all(:,4)) + 0.5 * Get_S_vm(2, counter, T) * thick(3) +...
        diff_lq_m .* (Pl_all(:,4) - Pl_all(:,5)) - drag * i_current / Farad);
    lam(:,4) = lam(:,3) + EW / rho_m * thick(3) * ones(n,1)./ water_membrane_diff(:,3) * 0.5 .* Get_S_vm(2, counter, T) * thick(3);
end

% Function to get water content in layer
function lamda_layer = Get_lamda_layer(counter, T)
% zone: 1-ccl;2-mem;3-acl
global n
    lamda_layer = zeros(n, 3);
    lamda = Get_lamda(counter, T);
    for m = 1:n
    lamda_layer(m,1) = min(max(0.5*(lamda(m,1) + lamda(m,2)), 1), 30.0);
    lamda_layer(m,2) = min(max(0.5*(lamda(m,2) + lamda(m,3)), 1), 30.0);
    lamda_layer(m,3) = min(max(0.5*(lamda(m,3) + lamda(m,4)), 1), 30.0);
    end
  
end

% Function to solve for hydrogen concentration
function C_H2 = Get_C_H2()
    global Farad A_gdl dh A_c Sh thick C_H2_ch_a diff_H2 por s_a i_current n
    const_term = zeros(n, 4);
    C_H2 = zeros(n, 4);
    diff_H2_a = zeros(n, 3); % effective H2 diffusion coefficient for anodic layers
    % 1: AGDL, 2: AMPL, 3: ACL (in m^2/s) 
    diff_H2_a(:,1) = diff_H2 .* (por(1)* (1.0 - s_a(:,1))).^1.5;  
    diff_H2_a(:,2) = diff_H2 .* (por(2)* (1.0 - s_a(:,2))).^1.5; 
    diff_H2_a(:,3) = diff_H2 .* (por(3)* (1.0 - s_a(:,3))).^1.5; 
    const_term(:,1) = i_current / 2.0 / Farad * A_gdl * dh * ones(n,1) ./ diff_H2 / A_c / Sh;
    const_term(:,2) = i_current / 2.0 / Farad * thick(1) * ones(n,1)./ diff_H2_a(:,1);
    const_term(:,3) = i_current / 2.0 / Farad * thick(2) * ones(n,1)./ diff_H2_a(:,2);
    const_term(:,4) = i_current / 4.0 / Farad * thick(3) * ones(n,1)./ diff_H2_a(:,3);

    C_H2(:,1) = C_H2_ch_a - const_term(:,1);
    C_H2(:,2) = C_H2(:,1) - const_term(:,2);
    C_H2(:,3) = C_H2(:,2) - const_term(:,3);
    C_H2(:,4) = C_H2(:,3) - const_term(:,4);
end

% Function to solve for oxygen concentration
function C_O2 = Get_C_O2()
global Farad A_gdl dh A_c Sh thick C_O2_ch_c diff_O2 s_c por i_current n

    const_term = zeros(n, 4);
    C_O2 = zeros(n, 4);
    diff_O2_c = zeros(n, 3); % effective O2 diffusion coefficient for cathodic layers
    % 1: CGDL, 2: CMPL, 3: CCL (in m^2/s) 
    diff_O2_c(:,1) = diff_O2 .* (por(1)* (1.0 - s_c(:,1))).^1.5;
    diff_O2_c(:,2) = diff_O2 .* (por(2)* (1.0 - s_c(:,2))).^2;
    diff_O2_c(:,3) = diff_O2 .* (por(3)* (1.0 - s_c(:,3))).^2.5;

    const_term(:,1) = i_current / 4.0 / Farad * A_gdl * dh * ones(n,1)./ diff_O2 / A_c / Sh;
    const_term(:,2) = i_current / 4.0 / Farad * thick(1) * ones(n,1) ./ diff_O2_c(:,1);
    const_term(:,3) = i_current / 4.0 / Farad * thick(2) * ones(n,1) ./ diff_O2_c(:,2);
    const_term(:,4) = i_current / 8.0 / Farad * thick(3) * ones(n,1) ./ diff_O2_c(:,3);

    C_O2(:,1) = C_O2_ch_c - const_term(:,1);
    C_O2(:,2) = C_O2(:,1) - const_term(:,2);
    C_O2(:,3) = C_O2(:,2) - const_term(:,3);
    C_O2(:,4) = C_O2(:,3) - const_term(:,4);

end
% Function to calculate water vapour concentration
function C_vap_layer = Get_C_vap(counter,T,S_vl,wg)
global C_vap_in_a C_vap_in_c dh thick por P_in_a P_in_c s_a s_c
global A_gdl Sh n
    S_vm(:,1) = Get_S_vm(1,counter,T);
    S_vm(:,2) = Get_S_vm(2,counter,T);
    const_term = zeros(n,8);
    C_vap = zeros(n,10);
    const_term(:,1) = S_vl(:,2)*thick(1) + S_vl(:,3)*thick(2) + S_vl(:,4)*thick(3) + S_vm(:,1)*thick(3);
    const_term(:,2) = 0.5*S_vl(:,2)*thick(1) + S_vl(:,3)*thick(2) + S_vl(:,4)*thick(3) + S_vm(:,1)*thick(3);
    const_term(:,3) = 0.5*S_vl(:,3)*thick(2) + S_vl(:,4)*thick(3) +  S_vm(:,1)*thick(3);
    const_term(:,4) = 0.5*S_vl(:,4)*thick(3) +  0.5*S_vm(:,1)*thick(3);
    const_term(:,5) = S_vl(:,6)*thick(1) + S_vl(:,7)*thick(2) + S_vl(:,8)*thick(3) + S_vm(:,2)*thick(3);
    const_term(:,6) = 0.5*S_vl(:,6)*thick(1) + S_vl(:,7)*thick(2) + S_vl(:,8)*thick(3) + S_vm(:,2)*thick(3);
    const_term(:,7) = 0.5*S_vl(:,7)*thick(2) + S_vl(:,8)*thick(3) +  S_vm(:,2)*thick(3);
    const_term(:,8) = 0.5*S_vl(:,8)*thick(3) +  0.5*S_vm(:,2)*thick(3);

    diff_vap_a = 1.055e-04*power(T/333.15,1.5)./P_in_a;
    diff_vap_c = 2.982e-05*power(T/333.15,1.5)./P_in_c;

    % 1: AGDL, 2: AMPL, 3: ACL (in m^2/s) 
    diff_Vap_a(:,1) = diff_vap_a .* (por(1)* (1.0 - s_a(:,1))).^1.5;  
    diff_Vap_a(:,2) = diff_vap_a .* (por(2)* (1.0 - s_a(:,2))).^1.5; 
    diff_Vap_a(:,3) = diff_vap_a .* (por(3)* (1.0 - s_a(:,3))).^1.5; 
    % 1: CGDL, 2: CMPL, 3: CCL (in m^2/s) 
    diff_Vap_c(:,1) = diff_vap_c .* (por(1)* (1.0 - s_c(:,1))).^1.5;
    diff_Vap_c(:,2) = diff_vap_c .* (por(2)* (1.0 - s_c(:,2))).^1.5;
    diff_Vap_c(:,3) = diff_vap_c .* (por(3)* (1.0 - s_c(:,3))).^1.5;

    C_vap(:,1) = C_vap_in_c;
    C_vap(:,2) = C_vap(:,1) - const_term(:,1)*A_gdl*dh/Sh./diff_vap_c/wg.A_exchange_c_m2;
    C_vap(:,3) = C_vap(:,2) - const_term(:,2)*thick(1)./diff_Vap_c(:,1);    % cgdl-cmpl
    C_vap(:,4) = C_vap(:,3) - const_term(:,3)*thick(2)./diff_Vap_c(:,2);    % cmpl-ccl
    C_vap(:,5) = C_vap(:,4) - const_term(:,4)*thick(3)./diff_Vap_c(:,3);    % ccl-pem
    C_vap(:,6) = C_vap_in_a;
    C_vap(:,7) = C_vap(:,6) - const_term(:,5)*A_gdl*dh/Sh./diff_vap_a/wg.A_exchange_a_m2;
    C_vap(:,8) = C_vap(:,7) - const_term(:,6)*thick(1)./diff_Vap_a(:,1);    % agdl-ampl
    C_vap(:,9) = C_vap(:,8) - const_term(:,7)*thick(2)./diff_Vap_a(:,2);    % ampl-acl
    C_vap(:,10) = C_vap(:,9) - const_term(:,8)*thick(3)./diff_Vap_a(:,3);   % acl-pem

    % 1:cch 2:cgdl 3:cmpl 4:ccl 5：ach 6:agdl 7:ampl 8:acl mol m-3 
    C_vap_layer(:,1) = C_vap(:,1);
    C_vap_layer(:,2) = (C_vap(:,2)+C_vap(:,3))/2;
    C_vap_layer(:,3) = (C_vap(:,3)+C_vap(:,4))/2;
    C_vap_layer(:,4) = (C_vap(:,4)+C_vap(:,5))/2;
    C_vap_layer(:,5) = C_vap(:,6);
    C_vap_layer(:,6) = (C_vap(:,7)+C_vap(:,8))/2;
    C_vap_layer(:,7) = (C_vap(:,8)+C_vap(:,9))/2;
    C_vap_layer(:,8) = (C_vap(:,9)+C_vap(:,10))/2;

end

% Function to calculate capillary pressure
function Pc_value = Get_Pc(zone)
global P0 P_in_c P_in_a Pl_all
    if zone >= 1 && zone <= 4
        Pc_value = P0 * P_in_c - Pl_all(:,zone);
    else
        Pc_value = P0 * P_in_a - Pl_all(:,zone);
    end
end

% Function to backtrack the liquid water volume fraction at the interface
function s = s1(s0, i, T, Pc)
global theta por K0
    % s0: 输入的液态水体积分数初值
    % i: 确定坐在层的接触角、孔隙率等属性，1、2、3对应gdl mpl cl
    % j: 交界面序号 1-8 一次为 cch-cgdl 至 agdl-ach
    Sigma_l = -0.0001676 * T + 0.1218;    % surface tension of liquid water
    coe = Pc / (Sigma_l * cosd(theta(i)) * sqrt(por(i) / K0(i)) + 2.12 * s0^2 - 1.263 * s0^3);
    s = coe / 1.417;
end

% Function to check the iteration termination condition for s1()
function result = Pc_check_c(s0, i, T0, Pc)
    check = (s1(s0, i, T0, Pc) - s0) / s0;
    if abs(check) < 0.01
        result = true;  % 返回 true
    else
        result = false; % 返回 false
    end
end


% Function to calculate the liquid water fraction at interfaces
function s_interface = Get_s_interface(i, j, T0)
global n Output_V_s_interface_cache Output_V_s_interface_cache_stats
    cache_enabled = is_s_interface_cache_enabled(n);
    cache_write_enabled = is_s_interface_cache_write_enabled(n);
    s0_from_cache = false;
    if cache_enabled
        Output_V_s_interface_cache_stats.calls = Output_V_s_interface_cache_stats.calls + 1;
        if Output_V_s_interface_cache.valid(i,j)
            s0 = Output_V_s_interface_cache.values(:,i,j);
            s0(s0 <= 0 | s0 >= 0.9) = 0;
            s0_from_cache = true;
            Output_V_s_interface_cache_stats.hits = Output_V_s_interface_cache_stats.hits + 1;
        else
            s0 = zeros(n,1);
            Output_V_s_interface_cache_stats.misses = Output_V_s_interface_cache_stats.misses + 1;
        end
    else
        s0 = zeros(n,1);
    end
    s_interface = zeros(n,1);
    Pc = Get_Pc(j);
    % 需要遍历n片电池
    for m =1:n
        if Pc(m) < 0.0
            if s0_from_cache
                s0(m) = s1(s0(m), i, T0(m),Pc(m));
            end
            while ~Pc_check_c(s0(m), i, T0(m),Pc(m))
                s0(m) = s1(s0(m), i, T0(m),Pc(m));
            end
            if s0(m) < 1.0
                s_interface(m) = min(max(s0(m), 0.0), 0.9);
            else
                s_interface(m) = 0.99;
            end
        end
    end
    if cache_write_enabled
        Output_V_s_interface_cache.values(:,i,j) = s_interface;
        Output_V_s_interface_cache.valid(i,j) = true;
    end
end

function [s_a_target, s_c_target] = Get_saturation_targets(T)
global n
    s_a_target = zeros(n,4);
    s_c_target = zeros(n,4);

    s_i_11 = Get_s_interface(1, 1, T);
    s_i_12 = Get_s_interface(1, 2, T);
    s_i_22 = Get_s_interface(2, 2, T);
    s_i_23 = Get_s_interface(2, 3, T);
    s_i_33 = Get_s_interface(3, 3, T);
    s_i_34 = Get_s_interface(3, 4, T);
    s_i_35 = Get_s_interface(3, 5, T);
    s_i_36 = Get_s_interface(3, 6, T);
    s_i_26 = Get_s_interface(2, 6, T);
    s_i_27 = Get_s_interface(2, 7, T);
    s_i_17 = Get_s_interface(1, 7, T);
    s_i_18 = Get_s_interface(1, 8, T);

    s_c_target(:,1) = 0.5 * (s_i_11 + s_i_12);
    s_c_target(:,2) = 0.5 * (s_i_22 + s_i_23);
    s_c_target(:,3) = 0.5 * (s_i_33 + s_i_34);
    s_c_target(:,4) = s_i_34;
    s_a_target(:,1) = 0.5 * (s_i_17 + s_i_18);
    s_a_target(:,2) = 0.5 * (s_i_26 + s_i_27);
    s_a_target(:,3) = 0.5 * (s_i_35 + s_i_36);
    s_a_target(:,4) = s_i_35;
end


% Function to calculate average liquid water content in agdl
function s_agdl = Get_s_agdl(T)
    s_agdl = 0.5 * (Get_s_interface(1, 7, T) + Get_s_interface(1, 8, T));
end

% Function to calculate average liquid water content in ampl
function s_ampl = Get_s_ampl(T)
    s_ampl = 0.5 * (Get_s_interface(2, 6, T) + Get_s_interface(2, 7, T));
end

% Function to calculate average liquid water content in acl
function s_acl = Get_s_acl(T)
    s_acl = 0.5 * (Get_s_interface(3, 5, T) + Get_s_interface(3, 6, T));
end

% Function to calculate acl-pem interface water content
function s_acl_pem = Get_s_acl_pem(T)
    s_acl_pem = Get_s_interface(3, 5, T);
end

% Function to calculate average liquid water content in cgdl
function s_cgdl = Get_s_cgdl(T)
    s_cgdl = 0.5 * (Get_s_interface(1, 1, T) + Get_s_interface(1, 2, T));
end

% Function to calculate average water activity in cmpl
function s_cmpl = Get_s_cmpl(T)
    s_cmpl = 0.5 * (Get_s_interface(2, 2, T) + Get_s_interface(2, 3, T));
end

% Function to calculate average water activity in ccl
function s_ccl = Get_s_ccl(T)
    s_ccl = 0.5 * (Get_s_interface(3, 3, T) + Get_s_interface(3, 4, T));
end
% Function to get average water activity at ccl-pem interface
function s_ccl_pem = Get_s_ccl_pem(T)
    s_ccl_pem = Get_s_interface(3, 4, T);
end

% Function to check iteration convergence
function is_converged = check(init, next)
% int,next (N*1)
    dev = next - init;
    if max(abs(dev) ./ max(abs(init), abs(next))) <= 0.005
        is_converged = true;
    else
        is_converged = false;
    end
end

% Function to check lamda iteration convergence
function is_converged = check_lamda(init, next, counter, opts)
% int,next (N*1)
    dev = next - init;
    if nargin < 4 || isempty(opts)
        opts = get_output_v_options();
    end
    if counter < 1000
        tol = opts.lamda_tol_1;
        if max(abs(dev) ./ max(abs(init), abs(next))) <= tol
            is_converged = true;
        else
            is_converged = false;
        end
    elseif counter < 3000
        tol = opts.lamda_tol_2;
        if max(abs(dev) ./ max(abs(init), abs(next))) <= tol
            is_converged = true;
        else
            is_converged = false;
        end
   elseif counter < 4000
        tol = opts.lamda_tol_3;
        if max(abs(dev) ./ max(abs(init), abs(next))) <= tol
            is_converged = true;
        else
            is_converged = false;
        end
   else
        tol = opts.lamda_tol_4;
        if max(abs(dev) ./ max(abs(init), abs(next))) <= tol
            is_converged = true;
        else
            is_converged = false;
        end
   end
 
end

function lamda_layer = get_lamda_layer_target(counter, T, lamda_interface, opts, cache_reused)
if opts.reuse_lamda_layer && cache_reused
    lamda_layer = Get_lamda_layer_from_interface(lamda_interface);
else
    lamda_layer = Get_lamda_layer(counter, T);
end
end

function lamda_layer = Get_lamda_layer_from_interface(lamda_interface)
global n
    lamda_layer = zeros(n, 3);
    for m = 1:n
        lamda_layer(m,1) = min(max(0.5 * (lamda_interface(m,1) + lamda_interface(m,2)), 1), 30.0);
        lamda_layer(m,2) = min(max(0.5 * (lamda_interface(m,2) + lamda_interface(m,3)), 1), 30.0);
        lamda_layer(m,3) = min(max(0.5 * (lamda_interface(m,3) + lamda_interface(m,4)), 1), 30.0);
    end
end

% Function to calculate effective conductivties
function [Sigma_s,Sigma_m] = Conductivity_eff() 
% sigma_s：1:cgdl 2:cmpl 3:ccl 4:acl 5:ampl 6:agdl
% Sigma_m: 1:ccl 2:pem 3:acl
global por Sigma_gdl Sigma_mpl Sigma_cl lm_a lm_c Sigma_m_all
    Sigma_s_gdl = power((1.0 - por(1)), 1.5) * Sigma_gdl;
    Sigma_s_mpl = power((1.0 - por(2)), 1.5) * Sigma_mpl;
    Sigma_s_acl = power((1.0 - por(3) - lm_a), 1.5) * Sigma_cl;
    Sigma_s_ccl = power((1.0 - por(3) - lm_c), 1.5) * Sigma_cl;
    Sigma_m_acl = power(lm_a, 1.5) * Sigma_m_all(:,3);
    Sigma_m_ccl = power(lm_c, 1.5) * Sigma_m_all(:,1);
    Sigma_s = [Sigma_s_gdl,Sigma_s_mpl,Sigma_s_ccl,Sigma_s_acl,Sigma_s_mpl,Sigma_s_gdl];
    Sigma_m = [Sigma_m_ccl,Sigma_m_all(:,2),Sigma_m_acl];
end

% Function to calculate thermodynamic voltage
function [V_thermo,diagnostics] = Get_V_thermo(T0,inlet)
global R_gas Farad P0 P_sat P_inlet_hyd P_inlet_air RH_anode RH_cathode
    [log_partial_pressure_term,diagnostics] = compute_nernst_partial_pressures( ...
        P_inlet_hyd,P_inlet_air,RH_anode,RH_cathode,P_sat,P0,inlet);
    V_thermo = 1.229 - 0.846e-3 * (T0 - 298.15) + ...
        R_gas .* T0 / (2.0 * Farad) .* log_partial_pressure_term;
end

% Function to calculate ohmic resistance
function [ohm,R_s_por,R_m] = Get_eta_ohmic(Sigma_s,Sigma_m)
global thick i_current
    % Calculate effective conductivities
    Sigma_s_gdl = Sigma_s(1);
    Sigma_s_mpl = Sigma_s(2);
    Sigma_s_acl = Sigma_s(4);
    Sigma_s_ccl = Sigma_s(3);
    Sigma_m_acl = Sigma_m(:,3);
    Sigma_m_ccl = Sigma_m(:,1);
    Sigma_m_pem = Sigma_m(:,2);

    % Calculate resistances
    R_s_por = 2 * thick(1) / Sigma_s_gdl + 2 * thick(2) / Sigma_s_mpl + 0.5 * thick(3) / Sigma_s_acl + 0.5 * thick(3) / Sigma_s_ccl;
    R_m = 0.5 * thick(3) ./ Sigma_m_acl + 0.5 * thick(3) ./ Sigma_m_ccl + thick(4) ./ Sigma_m_pem;

    % Total ohmic resistance
    ohm = (R_s_por + R_m) * i_current;
    R_gdl = thick(1) / Sigma_s_gdl;
    R_mpl = thick(1) / Sigma_s_gdl;
    R_acl = 0.5 * thick(3) / Sigma_s_acl + 0.5 * thick(3) ./ Sigma_m_acl;
    R_ccl = 0.5 * thick(3) / Sigma_s_ccl + 0.5 * thick(3) ./ Sigma_m_ccl;
    R_pem = thick(4) ./ Sigma_m_pem;
end


% Function to calculate anode activation overpotential (V)
function eta_a = Get_eta_a(T0,Sig_s,Sig_m)
global R_gas Farad C_H2_ref alpha_a s_a i_current n
    C_H2 = Get_C_H2();
    C_H2_acl = (C_H2(:,3) + C_H2(:,4)) / 2.0;
    if i_current < 5000
        C_H2_acl = C_H2_acl/1.3^((5000-i_current)/1000);
    end
    j0_a = 4.5e+07 * exp(-1400.0 * (ones(n,1)./ T0 - 1.0 / 353.15));  
    C_H2_acl(C_H2_acl < 0) = 0;
    down = 4.0 * (1.0 - s_a(:,3)) .* Sig_m.^2 .* (Sig_s + Sig_m) / Sig_s ./ Sig_m *...
           R_gas.* T0 / alpha_a / 2.0 / Farad .* j0_a .* (C_H2_acl / C_H2_ref).^0.5;
    check = (i_current)^2./ down + 1.0;
    jisuan=zeros(n,1);
    for m=1:n
    jisuan(m)=acosh(check(m));
    end
    eta_a = R_gas * T0 / alpha_a / 2.0 / Farad .*jisuan;
end

% Function to calculate cathode activation overpotential (V)
function eta_c = Get_eta_c(T0,Sig_s,Sig_m)
global R_gas alpha_c Farad C_O2_ref s_c i_current n ECSA_factor_cell
    C_O2 = Get_C_O2();
    C_O2_ccl = (C_O2(:,3) + C_O2(:,4)) / 2.0;
    if i_current < 5000
        C_O2_ccl = C_O2_ccl/1.5^((5000-i_current)/1000);
    end
    ecsa_factor = resolve_ecsa_factor(ECSA_factor_cell,n);
    j0_c = 120*exp(-7900 * (ones(n,1)./ T0 - 1.0 / 353.15)) ...
        .* ecsa_factor;
    C_O2_ccl(C_O2_ccl < 0) = 0;
    down = 4.0 * (1.0 - s_c(:,3)).* Sig_m.^2 .* (Sig_s + Sig_m) / Sig_s ./ Sig_m * ...
           R_gas .* T0 / alpha_c / 4.0 / Farad .* j0_c.* C_O2_ccl / C_O2_ref;
    check = (i_current)^2./ down + 1.0;
    jisuan=zeros(n,1);
    for m=1:n
    jisuan(m)=acosh(check(m));
    end
    eta_c = R_gas * T0 / alpha_c / 4.0 / Farad .* jisuan;
end

function factor = resolve_ecsa_factor(value,n_cell)
if isempty(value)
    factor = ones(n_cell,1);
elseif isscalar(value)
    factor = repmat(value,n_cell,1);
elseif isnumeric(value) && numel(value) == n_cell
    factor = value(:);
else
    error('PemfcECSA:InvalidCellFactor', ...
        'ECSA_factor_cell must be a scalar or contain one value per cell.');
end
if ~isreal(factor) || any(~isfinite(factor)) || any(factor <= 0)
    error('PemfcECSA:InvalidCellFactor', ...
        'ECSA_factor_cell values must be real, finite, and positive.');
end
end

% Function to calculate source of energy (W m-3)
% 各层能量源项 W m-3 zone: 0:CGDL 1:CMPL 2:CCL 3:MEM 4:ACL 5:AMPL 6:AGDL */
function S_t = Get_ST(T,S_vl,Sigma_s,Sigma_m,heat)
global thick h V_eta_a V_eta_c n
global Farad i_current delta_S_c delta_S_a
    % Calculate effective conductivities
    Sigma_s_gdl = Sigma_s(1);
    Sigma_s_mpl = Sigma_s(2);
    Sigma_s_acl = Sigma_s(4);
    Sigma_s_ccl = Sigma_s(3);
    Sigma_m_acl = Sigma_m(:,3);
    Sigma_m_ccl = Sigma_m(:,1);
    Sigma_m_pem = Sigma_m(:,2);

    S_t = zeros(n,7);
    S_t(:,1) = power(i_current, 2.0) / Sigma_s_gdl + h * S_vl(:,2);
    S_t(:,2) = power(i_current, 2.0) / Sigma_s_mpl + h * S_vl(:,3);
    if nargin<5
        irr_c=power(i_current,2)/Sigma_s_ccl+power(i_current,2)./Sigma_m_ccl+i_current*abs(V_eta_c)/thick(3);
        irr_a=power(i_current,2)/Sigma_s_acl+power(i_current,2)./Sigma_m_acl+i_current*abs(V_eta_a)/thick(3);
    else
        irr_c=heat.c_W_m3; irr_a=heat.a_W_m3;
    end
    S_t(:,3) = irr_c - i_current * T * delta_S_c / 4.0 / Farad + h * S_vl(:,4);
    if nargin>=5 && isfield(heat,'mem_W_m3')
        S_t(:,4)=heat.mem_W_m3;
    else
        S_t(:,4) = power(i_current, 2.0) ./ Sigma_m_pem;
    end
    S_t(:,5) = irr_a - i_current * T * delta_S_a / 4.0 / Farad + h * S_vl(:,8);
    S_t(:,6) = power(i_current, 2.0) / Sigma_s_mpl + h * S_vl(:,7);
    S_t(:,7) = power(i_current, 2.0) / Sigma_s_gdl + h * S_vl(:,6);

end

function T=solve_layer_temperature(T0,S,L,por,ia,ic,kl,kg,ks,ki,sa,sc)
% Exact fixed point of Get_t, with its existing material/source conventions.
% Inputs SI, N cells x 7 sources; output N x 6 interface temperatures (K).
% Vectorized tridiagonal elimination; no new thermal material assumptions.
sat=[sc(:,1:3),zeros(numel(T0),1),sa(:,3:-1:1)];
epsp=[por,0,fliplr(por)]; ion=[0 0 ic 1 ia 0 0];
K=epsp.*(sat*kl+(1-sat)*kg)+(1-epsp-ion)*ks+ion*ki;
len=[L,fliplr(L(1:3))]; G=K./len;
diagv=G(:,1:6)+G(:,2:7);
rhs=.5*(S(:,1:6).*len(1:6)+S(:,2:7).*len(2:7));
rhs(:,1)=rhs(:,1)+G(:,1).*T0; rhs(:,6)=rhs(:,6)+G(:,7).*T0;
for j=2:6
    factor=-G(:,j)./diagv(:,j-1);
    diagv(:,j)=diagv(:,j)+factor.*G(:,j);
    rhs(:,j)=rhs(:,j)-factor.*rhs(:,j-1);
end
T=zeros(numel(T0),6); T(:,6)=rhs(:,6)./diagv(:,6);
for j=5:-1:1, T(:,j)=(rhs(:,j)+G(:,j+1).*T(:,j+1))./diagv(:,j); end
end

% Function to calculate the temperature K
% 各界面处温度求解 K zone: 1:cgdl/cmpl 2:cmpl/ccl 3:ccl/mem 4:acl/mem 5:ampl/acl 6:agdl/ampl 
function  T = Get_t(T0,S_t)
global thick n T_all por k_lq k_gc k_s k_m lm_c lm_a s_a s_c
    T = zeros(n,6);
    TC_eff = zeros(n,8);
    TC_eff(:,1) = por(1)*(s_c(:,1)*k_lq+(1-s_c(:,1))*k_gc)+(1-por(1))*k_s;
    TC_eff(:,2) = por(2)*(s_c(:,2)*k_lq+(1-s_c(:,2))*k_gc)+(1-por(2))*k_s;
    TC_eff(:,3) = por(3)*(s_c(:,3)*k_lq+(1-s_c(:,3))*k_gc)+(1-por(3)-lm_c)*k_s+lm_c*k_m;
    TC_eff(:,4) = k_m;
    TC_eff(:,5) = por(3)*(s_a(:,3)*k_lq+(1-s_a(:,3))*k_gc)+(1-por(3)-lm_a)*k_s+lm_a*k_m;
    TC_eff(:,6) = por(2)*(s_a(:,2)*k_lq+(1-s_a(:,2))*k_gc)+(1-por(2))*k_s;
    TC_eff(:,7) = por(1)*(s_a(:,1)*k_lq+(1-s_a(:,1))*k_gc)+(1-por(1))*k_s;

    T(:,1) = 1./(TC_eff(:,1)/thick(1)+TC_eff(:,2)/thick(2)).*(TC_eff(:,1)/thick(1).*T0+TC_eff(:,2)/thick(2).*T_all(:,2)+...
        + 0.5*S_t(:,1)*thick(1) + 0.5*S_t(:,2)*thick(2));
    T(:,2) = 1./(TC_eff(:,2)/thick(2)+TC_eff(:,3)/thick(3)).*(TC_eff(:,2)/thick(2).*T(:,1)+TC_eff(:,3)/thick(3).*T_all(:,3)+...
        + 0.5*S_t(:,2)*thick(2) + 0.5*S_t(:,3)*thick(3));
    T(:,3) = 1./(TC_eff(:,3)/thick(3)+TC_eff(:,4)/thick(4)).*(TC_eff(:,3)/thick(3).*T(:,2)+TC_eff(:,4)/thick(4).*T_all(:,4)+...
        + 0.5*S_t(:,3)*thick(3) + 0.5*S_t(:,4)*thick(4));
    T(:,4) = 1./(TC_eff(:,5)/thick(3)+TC_eff(:,4)/thick(4)).*(TC_eff(:,5)/thick(3).*T_all(:,5)+TC_eff(:,4)/thick(4).*T(:,3)+...
        + 0.5*S_t(:,5)*thick(3) + 0.5*S_t(:,4)*thick(4));
    T(:,5) = 1./(TC_eff(:,6)/thick(2)+TC_eff(:,5)/thick(3)).*(TC_eff(:,6)/thick(2).*T_all(:,6)+TC_eff(:,5)/thick(3).*T(:,4)+...
        + 0.5*S_t(:,6)*thick(2) + 0.5*S_t(:,5)*thick(3));
    T(:,6) = 1./(TC_eff(:,7)/thick(1)+TC_eff(:,6)/thick(2)).*(TC_eff(:,7)/thick(1).*T0+TC_eff(:,6)/thick(2).*T(:,5)+...
        + 0.5*S_t(:,7)*thick(1) + 0.5*S_t(:,6)*thick(2));

end

function opts = get_output_v_options()
global Output_V_options
% 默认 mode=legacy，所有收敛阈值和最大迭代次数保持旧行为。
% cached_fast 只在调用方显式设置时启用，用于瞬态相邻步之间的 warm-start。
user_opts = struct();
if isstruct(Output_V_options)
    user_opts = Output_V_options;
end

opts.mode = lower(char(get_struct_field(user_opts, 'mode', 'legacy')));
if ~ismember(opts.mode, {'legacy', 'cached_fast'})
    error('OutputV:InvalidMode', 'Output_V_options.mode must be ''legacy'' or ''cached_fast''.');
end
opts.water_solver=lower(char(get_struct_field(user_opts,'water_solver','flux_steady')));
assert(ismember(opts.water_solver,{'fixed_point','flux_steady'}),'OutputV:WaterSolver','Invalid water_solver.');
opts.water_numerics=get_struct_field(user_opts,'water_numerics',struct());
% Water runtime changes affect initial guesses/execution only, not equations.
opts.water_parallel_workers=0;
opts.cache_composition_abs_tol=0;
opts.cache_temperature_abs_tol=Inf;


opts.use_cache = false;
opts.reuse_lamda_layer = false;
opts.reuse_s_interface = false;
opts.cold_min_iter = 500;
opts.cold_max_iter = 10000;
opts.warm_min_iter = 500;
opts.warm_max_iter = 10000;
opts.cold_counter_offset = 0;
opts.warm_counter_offset = 0;
opts.lamda_tol_1 = 0.001;
opts.lamda_tol_2 = 0.002;
opts.lamda_tol_3 = 0.005;
opts.lamda_tol_4 = 0.01;
opts.cache_current_rel_tol = 0;
opts.cache_pressure_rel_tol = 0;
opts.cache_stoich_rel_tol = 0;
opts.cache_rh_abs_tol = 0;

if strcmp(opts.mode, 'cached_fast')
    opts.use_cache = true;
    opts.reuse_lamda_layer = false;
    opts.reuse_s_interface = true;
    % warm-start 默认只做少量校正；若未复用缓存，仍按 cold 参数完整求解。
    opts.warm_min_iter = 3;
    opts.warm_max_iter = 300;
    opts.warm_counter_offset = 3000;
    opts.cache_current_rel_tol = 0.25;
    opts.cache_pressure_rel_tol = 0.05;
    opts.cache_stoich_rel_tol = 0.5;
    opts.cache_rh_abs_tol = 0.2;
    if strcmp(opts.water_solver,'flux_steady')
        opts.cache_composition_abs_tol=5e-4;
        opts.cache_temperature_abs_tol=1;
        opts.cache_current_rel_tol=.05;
        opts.cache_pressure_rel_tol=.01;
        opts.cache_stoich_rel_tol=.05;
        opts.cache_rh_abs_tol=.02;
    end
end

names = fieldnames(user_opts);
for i = 1:numel(names)
    name = names{i};
    if strcmp(name, 'mode')
        continue;
    end
    opts.(name) = user_opts.(name);
end
validateattributes(opts.water_parallel_workers,{'numeric'},{'scalar','integer','nonnegative','finite'});
validateattributes(opts.cache_composition_abs_tol,{'numeric'},{'scalar','real','finite','nonnegative'});
validateattributes(opts.cache_temperature_abs_tol,{'numeric'},{'scalar','real','positive'});
if strcmp(opts.mode, 'legacy')
    opts.reuse_s_interface = false;
end
end

function value = get_struct_field(s, field_name, default_value)
if isstruct(s) && isfield(s, field_name) && ~isempty(s.(field_name))
    value = s.(field_name);
else
    value = default_value;
end
end

function initialize_s_interface_cache(opts, cache_reused, n)
global Output_V_cache Output_V_s_interface_cache Output_V_s_interface_cache_stats
global Output_V_s_interface_cache_read_active
Output_V_s_interface_cache = make_empty_s_interface_cache(n);
Output_V_s_interface_cache_read_active = false;
enabled = logical(opts.reuse_s_interface && cache_reused);
Output_V_s_interface_cache_stats = struct( ...
    'enabled', enabled, ...
    'write_enabled', logical(opts.reuse_s_interface), ...
    'hits', 0, ...
    'misses', 0, ...
    'calls', 0);
if ~enabled
    return;
end
if cache_reused && isstruct(Output_V_cache) ...
        && isfield(Output_V_cache, 's_interface_cache') ...
        && is_valid_s_interface_cache(Output_V_cache.s_interface_cache, n)
    Output_V_s_interface_cache = Output_V_cache.s_interface_cache;
end
end

function cache = make_empty_s_interface_cache(n)
cache = struct();
cache.values = zeros(n, 3, 8);
cache.valid = false(3, 8);
end

function is_valid = is_valid_s_interface_cache(cache, n)
is_valid = isstruct(cache) ...
    && isfield(cache, 'values') ...
    && isfield(cache, 'valid') ...
    && isequal(size(cache.values), [n, 3, 8]) ...
    && isequal(size(cache.valid), [3, 8]);
end

function is_enabled = is_s_interface_cache_enabled(n)
global Output_V_s_interface_cache Output_V_s_interface_cache_stats
global Output_V_s_interface_cache_read_active
is_enabled = isstruct(Output_V_s_interface_cache_stats) ...
    && isfield(Output_V_s_interface_cache_stats, 'enabled') ...
    && Output_V_s_interface_cache_stats.enabled ...
    && ~isempty(Output_V_s_interface_cache_read_active) ...
    && Output_V_s_interface_cache_read_active ...
    && is_valid_s_interface_cache(Output_V_s_interface_cache, n);
end

function is_enabled = is_s_interface_cache_write_enabled(n)
global Output_V_s_interface_cache Output_V_s_interface_cache_stats
is_enabled = isstruct(Output_V_s_interface_cache_stats) ...
    && isfield(Output_V_s_interface_cache_stats, 'write_enabled') ...
    && Output_V_s_interface_cache_stats.write_enabled ...
    && is_valid_s_interface_cache(Output_V_s_interface_cache, n);
end

function timing = collect_s_interface_cache_timing(timing)
global Output_V_s_interface_cache_stats
if isstruct(Output_V_s_interface_cache_stats)
    timing.s_interface_cache_enabled = double(Output_V_s_interface_cache_stats.enabled);
    timing.s_interface_cache_hits = Output_V_s_interface_cache_stats.hits;
    timing.s_interface_cache_misses = Output_V_s_interface_cache_stats.misses;
    timing.s_interface_cache_calls = Output_V_s_interface_cache_stats.calls;
else
    timing.s_interface_cache_enabled = 0;
    timing.s_interface_cache_hits = 0;
    timing.s_interface_cache_misses = 0;
    timing.s_interface_cache_calls = 0;
end
end

function [cache_reused, signature] = restore_output_v_cache_if_valid(opts, T0, inlet,wg,wm,channel_model)
global Output_V_cache
global s_a s_c Pl_all C_vap lamda lamda_all T_all

% 缓存签名用于避免在维度、工况变化过大或缓存字段不完整时误用旧状态。
signature = make_output_v_cache_signature(T0,inlet);
signature.water_model='mea_wall_flux_20261211';
signature.water_channel_model=channel_model;
signature.water_geometry=wg; signature.water_material=wm;
cache_reused = 0;
if ~opts.use_cache
    return;
end
if isempty(Output_V_cache) || ~isstruct(Output_V_cache) ...
        || ~isfield(Output_V_cache, 'valid') || ~Output_V_cache.valid ...
        || ~isfield(Output_V_cache, 'signature')
    return;
end
if ~is_output_v_cache_signature_compatible(Output_V_cache.signature, signature, opts)
    return;
end
required_fields = {'s_a', 's_c', 'Pl_all', 'C_vap', 'lamda', 'lamda_all', 'T_all'};
for i = 1:numel(required_fields)
    if ~isfield(Output_V_cache, required_fields{i})
        return;
    end
end

s_a = Output_V_cache.s_a;
s_c = Output_V_cache.s_c;
Pl_all = Output_V_cache.Pl_all;
C_vap = Output_V_cache.C_vap;
lamda = Output_V_cache.lamda;
lamda_all = Output_V_cache.lamda_all;
T_all = Output_V_cache.T_all;
cache_reused = 1;
end

function signature = make_output_v_cache_signature(T0,inlet)
global n i_current RH_cathode RH_anode Stoich_hyd Stoich_air P_inlet_air P_inlet_hyd
global ECSA_factor_cell
% 这里只记录会显著影响 Output_V 内部定点解的外部输入。
signature.inlet_mode='legacy_rh';
if ~isempty(inlet)
    signature.inlet_mode=inlet.mode;
    if isfield(inlet.air,'composition')
        signature.inlet_y=[inlet.air.composition.y_mol inlet.hyd.composition.y_mol];
        signature.inlet_source={inlet.air.composition,inlet.hyd.composition};
    end
    signature.inlet_partial_Pa=[inlet.air.p_water_Pa(:) inlet.air.p_reactant_Pa(:) ...
        inlet.hyd.p_water_Pa(:) inlet.hyd.p_reactant_Pa(:)];
    signature.T_K=T0(:); % warm-start guard only; equations use current T
end
signature.n = n;
signature.T_size = size(T0);
signature.i_current = i_current;
signature.RH_cathode = RH_cathode;
signature.RH_anode = RH_anode;
signature.Stoich_air = Stoich_air(:);
signature.Stoich_hyd = Stoich_hyd(:);
signature.P_inlet_air = P_inlet_air(:);
signature.P_inlet_hyd = P_inlet_hyd(:);
signature.ECSA_factor_cell = resolve_ecsa_factor(ECSA_factor_cell,n);
end

function is_compatible = is_output_v_cache_signature_compatible(old_sig, new_sig, opts)
% cached_fast 允许相邻时间步的小扰动复用缓存；超出容差则回到冷启动。
is_compatible = false;
if ~isfield(old_sig,'water_model') || ~strcmp(old_sig.water_model,new_sig.water_model) ...
        || ~isfield(old_sig,'water_channel_model') || ~strcmp(old_sig.water_channel_model,new_sig.water_channel_model) ...
        || ~isfield(old_sig,'water_geometry') || ~isequal(old_sig.water_geometry,new_sig.water_geometry) ...
        || ~isfield(old_sig,'water_material') || ~isequal(old_sig.water_material,new_sig.water_material)
    return;
end
old_mode=get_struct_field(old_sig,'inlet_mode','legacy_rh');
if ~strcmp(old_mode,new_sig.inlet_mode), return; end
if strcmp(new_sig.inlet_mode,'unified_composition')
    if ~isfield(old_sig,'inlet_y') || ~relative_vectors_match(old_sig.inlet_y,new_sig.inlet_y,0,opts.cache_composition_abs_tol) ...
            || ~isfield(old_sig,'inlet_partial_Pa') ...
            || ~relative_vectors_match(old_sig.inlet_partial_Pa,new_sig.inlet_partial_Pa,opts.cache_pressure_rel_tol,0)
        return
    end
end
if isfinite(opts.cache_temperature_abs_tol)
    if ~isfield(old_sig,'T_K') || ~isfield(new_sig,'T_K') ...
            || ~relative_vectors_match(old_sig.T_K,new_sig.T_K,0,opts.cache_temperature_abs_tol)
        return;
    end
end
if old_sig.n ~= new_sig.n || ~isequal(old_sig.T_size, new_sig.T_size)
    return;
end
if ~relative_vectors_match(old_sig.i_current, new_sig.i_current, opts.cache_current_rel_tol, 0)
    return;
end
if abs(old_sig.RH_cathode - new_sig.RH_cathode) > opts.cache_rh_abs_tol
    return;
end
if abs(old_sig.RH_anode - new_sig.RH_anode) > opts.cache_rh_abs_tol
    return;
end
if ~relative_vectors_match(old_sig.P_inlet_air, new_sig.P_inlet_air, opts.cache_pressure_rel_tol, 0)
    return;
end
if ~relative_vectors_match(old_sig.P_inlet_hyd, new_sig.P_inlet_hyd, opts.cache_pressure_rel_tol, 0)
    return;
end
if ~relative_vectors_match(old_sig.Stoich_air, new_sig.Stoich_air, opts.cache_stoich_rel_tol, 0)
    return;
end
if ~relative_vectors_match(old_sig.Stoich_hyd, new_sig.Stoich_hyd, opts.cache_stoich_rel_tol, 0)
    return;
end
if ~isfield(old_sig,'ECSA_factor_cell') ...
        || ~relative_vectors_match(old_sig.ECSA_factor_cell, ...
        new_sig.ECSA_factor_cell,0,0)
    return;
end
is_compatible = true;
end

function is_match = relative_vectors_match(a, b, rel_tol, abs_tol)
a = a(:);
b = b(:);
if numel(a) ~= numel(b)
    is_match = false;
    return;
end
scale = max([max(abs(a)), max(abs(b)), 1]);
is_match = max(abs(a - b)) <= abs_tol + rel_tol * scale;
end

function save_output_v_cache(opts, signature)
global Output_V_cache
global s_a s_c Pl_all C_vap lamda lamda_all T_all
global Output_V_s_interface_cache
if ~opts.use_cache
    return;
end
% 只缓存迭代状态，不缓存最终电压；下一次仍会按当前温度/工况重新计算 V。
Output_V_cache = struct();
Output_V_cache.valid = true;
Output_V_cache.signature = signature;
Output_V_cache.s_a = s_a;
Output_V_cache.s_c = s_c;
Output_V_cache.Pl_all = Pl_all;
Output_V_cache.C_vap = C_vap;
Output_V_cache.lamda = lamda;
Output_V_cache.lamda_all = lamda_all;
Output_V_cache.T_all = T_all;
if opts.reuse_s_interface && is_valid_s_interface_cache(Output_V_s_interface_cache, numel(s_a(:,1)))
    Output_V_cache.s_interface_cache = Output_V_s_interface_cache;
end
end

function timing = initialize_output_v_timing()
timing.water_solver='fixed_point';
timing.water_channel_model='prescribed';
timing.water_solver_dimension=NaN;
timing.water_function_evaluations=0;
timing.water_flux_solve=0;
timing.water_residual_inf=NaN;
timing.source_liquid_vapor = 0;
timing.liquid_pressure = 0;
timing.saturation = 0;
timing.vapor_concentration = 0;
timing.membrane_interface_water = 0;
timing.membrane_layer_water = 0;
timing.conductivity_activation = 0;
timing.layer_temperature = 0;
timing.convergence_check = 0;
timing.final_voltage = 0;
timing.iterations = 0;
timing.total = 0;
timing.mode = '';
timing.cache_reused = 0;
timing.min_iter = 0;
timing.max_iter = 0;
timing.counter_offset = 0;
timing.first_liquid_pressure_converged = NaN;
timing.first_vapor_converged = NaN;
timing.first_membrane_water_converged = NaN;
timing.first_temperature_converged = NaN;
timing.first_all_converged = NaN;
timing.last_sum_liquid_pressure = 0;
timing.last_sum_vapor = 0;
timing.last_sum_membrane_water = 0;
timing.last_sum_temperature = 0;
timing.s_interface_cache_enabled = 0;
timing.s_interface_cache_hits = 0;
timing.s_interface_cache_misses = 0;
timing.s_interface_cache_calls = 0;
end

function output_v_timing = record_output_v_timing(output_v_timing, timing)
if isempty(output_v_timing) || ~isstruct(output_v_timing) || ~isfield(output_v_timing, 'calls')
    output_v_timing = struct();
    output_v_timing.calls = timing;
else
    output_v_timing.calls(end + 1) = timing;
end
output_v_timing.last_call = timing;
end

function print_output_v_timing(timing)
accounted = timing.source_liquid_vapor ...
    + timing.liquid_pressure ...
    + timing.saturation ...
    + timing.vapor_concentration ...
    + timing.membrane_interface_water ...
    + timing.membrane_layer_water ...
    + timing.conductivity_activation ...
    + timing.layer_temperature ...
    + timing.convergence_check ...
    + timing.final_voltage;
other = max(timing.total - accounted, 0);

fprintf('[timing:Output_V] mode=%s cache_reused=%d min_iter=%d max_iter=%d counter_offset=%d iterations=%d total=%.4fs source=%.4fs liquid_pressure=%.4fs saturation=%.4fs vapor=%.4fs membrane_interface=%.4fs membrane_layer=%.4fs conductivity_activation=%.4fs temperature=%.4fs convergence=%.4fs final_voltage=%.4fs other=%.4fs\n', ...
    timing.mode, ...
    timing.cache_reused, ...
    timing.min_iter, ...
    timing.max_iter, ...
    timing.counter_offset, ...
    timing.iterations, ...
    timing.total, ...
    timing.source_liquid_vapor, ...
    timing.liquid_pressure, ...
    timing.saturation, ...
    timing.vapor_concentration, ...
    timing.membrane_interface_water, ...
    timing.membrane_layer_water, ...
    timing.conductivity_activation, ...
    timing.layer_temperature, ...
    timing.convergence_check, ...
    timing.final_voltage, ...
    other);
fprintf('[timing:Output_V convergence] first_liquid_pressure=%g first_vapor=%g first_membrane_water=%g first_temperature=%g first_all=%g final_counts=%d/%d/%d/%d\n', ...
    timing.first_liquid_pressure_converged, ...
    timing.first_vapor_converged, ...
    timing.first_membrane_water_converged, ...
    timing.first_temperature_converged, ...
    timing.first_all_converged, ...
    timing.last_sum_liquid_pressure, ...
    timing.last_sum_vapor, ...
    timing.last_sum_membrane_water, ...
    timing.last_sum_temperature);
fprintf('[timing:Output_V saturation_cache] enabled=%d hits=%d misses=%d calls=%d\n', ...
    timing.s_interface_cache_enabled, ...
    timing.s_interface_cache_hits, ...
    timing.s_interface_cache_misses, ...
    timing.s_interface_cache_calls);
end
