function mapping = update_transient_global_variables(mapping, thermal_state, operating)
%UPDATE_TRANSIENT_GLOBAL_VARIABLES Write transient coupling state to globals.

% 旧的 Output_T/Output_V 通过 global 读取压力、流量、温度和化学计量比。
% 瞬态模型在每次调用这些旧子模型前，统一在这里把 state/mapping 写回 globals。
global n i_current P_sat_in
global P_inlet_air P_inlet_hyd P_in_c P_in_a
global Stoich_air Stoich_hyd RH_cathode RH_anode
global Stoich_air_in Stoich_hyd_in
global m_air m_hyd m_coolant m_intake_air m_intake_hyd m_intake_coolant
global T_mea T_cell T_intake_air T_intake_hyd T_intake_coolant

i_current = operating.i_current;
if isfield(operating, 'RH_cathode')
    RH_cathode = operating.RH_cathode;
end
if isfield(operating, 'RH_anode')
    RH_anode = operating.RH_anode;
end
if isfield(operating, 'Stoich_air_target')
    Stoich_air_in = operating.Stoich_air_target;
end
if isfield(operating, 'Stoich_hyd_target')
    Stoich_hyd_in = operating.Stoich_hyd_target;
end

T_mea = thermal_state.T_mea(:);
T_cell = mean(T_mea);
P_sat_in = saturation_pressure_from_temperature(T_cell);

% Match steady coupling: use pre-reaction channel inlet pressures.
P_inlet_air = mapping.air.P_pre(:);
P_inlet_hyd = mapping.hyd.P_pre(:);
P_in_c = P_inlet_air / 101325.0;
P_in_a = P_inlet_hyd / 101325.0;

% Match steady coupling: use pre-reaction channel inlet mass flows.
m_air = mapping.air.Q_entry(:);
m_hyd = mapping.hyd.Q_entry(:);
m_coolant = mapping.coolant.m_cell(:);
m_intake_air = mapping.air.Q_inlet(:);
m_intake_hyd = mapping.hyd.Q_inlet(:);
m_intake_coolant = mapping.coolant.m_manifold(:);

T_intake_air = thermal_state.T_intake_air(:);
T_intake_hyd = thermal_state.T_intake_hyd(:);
T_intake_coolant = thermal_state.T_intake_coolant(:);

% 化学计量比表达反应前供给量相对消耗量，因此使用 Q_entry 而不是出口或平均流量。
[q_o2, ~] = compute_air_reaction_rates(operating.i_current);
[q_h2, ~] = compute_hyd_reaction_rates(operating.i_current);
Y_O2_air = humid_air_o2_mass_fraction(operating.P_cathode_in);
Y_H2_hyd = humid_hydrogen_mass_fraction(operating.P_anode_in);

Stoich_air = stoich_from_entry_flow(Y_O2_air, mapping.air.Q_entry, q_o2, n);
Stoich_hyd = stoich_from_entry_flow(Y_H2_hyd, mapping.hyd.Q_entry, q_h2, n);

mapping.air.Y_O2 = Y_O2_air;
mapping.air.Stoich = Stoich_air;
mapping.air.q_o2 = q_o2;
mapping.hyd.Y_H2 = Y_H2_hyd;
mapping.hyd.Stoich = Stoich_hyd;
mapping.hyd.q_h2 = q_h2;
end

function P_sat = saturation_pressure_from_temperature(T)
T_c = T - 273.15;
P_sat = power(10, ...
    1.4454e-7 * power(T_c, 3) ...
    - 9.1837e-5 * power(T_c, 2) ...
    + 0.02953 * T_c ...
    - 2.1794) * 101325;
end

function Y = humid_air_o2_mass_fraction(P_total)
global RH_cathode P_sat_in
MOL_o2 = 32;
MOL_n2 = 28.02;
MOL_h2o = 18.02;

y_vap = min(max(RH_cathode * P_sat_in / max(P_total, eps), 0), 0.95);
y_dry = 1 - y_vap;
mass_o2 = 0.21 * y_dry * MOL_o2;
mass_n2 = 0.79 * y_dry * MOL_n2;
mass_vap = y_vap * MOL_h2o;
Y = mass_o2 / max(mass_o2 + mass_n2 + mass_vap, eps);
end

function Y = humid_hydrogen_mass_fraction(P_total)
global RH_anode P_sat_in
MOL_h2 = 2;
MOL_h2o = 18.02;

y_vap = min(max(RH_anode * P_sat_in / max(P_total, eps), 0), 0.95);
y_h2 = 1 - y_vap;
mass_h2 = y_h2 * MOL_h2;
mass_vap = y_vap * MOL_h2o;
Y = mass_h2 / max(mass_h2 + mass_vap, eps);
end

function ST = stoich_from_entry_flow(Y_reactant, Q_entry, q_consume, n)
% 对零电流等无消耗工况，化学计量比记为 Inf，避免除零。
if q_consume <= eps
    ST = inf(n, 1);
else
    ST = max(Y_reactant * Q_entry(:) / q_consume, eps);
end
end
