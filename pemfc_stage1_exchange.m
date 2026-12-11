function x = pemfc_stage1_exchange(flow,b,T_rep_K,p,phase,temperature_source_time_s)
%PEMFC_STAGE1_EXCHANGE Construct the two old coupling conventions explicitly.
% flow: current mapped gas P/Q and coolant results (SI); b: SI boundary;
% T_rep_K: selected N-by-1 representative temperature. p: n/area.
% x: temperature/Psat, pre-reaction P and cell stoichiometry; SI except
% dimensionless composition/ratios. Pure bridge expressions extracted from
% update_transient_global_variables; reaction rates use explicit old adapter.
% This does not advance time, write legacy exchange globals or solve models.
x.T_rep_K = T_rep_K(:); x.T_mean_K = mean(T_rep_K);
x.P_sat_Pa = pemfc_stage1_saturation_pressure(x.T_mean_K);
rates = pemfc_stage1_legacy_reaction(b.j_A_m2,p.A_act);
if isfield(b.air,'composition')
    x.air=wet_performance_port(b.air.composition,flow.air.mapping.P_pre, ...
        flow.air.mapping.Q_entry,rates.q_o2,T_rep_K);
    x.hyd=wet_performance_port(b.hyd.composition,flow.hyd.mapping.P_pre, ...
        flow.hyd.mapping.Q_entry,rates.q_h2,T_rep_K);
    x.air.Y_O2=b.air.composition.Y_reactant; x.air.q_o2=rates.q_o2;
    x.hyd.Y_H2=b.hyd.composition.Y_reactant; x.hyd.q_h2=rates.q_h2;
else
Ya = humid_air_o2_mass_fraction(b.air.P_in_abs_Pa,b.air.RH_in,x.P_sat_Pa);
Yh = humid_hydrogen_mass_fraction(b.hyd.P_in_abs_Pa,b.hyd.RH_in,x.P_sat_Pa);
x.air = struct('P_pre_abs_Pa',flow.air.mapping.P_pre(:), ...
    'stoich_cell',stoich_from_entry_flow(Ya,flow.air.mapping.Q_entry,rates.q_o2,p.n), ...
    'Y_O2',Ya,'q_o2',rates.q_o2,'RH_in',b.air.RH_in);
x.hyd = struct('P_pre_abs_Pa',flow.hyd.mapping.P_pre(:), ...
    'stoich_cell',stoich_from_entry_flow(Yh,flow.hyd.mapping.Q_entry,rates.q_h2,p.n), ...
    'Y_H2',Yh,'q_h2',rates.q_h2,'RH_in',b.hyd.RH_in);
end
x.j_A_m2 = b.j_A_m2;
x.phase = phase; x.gas_time_s = b.t_s;
x.temperature_source_time_s = temperature_source_time_s;
end

function Y = humid_air_o2_mass_fraction(P_total,RH_cathode,P_sat_in)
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

function Y = humid_hydrogen_mass_fraction(P_total,RH_anode,P_sat_in)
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
