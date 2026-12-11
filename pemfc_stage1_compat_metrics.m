function metrics = pemfc_stage1_compat_metrics(V_cell,thermal,flow,x,health,p,options,b)
%PEMFC_STAGE1_COMPAT_METRICS Original reporting formulas, explicit inputs.
% V_cell N-by-1 V; thermal K; flow Pa/kg/s/rho; x cell stoichiometry and
% reaction rates; health normalized layer struct or legacy ECSA N-vector;
% p n/area; options reporting branches; b SI. Only derived ECSA is reported.
% Returns original metrics (T_max degC, CV percent; power W), plus original
% boundary diagnostics. This output adapter does not own numerical state.
A_act = p.A_act; n = p.n; coolant_dens = flow.coolant.properties.rho_kg_m3;

% 指标计算保持旧输出顺序，同时保留瞬态诊断字段在 metrics/state 中。
V_cell = V_cell(:);
Average_v = mean(V_cell);
metrics.CV_V = sqrt(sum(((Average_v - V_cell) / Average_v).^2.0) / n) * 100;
metrics.T_max = max(thermal.T_rep_K) - 273.15;
system_multiplier=4; air_system_multiplier=2;
if p.single_stack, system_multiplier=1; air_system_multiplier=1; end
metrics.Q_cathode_in = air_system_multiplier * flow.air.mapping.Q_inlet(1);
metrics.Outpower_all = system_multiplier * b.j_A_m2 * A_act * sum(V_cell);
metrics.V_stack_V = sum(V_cell);
metrics.I_cell_A = b.j_A_m2 * A_act;
metrics.I_system_A = system_multiplier * metrics.I_cell_A;
metrics.P_stack_W = metrics.Outpower_all;
if isstruct(health), health=health.ECSA_factor_cell; end
metrics.ECSA_factor_min = min(health);
metrics.ECSA_factor_max = max(health);
if p.single_stack
    metrics.power_pump = flow.coolant.volume_flow_m3_s*flow.coolant.delta_p_Pa/p.pump_efficiency;
else
    metrics.power_pump = 2 / coolant_dens * flow.coolant.delta_p_Pa / 0.7 * 4;
end
metrics.system_cell_multiplier=system_multiplier;
metrics.single_stack=p.single_stack;

if options.enable_compressor
    [metrics.power_ac, metrics.eff_ac] = enviroment_ac( ...
        options.altitude, b.air.P_in_abs_Pa, metrics.Q_cathode_in);
else
    metrics.power_ac = 0;
    metrics.eff_ac = NaN;
end

metrics.Outpower_net = metrics.Outpower_all - metrics.power_pump - metrics.power_ac;
metrics.Lamda_min = NaN;
metrics.S_max = NaN;
metrics.min_Stoich_air = min(x.air.stoich_cell);
metrics.min_Stoich_hyd = min(x.hyd.stoich_cell);
metrics.air_mass_residual = max(abs( ...
    flow.air.mapping.Q_mid - flow.air.mapping.Q_exit - x.air.q_o2));
metrics.hyd_mass_residual = max(abs( ...
    flow.hyd.mapping.Q_mid - flow.hyd.mapping.Q_exit - x.hyd.q_h2));
metrics = add_boundary_metrics(metrics, struct('air',flow.air.boundary,'hyd',flow.hyd.boundary));
end

function metrics = add_boundary_metrics(metrics, boundary)
metrics.air_target_inlet_mass_flow_kg_s = boundary.air.target_inlet_mass_flow_kg_s;
metrics.air_actual_inlet_mass_flow_kg_s = boundary.air.actual_inlet_mass_flow_kg_s;
metrics.air_inlet_flow_constraint_residual_kg_s = ...
    boundary.air.inlet_flow_constraint_residual_kg_s;
metrics.air_target_excess_ratio = boundary.air.target_excess_ratio;
metrics.air_actual_excess_ratio = boundary.air.actual_excess_ratio;
metrics.air_outlet_pressure_Pa = boundary.air.outlet_pressure_Pa;
metrics.hyd_target_inlet_mass_flow_kg_s = boundary.hyd.target_inlet_mass_flow_kg_s;
metrics.hyd_actual_inlet_mass_flow_kg_s = boundary.hyd.actual_inlet_mass_flow_kg_s;
metrics.hyd_inlet_flow_constraint_residual_kg_s = ...
    boundary.hyd.inlet_flow_constraint_residual_kg_s;
metrics.hyd_target_excess_ratio = boundary.hyd.target_excess_ratio;
metrics.hyd_actual_excess_ratio = boundary.hyd.actual_excess_ratio;
metrics.hyd_outlet_pressure_Pa = boundary.hyd.outlet_pressure_Pa;
end

