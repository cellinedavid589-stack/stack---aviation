function [m_dot_target, diagnostics] = compute_target_inlet_mass_flow( ...
    side_name, i_current_value, P_inlet, T_gas, relative_humidity, ...
    target_excess_ratio, n_cells, A_active, composition)
%COMPUTE_TARGET_INLET_MASS_FLOW Convert excess ratio to wet inlet mass flow.
%
% The formulas intentionally match flow_u_air_in and flow_u_hyd_out so the
% legacy steady solution is a fixed point of the mixed-boundary transient
% solver. Pressures are Pa, temperature is K, and mass flow is kg/s.

% Optional composition selects the unified boundary; omitted preserves legacy.
if nargin>=9 && ~isempty(composition)
    [m_dot_target,diagnostics]=wet_inlet_target(composition,i_current_value, ...
        target_excess_ratio,n_cells,A_active);
    return
end
side_name = normalize_side_name(side_name);
values = [i_current_value, P_inlet, T_gas, relative_humidity, ...
    target_excess_ratio, n_cells, A_active];
inputs_are_finite = isreal(values) && all(isfinite(values));
P_sat = saturation_pressure_from_temperature(T_gas);
P_vap = relative_humidity * P_sat;
dry_partial_pressure = P_inlet - P_vap;

valid_common = inputs_are_finite && i_current_value >= 0 ...
    && P_inlet > 0 && T_gas > 0 && relative_humidity >= 0 ...
    && target_excess_ratio >= 0 && n_cells > 0 && A_active > 0 ...
    && dry_partial_pressure > 0;

F = 96485.3383;
MOL_h2o = 18.02;
switch side_name
    case 'air'
        MOL_o2 = 32;
        MOL_n2 = 28.02;
        MOL_air = 28.97;
        q_reactant_cell = i_current_value * A_active * MOL_o2 / 4000 / F;
        dry_reactant_mass_fraction = 0.21 * MOL_o2 ...
            / (0.21 * MOL_o2 + 0.79 * MOL_n2);
        dry_mass_flow = target_excess_ratio * (2 * n_cells) ...
            * q_reactant_cell / dry_reactant_mass_fraction;
        humidification_factor = 1 + MOL_h2o * P_vap ...
            / (MOL_air * max(dry_partial_pressure, eps));
    case 'hydrogen'
        MOL_h2 = 2;
        q_reactant_cell = i_current_value * A_active * MOL_h2 / 2000 / F;
        dry_reactant_mass_fraction = 1;
        dry_mass_flow = target_excess_ratio * n_cells * q_reactant_cell;
        humidification_factor = 1 + MOL_h2o * P_vap ...
            / (MOL_h2 * max(dry_partial_pressure, eps));
end

if valid_common
    m_dot_target = dry_mass_flow * humidification_factor;
else
    m_dot_target = NaN;
end
feasible = valid_common && isfinite(m_dot_target) && m_dot_target >= 0;
if feasible
    status = 'feasible';
elseif ~inputs_are_finite
    status = 'nonfinite_input';
elseif dry_partial_pressure <= 0
    status = 'vapor_pressure_exceeds_inlet_pressure';
elseif target_excess_ratio < 0
    status = 'negative_target_excess_ratio';
elseif i_current_value < 0
    status = 'negative_current_density';
else
    status = 'invalid_input';
end

diagnostics = struct( ...
    'side',side_name, ...
    'feasible',feasible, ...
    'status',status, ...
    'target_mass_flow_kg_s',m_dot_target, ...
    'target_excess_ratio',target_excess_ratio, ...
    'unit_excess_ratio_mass_flow_kg_s',dry_mass_flow ...
        / max(target_excess_ratio, eps) * humidification_factor, ...
    'reactant_consumption_per_cell_kg_s',q_reactant_cell, ...
    'dry_reactant_mass_fraction',dry_reactant_mass_fraction, ...
    'humidification_factor',humidification_factor, ...
    'saturation_pressure_Pa',P_sat, ...
    'water_vapor_partial_pressure_Pa',P_vap, ...
    'dry_gas_partial_pressure_Pa',dry_partial_pressure, ...
    'temperature_K',T_gas, ...
    'relative_humidity',relative_humidity, ...
    'inlet_pressure_Pa',P_inlet);

% At zero target ratio, form the unit-flow value directly rather than from
% a 0/eps quotient so actual excess-ratio diagnostics remain meaningful.
if target_excess_ratio == 0
    switch side_name
        case 'air'
            diagnostics.unit_excess_ratio_mass_flow_kg_s = ...
                (2 * n_cells) * q_reactant_cell ...
                / dry_reactant_mass_fraction * humidification_factor;
        case 'hydrogen'
            diagnostics.unit_excess_ratio_mass_flow_kg_s = ...
                n_cells * q_reactant_cell * humidification_factor;
    end
end
end

function side_name = normalize_side_name(value)
side_name = lower(char(value));
if ismember(side_name, {'air', 'cathode', 'cathode_air'})
    side_name = 'air';
elseif ismember(side_name, {'hyd', 'h2', 'hydrogen', 'anode'})
    side_name = 'hydrogen';
else
    error('compute_target_inlet_mass_flow:InvalidSide', ...
        'side_name must identify cathode air or anode hydrogen.');
end
end

function P_sat = saturation_pressure_from_temperature(T)
T_c = T - 273.15;
P_sat = power(10, ...
    1.4454e-7 * power(T_c, 3) ...
    - 9.1837e-5 * power(T_c, 2) ...
    + 0.02953 * T_c ...
    - 2.1794) * 101325;
end
