function condition = aviation_ccl_operating_condition_v1(case_id)
%AVIATION_CCL_OPERATING_CONDITION_V1 Coupled aviation condition catalog.
% Coolant is actual single-stack flow: 550 L/min; inlet 65/75 C for NT/HT
% (user-confirmed 2026-12-11). Gas inlet and initial stack temperatures stay
% separately defined. Flow is converted to SI at the experiment gateway.
% Air stoichiometry is 1.6 for all four cases (user-confirmed 2026-12-11);
% hydrogen stoichiometry remains 1.4.
%
% Canonical case IDs:
%   normal_temp_normal_pressure
%   normal_temp_low_pressure
%   high_temp_normal_pressure
%   high_temp_low_pressure

if nargin ~= 1 || ~(ischar(case_id) && isrow(case_id) ...
        || isstring(case_id) && isscalar(case_id))
    error('AviationCCLCondition:InvalidCaseId', ...
        'case_id must be scalar text.');
end
case_id = lower(strtrim(char(string(case_id))));

condition = struct();
condition.schema_version = 'aviation_ccl_operating_condition_v1';
condition.case_id = case_id;
condition.RH_cathode = 0.6;
condition.RH_anode = 0.6;
condition.stoich_air = 1.6;
condition.stoich_hyd = 1.4;
condition.Q_coolant_L_min = 550;

switch case_id
    case 'normal_temp_normal_pressure'
        condition.temperature_level = 'normal';
        condition.pressure_level = 'normal';
    case 'normal_temp_low_pressure'
        condition.temperature_level = 'normal';
        condition.pressure_level = 'low';
    case 'high_temp_normal_pressure'
        condition.temperature_level = 'high';
        condition.pressure_level = 'normal';
    case 'high_temp_low_pressure'
        condition.temperature_level = 'high';
        condition.pressure_level = 'low';
    otherwise
        error('AviationCCLCondition:UnknownCaseId', ...
            ['Unknown case_id %s. Use normal_temp_normal_pressure, ', ...
            'normal_temp_low_pressure, high_temp_normal_pressure, ', ...
            'or high_temp_low_pressure.'],case_id);
end

switch condition.temperature_level
    case 'normal'
        condition.T_air_in_K = 75+273.15;
        condition.T_hyd_in_K = 75+273.15;
        condition.T_coolant_in_K = 65+273.15;
        condition.T_initial_K = 80+273.15;
    case 'high'
        condition.T_air_in_K = 90+273.15;
        condition.T_hyd_in_K = 90+273.15;
        condition.T_coolant_in_K = 75+273.15;
        condition.T_initial_K = 90+273.15;
end

switch condition.pressure_level
    case 'normal'
        condition.P_anode_initial_Pa = 270e3;
        condition.P_cathode_initial_Pa = 250e3;
        condition.P_anode_cruise_Pa = 210e3;
        condition.P_cathode_cruise_Pa = 190e3;
    case 'low'
        condition.P_anode_initial_Pa = 190e3;
        condition.P_cathode_initial_Pa = 170e3;
        condition.P_anode_cruise_Pa = 130e3;
        condition.P_cathode_cruise_Pa = 110e3;
end

validate_condition(condition);
end

function validate_condition(condition)
numeric_fields = {'RH_cathode','RH_anode','stoich_air','stoich_hyd', ...
    'Q_coolant_L_min','T_air_in_K','T_hyd_in_K','T_coolant_in_K', ...
    'T_initial_K','P_anode_initial_Pa','P_cathode_initial_Pa', ...
    'P_anode_cruise_Pa','P_cathode_cruise_Pa'};
for i = 1:numel(numeric_fields)
    validateattributes(condition.(numeric_fields{i}),{'numeric'}, ...
        {'scalar','real','finite','positive'});
end
if condition.RH_cathode > 1 || condition.RH_anode > 1
    error('AviationCCLCondition:InvalidHumidity', ...
        'Relative humidity must not exceed one.');
end
if abs((condition.P_anode_initial_Pa ...
        - condition.P_cathode_initial_Pa)-20e3) > 1e-9 ...
        || abs((condition.P_anode_cruise_Pa ...
        - condition.P_cathode_cruise_Pa)-20e3) > 1e-9
    error('AviationCCLCondition:InvalidPressureDifference', ...
        'Anode pressure must remain 20 kPa above cathode pressure.');
end
if abs((condition.P_anode_initial_Pa ...
        - condition.P_anode_cruise_Pa)-60e3) > 1e-9 ...
        || abs((condition.P_cathode_initial_Pa ...
        - condition.P_cathode_cruise_Pa)-60e3) > 1e-9
    error('AviationCCLCondition:InvalidPressureRamp', ...
        'Initial-to-cruise pressure drop must be 60 kPa.');
end
end
