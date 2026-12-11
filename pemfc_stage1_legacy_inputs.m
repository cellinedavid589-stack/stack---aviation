function inputs = pemfc_stage1_legacy_inputs(I_test, P_cathode, P_anode, Q_coolant, RH_c, RH_a, ST_air, ST_hyd, t_end, dt, options)
%PEMFC_STAGE1_LEGACY_INPUTS Original experiment input normalization only.
% Scalars or time(s) handles: j A/m2, P Pa(abs), coolant L/min, RH/ST
% dimensionless. Returns original profile fields and inlet K/time settings.
% No model solve or state update; conversion to SI coolant occurs in task.
% 输入支持常数或函数句柄；函数句柄用于阶跃、扰动等瞬态边界。
inputs.i_current_fn = make_fn(I_test);
inputs.P_cathode_in_fn = get_function_option(options, 'P_cathode_in_fn', make_fn(P_cathode));
inputs.P_anode_in_fn = get_function_option(options, 'P_anode_in_fn', make_fn(P_anode));
inputs.Q_coolant_in_fn = get_function_option(options, 'Q_coolant_in_fn', make_fn(Q_coolant));
inputs.RH_cathode_fn = get_function_option(options, 'RH_cathode_fn', make_fn(RH_c));
inputs.RH_anode_fn = get_function_option(options, 'RH_anode_fn', make_fn(RH_a));
inputs.Stoich_air_in_fn = get_function_option(options, ...
    'Stoich_air_in_fn', make_fn(ST_air));
inputs.Stoich_hyd_in_fn = get_function_option(options, ...
    'Stoich_hyd_in_fn', make_fn(ST_hyd));
inputs.Stoich_air_in = inputs.Stoich_air_in_fn(0);
inputs.Stoich_hyd_in = inputs.Stoich_hyd_in_fn(0);
inputs.T_air_in = get_option(options, 'T_air_in', 75 + 273.15);
inputs.T_hyd_in = get_option(options, 'T_hyd_in', 75 + 273.15);
inputs.T_coolant_in = get_option(options, 'T_coolant_in', 75 + 273.15);
inputs.t_end = t_end;
inputs.dt_global = dt;
end

function fn = make_fn(value)
if isa(value, 'function_handle')
    fn = value;
else
    fn = @(t) value;
end
end

function fn = get_function_option(options, field_name, default_fn)
if isfield(options, field_name) && ~isempty(options.(field_name))
    fn = options.(field_name);
else
    fn = default_fn;
end
end

function value = get_option(options, name, default_value)
if isfield(options, name) && ~isempty(options.(name))
    value = options.(name);
else
    value = default_value;
end
end
