function diagnostics = validate_transient_output_v_result(V_value, internal, timing, context)
%VALIDATE_TRANSIENT_OUTPUT_V_RESULT Check voltage, Nernst inputs and exit mode.

V_value = V_value(:);
isreal_voltage = isreal(V_value);
all_finite_voltage = all(isfinite(real(V_value)) & isfinite(imag(V_value)));

nernst_available = isstruct(internal) && isfield(internal, 'nernst') ...
    && isstruct(internal.nernst) && isfield(internal.nernst, 'valid');
nernst_valid = nernst_available && logical(internal.nernst.valid);
min_p_h2 = get_nested_numeric(internal, {'nernst','min_p_H2_inlet'}, NaN);
min_p_o2 = get_nested_numeric(internal, {'nernst','min_p_O2_inlet'}, NaN);

first_all_converged = get_numeric_field(timing, 'first_all_converged', NaN);
iterations = get_numeric_field(timing, 'iterations', NaN);
max_iter = get_numeric_field(timing, 'max_iter', NaN);
cache_reused = get_numeric_field(timing, 'cache_reused', NaN);
mode = get_text_field(timing, 'mode', 'unknown');
fully_converged = isfinite(first_all_converged);
hit_iteration_limit = ~fully_converged && isfinite(iterations) ...
    && isfinite(max_iter) && iterations > max_iter;
hard_valid = isreal_voltage && all_finite_voltage && nernst_valid;
valid = hard_valid && fully_converged;

if ~nernst_valid
    status = 'invalid_nernst_partial_pressure';
elseif ~isreal_voltage
    status = 'nonreal_voltage';
elseif ~all_finite_voltage
    status = 'nonfinite_voltage';
elseif hit_iteration_limit
    status = 'output_v_iteration_limit';
elseif ~fully_converged
    status = 'output_v_not_converged';
else
    status = 'valid';
end

diagnostics = struct( ...
    'context',char(context), ...
    'valid',valid, ...
    'hard_valid',hard_valid, ...
    'status',status, ...
    'isreal_voltage',isreal_voltage, ...
    'all_finite_voltage',all_finite_voltage, ...
    'nernst_available',nernst_available, ...
    'nernst_valid',nernst_valid, ...
    'min_p_H2_inlet_Pa',min_p_h2, ...
    'min_p_O2_inlet_Pa',min_p_o2, ...
    'fully_converged',fully_converged, ...
    'hit_iteration_limit',hit_iteration_limit, ...
    'first_all_converged',first_all_converged, ...
    'iterations',iterations, ...
    'max_iter',max_iter, ...
    'output_v_mode',mode, ...
    'cache_reused',cache_reused);

if ~nernst_valid
    error('PemfcTransientV1:InvalidNernstPartialPressure', ...
        '[%s] Invalid Nernst pressure: min p_H2=%.6e Pa, min p_O2=%.6e Pa.', ...
        char(context),min_p_h2,min_p_o2);
elseif ~isreal_voltage
    error('PemfcTransientV1:NonrealVoltage', ...
        '[%s] Output_V returned a nonreal voltage.', char(context));
elseif ~all_finite_voltage
    error('PemfcTransientV1:NonfiniteVoltage', ...
        '[%s] Output_V returned a nonfinite voltage.', char(context));
elseif ~fully_converged
    if hit_iteration_limit
        warning_id = 'PemfcTransientV1:OutputVIterationLimit';
    else
        warning_id = 'PemfcTransientV1:OutputVConvergenceUnknown';
    end
    warning(warning_id, ...
        ['[%s] Output_V exited without satisfying all internal convergence ', ...
        'checks: status=%s, iterations=%.0f, max_iter=%.0f. ', ...
        'Warm-start cache is retained.'], ...
        char(context),status,iterations,max_iter);
end
end

function value = get_numeric_field(data, field_name, default_value)
value = default_value;
if isstruct(data) && isfield(data, field_name)
    candidate = data.(field_name);
    if isnumeric(candidate) && isscalar(candidate)
        value = candidate;
    end
end
end

function value = get_nested_numeric(data, path, default_value)
value = default_value;
cursor = data;
for k = 1:numel(path)
    if ~isstruct(cursor) || ~isfield(cursor, path{k})
        return;
    end
    cursor = cursor.(path{k});
end
if isnumeric(cursor) && isscalar(cursor)
    value = cursor;
end
end

function value = get_text_field(data, field_name, default_value)
value = default_value;
if isstruct(data) && isfield(data, field_name)
    candidate = data.(field_name);
    if ischar(candidate) || (isstring(candidate) && isscalar(candidate))
        value = char(candidate);
    end
end
end
