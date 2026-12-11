function params_step = ccl_life_prepare_aviation_step_params( ...
    params, T, RH, pO2, pH2, dt_sub)
%CCL_LIFE_PREPARE_AVIATION_STEP_PARAMS Update one outer-step forcing.

validate_scalar(T, 'T_ccl_K', @(x) x >= 200 && x <= 500);
validate_scalar(RH, 'RH_ccl_frac', @(x) x >= 0 && x <= 1);
validate_scalar(pO2, 'pO2_ccl_Pa', @(x) x > 0);
validate_scalar(pH2, 'pH2_acl_Pa', @(x) x > 0);
validate_scalar(dt_sub, 'dt_sub', @(x) x > 0);

boundary_mode = ccl_life_normalize_boundary_mode(params.boundary.mode);
if ~strcmp(boundary_mode, 'H2Air')
    error('ccl_life_prepare_aviation_step_params:boundaryMode', ...
        'Aviation forcing requires the H2Air boundary mode.');
end

params_step = params;
params_step.kinetics.T = T;
params_step.kinetics.RH = RH;
params_step.boundary.pO2 = pO2;
params_step.boundary.pH2 = pH2;

denom = params_step.boundary.K_H2 * pH2 ...
    + 2 * params_step.boundary.K_O2 * pO2;
params_step.boundary.delta_Pt = 2 * params_step.boundary.K_O2 ...
    * pO2 * params_step.boundary.delta_M / denom;
if ~(isfinite(params_step.boundary.delta_Pt) ...
        && params_step.boundary.delta_Pt > 0 ...
        && params_step.boundary.delta_Pt < params_step.boundary.delta_M)
    error('ccl_life_prepare_aviation_step_params:deltaPt', ...
        'The dynamic Pt-band distance must lie between 0 and delta_M.');
end

params_step.derived.rate_constants = ccl_life_prepare_rate_constants( ...
    params_step, T, RH);
params_step.transport.cPt_solver_dt = dt_sub;
params_step.transport.cPt_solver = ccl_life_prepare_cpt_solver( ...
    params_step, dt_sub);
end

function validate_scalar(value, name, range_test)
if ~(isnumeric(value) && isscalar(value) && isfinite(value) ...
        && range_test(value))
    error('ccl_life_prepare_aviation_step_params:invalidInput', ...
        '%s is outside its accepted range.', name);
end
end
