function [state,out,diagnostics] = pemfc_stage1_legacy_gas_step(side,old,step,p,numerics,context)
%PEMFC_STAGE1_LEGACY_GAS_STEP Advance one gas using the original solver.
% old: P(Pa)/Q(kg/s) column vectors; step: old/new time and dt(s), SI boundary,
% original gas/current profile handles, old T/Psat reference, target kg/s.
% context: frozen network/properties. Returns candidate state, mapped output,
% original convergence diagnostics. Does not advance any thermal state.
pemfc_stage1_legacy_gas_inputs(step.boundary_new,step.legacy_thermal_reference,p);
global Mix_dens Mix_visc water_visc
Mix_dens = context.legacy_properties.rho_kg_m3;
Mix_visc = context.legacy_properties.mu_Pa_s;
if strcmp(side,'air'), water_visc = context.legacy_properties.water_visc_Pa_s; end
opts = numerics.(side);
opts.boundary_mode = numerics.([side '_boundary_mode']);
target = step.target_mass_flow_kg_s;
opts.inlet_mass_flow_fn = @(t) target;
profile = step.gas_profile;
if strcmp(side,'air')
    solver = @transient_air_step3_implicit; name = 'air';
else
    solver = @transient_hyd_out_step3_implicit; name = 'hydrogen';
end
[~,P,Q,info] = solver(context.net,old.P_node_abs_Pa,old.m_dot_edge_kg_s, ...
    profile.P_in_abs_Pa_fn,profile.P_out_abs_Pa_fn,step.j_A_m2_fn, ...
    step.dt_s,step.t_old_s,step.t_new_s,opts);
state = struct('P_node_abs_Pa',P(end,:).','m_dot_edge_kg_s',Q(end,:).');
diagnostics = validate_transient_flow_result(name,state.P_node_abs_Pa, ...
    state.m_dot_edge_kg_s,info,sprintf('step t=%.6g s',step.t_new_s));
if p.single_stack && ~diagnostics.valid
    error('PemfcSingleStack:InvalidGasStep', ...
        '%s at t=%g s failed existing flow checks: %s.',name,step.t_new_s,diagnostics.status);
end
out = pemfc_stage1_legacy_gas_output(side,state,context,step.boundary_new,p,opts.boundary_mode,info);
end
