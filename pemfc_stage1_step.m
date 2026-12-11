function [next,sample] = pemfc_stage1_step(sim,task,health,params,numerics,observer)
%PEMFC_STAGE1_STEP One physical step: legacy V-T-V or voltage fixed point.
% sim: accepted flow state/context, coupling memory and private caches only;
% task/health/params/numerics are experiment/module inputs. No history/files
% are passed to modules. Outputs are candidates until the caller accepts.
% SI throughout. No time refinement, retry, fallback or new tolerance.
% On any hard error the caller still owns the unmodified accepted sim.
timer = tic; next = sim;
t = sim.t_s + task.dt_s;
pemfc_stage1_notify(observer,t,'boundary',struct());
b = pemfc_stage1_boundary(task,t);
b = pemfc_stage1_inlet_boundary(b,params.shared);
[anode,targets] = pemfc_stage1_check_boundary(b,params.flow,numerics.flow,false);
available = struct('anode_boundary',anode);
if strcmp(params.thermal.mode,'shared_mean3'), available.boundary_input = b; end
step = struct('boundary_new',b,'t_old_s',sim.t_s,'t_new_s',t, ...
    'dt_s',task.dt_s,'j_A_m2_fn',task.j_A_m2_fn, ...
    'legacy_thermal_reference',sim.coupling_memory);
for side = {'air','hyd'}
    s = side{1}; pemfc_stage1_notify(observer,t,['flow_' s],available);
    step.gas_profile = task.(s); step.target_mass_flow_kg_s = targets.(s);
    if strcmp(params.thermal.mode,'shared_mean3')
        available.flow_attempt = step;
        pemfc_stage1_notify(observer,t,['flow_' s],available);
    end
    watch = tic;
    [next.flow_state.(s),sample.flow.(s),checks.(s)] = ...
        pemfc_stage1_legacy_gas_step(s,sim.flow_state.(s),step,params.flow, ...
        numerics.flow,sim.context.flow.(s));
    timing.([s '_solve']) = toc(watch);
    available.([s '_flow']) = checks.(s);
end
timing.mapping = sample.flow.air.mapping_elapsed_s + sample.flow.hyd.mapping_elapsed_s;
pemfc_stage1_notify(observer,t,'coolant',available); watch = tic;
[sample.flow.coolant,next.cache.coolant] = pemfc_stage1_legacy_coolant( ...
    b.coolant,params.flow,numerics.flow.reuse_coolant_solution, ...
    sim.cache.coolant,round(t/task.dt_s),t);
timing.coolant_solve = toc(watch); available.coolant_flow = sample.flow.coolant.info;
if isfield(numerics,'coupling') && strcmp(numerics.coupling.mode,'voltage_fixed_point')
    [next,sample]=pemfc_stage1_coupled_finish(sim,next,sample,b,health,params, ...
        numerics,checks,anode,timing,observer);
    sample.timing.total=toc(timer);
    pemfc_stage1_notify(observer,t,'step_computed',sample.diagnostics);
    return
end
watch = tic;
xp = pemfc_stage1_exchange(sample.flow,b,sim.coupling_memory.T_rep_K, ...
    params.shared,'predictor',sim.t_s);
timing.global_before_thermal = toc(watch);
in = pemfc_stage1_performance_input(xp,health,sprintf('predictor t=%.6g s',t));
if strcmp(params.thermal.mode,'shared_mean3'), available.predictor_input = in; end
pemfc_stage1_notify(observer,t,'performance_predictor',available); watch = tic;
[pred,next.cache.performance,dp,tp] = pemfc_stage1_performance( ...
    in,params.performance,numerics.performance,sim.cache.performance);
timing.output_v_predict = toc(watch); timing.output_v_predict_detail = tp;
available.output_v_predict = dp;
if strcmp(params.thermal.mode,'shared_mean3')
    available.boundary_input = b;
    available.predictor_voltage_V = pred.V_cell_V;
    available.thermal_attempt = struct('T_in_K',b.coolant.T_in_K, ...
        'm_dot_kg_s',sample.flow.coolant.m_dot_branch_kg_s,'interval_s',[sim.t_s t], ...
        'Q_W',b.j_A_m2*params.shared.A_act*(1.23-pred.V_cell_V(:)));
    pemfc_stage1_notify(observer,t,'thermal',available);
    thermal_in = struct('Q_W',b.j_A_m2*params.shared.A_act*(1.23-pred.V_cell_V(:)), ...
        'coolant',thermal_shared_coolant(b.coolant.T_in_K,sample.flow.coolant.m_dot_branch_kg_s,true), ...
        'interval_s',[sim.t_s t]);
    available.thermal_attempt = thermal_in;
    pemfc_stage1_notify(observer,t,'thermal',available); watch = tic;
    [next.thermal_state,heat,next.cache.thermal] = thermal_shared_step( ...
        params.thermal,sim.thermal_state,thermal_in.Q_W,thermal_in.coolant, ...
        thermal_in.interval_s,sim.cache.thermal);
    heat.source_hard_valid = dp.hard_valid;
    heat.source_converged = dp.valid;
    heat.source_status = dp.status;
    sample.thermal = struct('T_rep_K',heat.T_M_K,'T_mean_K',mean(heat.T_M_K), ...
        'T_inlet_manifold_air_K',repmat(b.air.T_in_K,params.shared.n+1,1), ...
        'T_inlet_manifold_hyd_K',repmat(b.hyd.T_in_K,params.shared.n+1,1), ...
        'T_inlet_manifold_coolant_K',repmat(b.coolant.T_in_K,params.shared.n+1,1), ...
        'shared',heat);
    thermal_check = struct('completed',true,'convergence_status','linear_exponential', ...
        'temperature_is_dynamic_state',true,'propagator_cache_hit',heat.propagator_cache_hit);
else
    thermal_in = pemfc_stage1_thermal_input(sample.flow,b,xp,pred.V_cell_V);
    pemfc_stage1_notify(observer,t,'thermal',available); watch = tic;
    [sample.thermal,thermal_check] = pemfc_stage1_legacy_thermal(thermal_in,params.thermal);
end
timing.thermal_output_t = toc(watch);
watch = tic;
xc = pemfc_stage1_exchange(sample.flow,b,sample.thermal.T_rep_K,params.shared,'corrector',t);
timing.global_after_thermal = toc(watch);
in = pemfc_stage1_performance_input(xc,health,sprintf('corrector t=%.6g s',t));
if strcmp(params.thermal.mode,'shared_mean3'), available.corrector_input = in; end
pemfc_stage1_notify(observer,t,'performance_corrector',available); watch = tic;
[sample.performance,next.cache.performance,dc,tc] = pemfc_stage1_performance( ...
    in,params.performance,numerics.performance,next.cache.performance);
timing.output_v_correct = toc(watch); timing.output_v_correct_detail = tc;
if strcmp(params.thermal.mode,'shared_mean3')
    sample.thermal.shared.Q_corrected_W = b.j_A_m2*params.shared.A_act*(1.23-sample.performance.V_cell_V(:));
    sample.thermal.shared.Q_correction_difference_W = ...
        sample.thermal.shared.Q_corrected_W-sample.thermal.shared.Q_source_W;
    sample.thermal.shared.corrector_converged = dc.valid;
    sample.thermal.shared.V_heat_input_V=pred.V_cell_V;
    sample.thermal.shared.V_performance_V=sample.performance.V_cell_V;
    sample.thermal.shared.Q_applied_W=sample.thermal.shared.Q_source_W;
    sample.thermal.shared.Q_from_performance_W=sample.thermal.shared.Q_corrected_W;
    sample.thermal.shared.Q_gap_W=sample.thermal.shared.Q_correction_difference_W;
end
skipped = struct('context','Output_V','valid',true,'hard_valid',true,'status','skipped');
timing.output_v_predict_diagnostics = dp; timing.output_v_correct_diagnostics = dc;
timing.output_v_diagnostics = skipped;
d = struct('valid',anode.valid && checks.air.valid && checks.hyd.valid ...
    && sample.flow.air.boundary.valid && sample.flow.hyd.boundary.valid ...
    && sample.flow.coolant.info.converged && dp.valid && dc.valid && skipped.valid, ...
    'anode_boundary',anode,'air_flow',checks.air,'hyd_flow',checks.hyd, ...
    'air_boundary',sample.flow.air.boundary,'hyd_boundary',sample.flow.hyd.boundary, ...
    'coolant_flow',sample.flow.coolant.info,'output_v_predict',dp, ...
    'output_v_correct',dc,'output_v',skipped);
sample.t_s = t; sample.boundary_input = b;
sample.exchange_predict = xp; sample.exchange_correct = xc;
sample.V_predict_V = pred.V_cell_V; sample.diagnostics = d;
sample.thermal_diagnostics = thermal_check; sample.accepted = true;
next.t_s = t; next.coupling_memory = struct('T_rep_K',xc.T_rep_K, ...
    'T_mean_K',xc.T_mean_K,'P_sat_Pa',xc.P_sat_Pa);
next.diagnostics_cumulative_valid = sim.diagnostics_cumulative_valid && d.valid;
next.coupling_memory.V_cell_V=sample.performance.V_cell_V;
sample.coupling=pemfc_stage1_uncoupled_status(dp,dc,checks.air.valid && checks.hyd.valid, ...
    sample.flow.coolant.info.converged,'vtv');
timing.total = toc(timer); sample.timing = timing;
pemfc_stage1_notify(observer,t,'step_computed',d);
end
