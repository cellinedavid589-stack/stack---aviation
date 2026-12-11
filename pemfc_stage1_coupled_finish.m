function [next,sample] = pemfc_stage1_coupled_finish(sim,next,sample,b,health,params,numerics,checks,anode,timing,observer)
%PEMFC_STAGE1_COUPLED_FINISH Close thermal/performance feedback after gas once.
% sim accepted state; next/sample hold candidate gas/coolant; b frozen SI
% boundary and composition. Output candidates only; caller commits once.
% Gas/coolant validity retains original checks. No files/global/time retry.
t=b.t_s; last_exchange=[];
coolant=thermal_shared_coolant(b.coolant.T_in_K,sample.flow.coolant.m_dot_branch_kg_s,true);
cache=struct('thermal',sim.cache.thermal,'performance',sim.cache.performance);
[trial,work,coupling]=pemfc_voltage_coupling(params.thermal,sim.thermal_state, ...
    sim.coupling_memory.V_cell_V,b.j_A_m2,coolant,[sim.t_s t],cache, ...
    numerics.coupling,@performance_at_temperature,@observe);
next.thermal_state=trial.thermal_state;
next.cache.thermal=work.thermal; next.cache.performance=work.performance;
heat=trial.heat;
heat.source_hard_valid=true; heat.source_converged=NaN;
heat.source_status='outer_voltage_guess';
heat.source_iteration=coupling.outer_iterations;
heat.V_heat_input_V=trial.V_heat_input_V;
heat.V_performance_V=trial.performance.V_cell_V;
heat.Q_applied_W=trial.Q_applied_W;
heat.Q_from_performance_W=trial.Q_from_performance_W;
heat.Q_gap_W=trial.Q_gap_W;
heat.Q_corrected_W=trial.Q_from_performance_W;
heat.Q_correction_difference_W=trial.Q_gap_W;
heat.corrector_converged=trial.performance_check.valid;
sample.thermal=struct('T_rep_K',heat.T_M_K,'T_mean_K',mean(heat.T_M_K), ...
    'T_inlet_manifold_air_K',repmat(b.air.T_in_K,params.shared.n+1,1), ...
    'T_inlet_manifold_hyd_K',repmat(b.hyd.T_in_K,params.shared.n+1,1), ...
    'T_inlet_manifold_coolant_K',repmat(b.coolant.T_in_K,params.shared.n+1,1),'shared',heat);
sample.performance=trial.performance;
sample.thermal_diagnostics=struct('completed',true,'convergence_status','linear_exponential', ...
    'temperature_is_dynamic_state',true,'propagator_cache_hit',heat.propagator_cache_hit);
coupling.gas_converged=checks.air.valid && checks.hyd.valid;
coupling.coolant_converged=sample.flow.coolant.info.converged;
coupling.valid=coupling.coupling_voltage_converged && coupling.performance_internal_converged ...
    && coupling.gas_converged && coupling.coolant_converged ...
    && sample.flow.air.boundary.valid && sample.flow.hyd.boundary.valid && anode.valid;
skipped=struct('context','Output_V','valid',true,'hard_valid',true,'status','skipped');
sample.diagnostics=struct('valid',coupling.valid,'anode_boundary',anode, ...
    'air_flow',checks.air,'hyd_flow',checks.hyd,'air_boundary',sample.flow.air.boundary, ...
    'hyd_boundary',sample.flow.hyd.boundary,'coolant_flow',sample.flow.coolant.info, ...
    'output_v_predict',skipped,'output_v_correct',trial.performance_check, ...
    'output_v',skipped,'coupling',coupling);
sample.coupling=coupling; sample.t_s=t; sample.boundary_input=b;
sample.exchange_predict=[]; sample.exchange_correct=last_exchange;
sample.V_predict_V=trial.V_heat_input_V; % legacy alias only, not a predictor solve
sample.accepted=true;
next.t_s=t; next.coupling_memory=struct('T_rep_K',heat.T_M_K, ...
    'T_mean_K',mean(heat.T_M_K),'P_sat_Pa',last_exchange.P_sat_Pa, ...
    'V_cell_V',sample.performance.V_cell_V);
next.diagnostics_cumulative_valid=sim.diagnostics_cumulative_valid && sample.diagnostics.valid;
timing.output_v_predict=0; timing.output_v_correct=0; timing.thermal_output_t=0;
for k=1:numel(coupling.iterations)
    r=coupling.iterations{k};
    timing.output_v_correct=timing.output_v_correct+r.performance_timing.total;
    timing.thermal_output_t=timing.thermal_output_t+r.thermal_elapsed_s;
end
timing.output_v_correct_detail=trial.performance_timing;
timing.output_v_predict_diagnostics=skipped;
timing.output_v_correct_diagnostics=trial.performance_check; timing.output_v_diagnostics=skipped;
sample.timing=timing;
    function [out,c,check,detail]=performance_at_temperature(T,c,k)
        last_exchange=pemfc_stage1_exchange(sample.flow,b,T,params.shared,'outer_iteration',t);
        in=pemfc_stage1_performance_input(last_exchange,health,sprintf('outer %d t=%.6g s',k,t));
        [out,c,check,detail]=pemfc_stage1_performance(in,params.performance,numerics.performance,c);
    end
    function observe(event)
        data=event.diagnostics; data.boundary_input=b;
        data.air_flow=checks.air; data.hyd_flow=checks.hyd;
        data.coolant_flow=sample.flow.coolant.info;
        if ~isempty(last_exchange), data.performance_exchange=last_exchange; end
        pemfc_stage1_notify(observer,t,event.phase,data);
    end
end
