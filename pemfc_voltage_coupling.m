function [trial,work,diagnostics] = pemfc_voltage_coupling(p,old,V0,j_A_m2,coolant,interval_s,cache,settings,evaluate,observe)
%PEMFC_VOLTAGE_COUPLING Voltage fixed point over one frozen thermal interval.
% p thermal parameters; old accepted thermal state (K,J,s); V0 Nx1 V;
% j A/m2; coolant SI; interval [old,new] s; cache thermal/performance guesses.
% settings: voltage_tol_V, relaxation in (0,1], positive max_outer_iter.
% evaluate(T_M_K,performance_cache,k) returns performance, cache, check,timing.
% observe(event) optional callback receives every completed/rejected trial.
% trial has paired V/Q/T/performance; work is candidate cache ONLY. Physical
% old is never changed, every thermal trial starts there. No I/O/global.
% Only max(abs(Vout-Vin)) BEFORE relaxation determines outer convergence.
% Hard-invalid or exhausted iteration throws after reporting failure evidence.
validateattributes(V0,{'numeric'},{'vector','numel',p.n,'real','finite'});
validateattributes(settings.voltage_tol_V,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(settings.relaxation,{'numeric'},{'scalar','real','finite','>',0,'<=',1});
validateattributes(settings.max_outer_iter,{'numeric'},{'scalar','integer','positive'});
work=cache; Vin=V0(:); history=cell(0,1); warnings_seen=false;
previous_T=old.T_K; timer=tic;
for k=1:settings.max_outer_iter
    iteration_timer=tic;
    Q=j_A_m2*p.A_act_m2*(1.23-Vin);
    attempt=struct('iteration',k,'V_heat_input_V',Vin,'Q_applied_W',Q, ...
        'interval_s',interval_s,'old_t_s',old.t_s,'iterations',{history});
    emit('coupling_thermal',attempt);
    th_timer=tic;
    [candidate,heat,work.thermal]=thermal_shared_step(p,old,Q,coolant,interval_s,work.thermal);
    thermal_elapsed=toc(th_timer);
    attempt.thermal_candidate=candidate; attempt.heat=heat;
    emit('coupling_performance',attempt);
    try
        [performance,work.performance,check,timing]=evaluate(heat.T_M_K,work.performance,k);
        Vout=performance.V_cell_V(:);
        if ~check.hard_valid || numel(Vout)~=p.n || ~isreal(Vout) || any(~isfinite(Vout))
            error('PemfcCoupling:HardInvalid','Performance output is not hard valid.');
        end
    catch exception
        attempt.identifier=exception.identifier; attempt.message=exception.message;
        attempt.accepted=false; attempt.hard_valid=false;
        emit('coupling_hard_failure',attempt); rethrow(exception);
    end
    [residual,index]=max(abs(Vout-Vin));
    Qperf=j_A_m2*p.A_act_m2*(1.23-Vout);
    warnings_seen=warnings_seen || ~check.valid;
    record=struct('iteration',k,'V_heat_input_V',Vin,'V_performance_V',Vout, ...
        'Q_applied_W',Q,'Q_from_performance_W',Qperf,'Q_gap_W',Qperf-Q, ...
        'residual_vector_V',Vout-Vin,'max_voltage_residual_V',residual, ...
        'max_residual_cell',index,'T_K',candidate.T_K, ...
        'max_temperature_change_K',max(abs(candidate.T_K-previous_T)), ...
        'performance_check',check,'performance_timing',timing, ...
        'performance_internal',performance.internal_diagnostics, ...
        'thermal_cache_hit',heat.propagator_cache_hit, ...
        'thermal_elapsed_s',thermal_elapsed,'elapsed_s',toc(iteration_timer), ...
        'voltage_source_iteration',k-1,'voltage_source','previous_accepted_voltage');
    if k>1, record.voltage_source='relaxed_previous_outer_output'; end
    history{k,1}=record;
    converged=residual<settings.voltage_tol_V;
    diagnostics=struct('accepted',converged,'coupling_voltage_converged',converged, ...
        'performance_internal_converged',check.valid,'hard_valid',true, ...
        'warnings_seen',warnings_seen,'outer_iterations',k, ...
        'max_voltage_residual_V',residual,'max_residual_cell',index, ...
        'acceptance_reason','outer_iteration_limit','iterations',{history}, ...
        'settings',settings,'elapsed_s',toc(timer));
    if converged
        if check.valid, diagnostics.acceptance_reason='voltage_closed_modules_converged';
        else, diagnostics.acceptance_reason='voltage_closed_research_internal_warning'; end
    end
    trial=struct('thermal_state',candidate,'heat',heat,'performance',performance, ...
        'performance_check',check,'performance_timing',timing, ...
        'V_heat_input_V',Vin,'Q_applied_W',Q,'Q_from_performance_W',Qperf, ...
        'Q_gap_W',Qperf-Q);
    emit('coupling_iteration',struct('coupling',diagnostics,'trial',trial,'candidate_cache',work));
    if converged, return; end
    previous_T=candidate.T_K;
    Vin=Vin+settings.relaxation*(Vout-Vin);
end
error('PemfcCoupling:IterationLimit', ...
    'Voltage residual %.9g V at cell %d after %d trials exceeds configured strict %.9g V criterion.', ...
    residual,index,k,settings.voltage_tol_V);

    function emit(phase,data)
        if ~isempty(observe), observe(struct('phase',phase,'diagnostics',data)); end
    end
end
