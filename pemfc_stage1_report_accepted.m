function pemfc_stage1_report_accepted(sim,state,~,~)
%PEMFC_STAGE1_REPORT_ACCEPTED Optional peripheral legacy timing/progress text.
% Inputs are accepted snapshots from the runner callback. Reads explicit
% options only; never writes numerical state or files. Time in seconds.
if state.options.verbose_timing
    if sim.t_s == 0, label = 'init'; timing = state.timing.init;
    else, label = sprintf('step t=%.6g',sim.t_s); timing = state.timing.last_step; end
    fprintf('[timing:%s]',label); names = fieldnames(timing);
    for k = 1:numel(names)
        value = timing.(names{k});
        if isnumeric(value) && isscalar(value), fprintf(' %s=%.4fs',names{k},value); end
    end
    fprintf('\n');
end
interval = state.options.progress_interval_s;
if interval <= 0 || sim.t_s <= 0, return; end
previous = sim.t_s-state.dt;
crossed = floor((sim.t_s+100*eps(max(sim.t_s,1)))/interval) ...
    > floor((previous+100*eps(max(previous,1)))/interval);
if crossed
    fprintf(['[transient progress] t=%.0f/%.0f s (%5.1f%%), ', ...
        'step=%d/%d, V_stack=%.3f V, P_net=%.3f kW\n'], ...
        sim.t_s,state.t_end,min(100,100*sim.t_s/state.t_end), ...
        round(sim.t_s/state.dt),round(state.t_end/state.dt), ...
        state.metrics.V_stack_V,state.metrics.Outpower_net/1000);
end
end
