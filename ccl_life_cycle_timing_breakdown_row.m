function row = ccl_life_cycle_timing_breakdown_row( ...
    timing, params, cycle_elapsed_s)
%CCL_LIFE_CYCLE_TIMING_BREAKDOWN_ROW Convert cycle timing totals to cells.

names = ccl_life_cycle_timing_breakdown_names();
if ~ccl_life_cycle_timing_breakdown_enabled(params)
    row = num2cell(nan(1, numel(names)));
    return;
end

cycle_loop_overhead_s = max(cycle_elapsed_s - timing.total_s, 0);
row = {timing.outer_steps, timing.total_s, timing.substep_s, ...
    timing.moles_s, timing.rk4_s, timing.limiter_s, ...
    timing.remove_s, timing.source_s, timing.diffusion_s, ...
    timing.metrics_s, timing.substep_overhead_s, ...
    timing.step_overhead_s, cycle_loop_overhead_s};
end
