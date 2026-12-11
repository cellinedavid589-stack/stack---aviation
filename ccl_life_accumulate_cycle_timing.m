function timing = ccl_life_accumulate_cycle_timing(timing, step_info, params)
%CCL_LIFE_ACCUMULATE_CYCLE_TIMING Add one outer-step timing record.

if ~ccl_life_cycle_timing_breakdown_enabled(params) || isempty(step_info)
    return;
end

timing.outer_steps = timing.outer_steps + 1;
timing.total_s = timing.total_s + timing_value(step_info, 'timing_total_s');
timing.substep_s = timing.substep_s ...
    + timing_value(step_info, 'timing_substep_s');
timing.moles_s = timing.moles_s ...
    + timing_value(step_info, 'timing_moles_s');
timing.rk4_s = timing.rk4_s + timing_value(step_info, 'timing_rk4_s');
timing.limiter_s = timing.limiter_s ...
    + timing_value(step_info, 'timing_limiter_s');
timing.remove_s = timing.remove_s ...
    + timing_value(step_info, 'timing_remove_s');
timing.source_s = timing.source_s ...
    + timing_value(step_info, 'timing_source_s');
timing.diffusion_s = timing.diffusion_s ...
    + timing_value(step_info, 'timing_diffusion_s');
timing.metrics_s = timing.metrics_s ...
    + timing_value(step_info, 'timing_metrics_s');
timing.substep_overhead_s = timing.substep_overhead_s ...
    + timing_value(step_info, 'timing_substep_overhead_s');
timing.step_overhead_s = timing.step_overhead_s ...
    + timing_value(step_info, 'timing_step_overhead_s');
end

function value = timing_value(step_info, field_name)
value = 0;
if isfield(step_info, field_name)
    value = step_info.(field_name);
end
if isempty(value) || ~isnumeric(value)
    value = 0;
    return;
end
value = value(1);
if ~(isfinite(value) && value > 0)
    value = 0;
end
end
