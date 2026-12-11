function timing = ccl_life_initialize_cycle_timing_accumulator()
%CCL_LIFE_INITIALIZE_CYCLE_TIMING_ACCUMULATOR Zero per-cycle timing totals.

timing.outer_steps = 0;
timing.total_s = 0;
timing.substep_s = 0;
timing.moles_s = 0;
timing.rk4_s = 0;
timing.limiter_s = 0;
timing.remove_s = 0;
timing.source_s = 0;
timing.diffusion_s = 0;
timing.metrics_s = 0;
timing.substep_overhead_s = 0;
timing.step_overhead_s = 0;
end
