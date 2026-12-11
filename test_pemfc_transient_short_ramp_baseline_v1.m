function result = test_pemfc_transient_short_ramp_baseline_v1()
%TEST_PEMFC_TRANSIENT_SHORT_RAMP_BASELINE_V1 Run the agreed 350-cell baseline.
% Usage (from this folder): result = test_pemfc_transient_short_ramp_baseline_v1;
% No inputs. result contains config/options, final state, complete hist,
% runtime, exported tables and paths. Hist arrays use time-by-cell ordering.
% SI units: time s, pressure Pa absolute, temperature K, current density A/m2,
% mass flow kg/s, voltage V. The existing coolant input remains in L/min.
% Each run creates its own directory under short_ramp_baseline_results.
% Existing initialization and V-T-V steps own all state updates. No model,
% tolerance or cache overrides are introduced. Failures are logged/rethrown
% by the peripheral runner; a failed core call cannot return partial hist.

cfg.n_cell = 350;
cfg.dt_s = 1;
cfg.t_end_s = 60;
cfg.ramp_start_s = 10;
cfg.ramp_end_s = 40;
cfg.j_initial_A_cm2 = 1;
cfg.j_final_A_cm2 = 1.5;
cfg.ramp_rate_A_cm2_min = 1;
cfg.P_cathode_Pa = 250e3;
cfg.P_anode_Pa = 270e3;
cfg.T_air_in_K = 348.15;
cfg.T_hyd_in_K = 348.15;
cfg.T_coolant_in_K = 348.15;
cfg.T_initial_K = 353.15;
cfg.RH_cathode = 1;
cfg.RH_anode = 1;
cfg.stoich_air = 1.6;
cfg.stoich_hyd = 1.6;
cfg.Q_coolant_L_min = 900;
cfg.ECSA_factor_cell = ones(cfg.n_cell,1);
cfg.ccl_cell_ids = 1:cfg.n_cell;
cfg.parameter_source = 'run_pemfc_transient_aviation_profile_v1 defaults';
cfg.profile_source = 'User-confirmed short ramp, 2026-11-19';
cfg.output_root = fullfile(fileparts(mfilename('fullpath')), ...
    'short_ramp_baseline_results');

% Same options as the aviation entry; numerical defaults remain in the core.
options.n = cfg.n_cell;
options.gas_boundary_mode = 'mixed';
options.enable_electrochem = true;
options.enable_post_output = false;
options.enable_compressor = false;
options.save_full_state = true;
options.thermal_model = 'steady_output_t';
options.output_v_mode = 'cached_fast';
options.verbose_timing = false;
options.verbose_output_v_timing = false;
options.progress_interval_s = 10;
options.reuse_coolant_solution = true;
options.T_air_in = cfg.T_air_in_K;
options.T_hyd_in = cfg.T_hyd_in_K;
options.T_coolant_in = cfg.T_coolant_in_K;
options.T_initial = cfg.T_initial_K;
options.ccl_history_cell_ids = cfg.ccl_cell_ids;
options.ECSA_factor_cell = cfg.ECSA_factor_cell;

% Vector-capable profile: 1 before 10 s, ramp to 1.5 at 40 s, then hold.
j_A_m2_fn = @(t) 1e4 * (cfg.j_initial_A_cm2 + ...
    cfg.ramp_rate_A_cm2_min/60 * ...
    min(max(t-cfg.ramp_start_s,0),cfg.ramp_end_s-cfg.ramp_start_s));
result = run_pemfc_short_ramp_baseline_v1(cfg,options,j_A_m2_fn);
end
