%% test_pemfc_transient_zero_fixed_point_v1.m
% Long zero-disturbance fixed-point check for the coupled transient driver.
%
% This script is intentionally separate from test_pemfc_transient_coupling_v1.
% It runs one constant operating condition for 20 time steps, keeps expensive
% post-processing and compressor calls disabled, and writes compact numeric
% outputs for later analysis.

clear; clc;

this_dir = fileparts(mfilename('fullpath'));
if ~isempty(this_dir)
    addpath(this_dir);
end

I0 = 10000;
P_cathode = 2 * 101325;
P_anode = P_cathode + 10000;
Q_coolant = 900;
RH_cathode = 0.5;
RH_anode = 1.0;
Stoich_air_in = 1.8;
Stoich_hyd_in = 1.8;

dt = 1e-3;
n_steps = 20;
t_end = n_steps * dt;

options = fixed_point_options();

fprintf('\n=== Zero-disturbance fixed-point check ===\n');
fprintf('n_steps = %d, t_end = %.6g s, dt = %.6g s\n', n_steps, t_end, dt);
fprintf('post_output = %d, compressor = %d, output_v_mode = %s\n', ...
    options.enable_post_output, options.enable_compressor, options.output_v_mode);

run_timer = tic;
[CV_V, T_max, Outpower_net, Lamda_min, S_max, Q_cathode_in, eff_ac, state, hist] = ...
    Pemfc_process_transient_v1( ...
    I0, P_cathode, P_anode, Q_coolant, RH_cathode, RH_anode, ...
    Stoich_air_in, Stoich_hyd_in, t_end, dt, options);
elapsed_s = toc(run_timer);

step_table = build_step_table(hist);
summary = build_fixed_point_summary(hist, state, step_table, elapsed_s, ...
    CV_V, T_max, Outpower_net, Lamda_min, S_max, Q_cathode_in, eff_ac);

print_fixed_point_summary(summary);

output_dir = fullfile(fileparts(this_dir), 'transient_results', 'fixed_point');
if ~exist(output_dir, 'dir')
    mkdir(output_dir);
end

timestamp = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
basename = sprintf('zero_fixed_point_%dsteps_dt_%s_%s', ...
    n_steps, dt_label(dt), timestamp);
mat_path = fullfile(output_dir, [basename '.mat']);
csv_path = fullfile(output_dir, [basename '_steps.csv']);

save(mat_path, 'summary', 'step_table', 'state', 'hist');
writetable(step_table, csv_path);

plot_dir = fullfile(output_dir, [basename '_plots']);
plot_paths = plot_pemfc_fixed_point_results_v1(mat_path, plot_dir);

fprintf('\nSaved fixed-point results:\n');
fprintf('  MAT: %s\n', mat_path);
fprintf('  CSV: %s\n', csv_path);
fprintf('  PLOTS: %s\n', plot_dir);
fprintf('  Plot files: %d\n', numel(fieldnames(plot_paths)));

assert_basic_fixed_point_outputs(hist, state, step_table, n_steps);

fprintf('\nZero-disturbance fixed-point check finished.\n');

function options = fixed_point_options()
options.gas_boundary_mode = 'pressure_pressure';
options.enable_electrochem = true;
options.enable_post_output = false;
options.enable_compressor = false;
options.save_full_state = false;
options.thermal_model = 'steady_output_t';
options.output_v_mode = 'cached_fast';
options.verbose_timing = false;
options.verbose_output_v_timing = false;

options.air_solver.max_iter = 80;
options.air_solver.tol_P = 1e-5;
options.air_solver.tol_Q = 1e-10;
options.air_solver.relaxation = 0.75;
options.air_solver.verbose = false;

options.hyd_solver.max_iter = 80;
options.hyd_solver.tol_P = 1e-2;
options.hyd_solver.tol_Q = 1e-9;
options.hyd_solver.relaxation = 1.0;
options.hyd_solver.verbose = false;
end

function step_table = build_step_table(hist)
n_steps = numel(hist.t) - 1;
step = (1:n_steps).';
t_s = hist.t(2:end);

V_now = hist.V(2:end, :);
V_prev = hist.V(1:end - 1, :);
T_now = hist.T_mea(2:end, :);
T_prev = hist.T_mea(1:end - 1, :);

dV = abs(V_now - V_prev);
dT = abs(T_now - T_prev);

V_mean = mean(V_now, 2);
V_min = min(V_now, [], 2);
V_max = max(V_now, [], 2);
dV_inf = max(dV, [], 2);
dV_mean = mean(dV, 2);
T_mean_C = mean(T_now, 2) - 273.15;
T_max_C = max(T_now, [], 2) - 273.15;
dT_inf = max(dT, [], 2);
dT_mean = mean(dT, 2);

CV_V = metric_vector(hist, 'CV_V', 2:n_steps + 1);
Outpower_net = metric_vector(hist, 'Outpower_net', 2:n_steps + 1);
minStoichAir = metric_vector(hist, 'min_Stoich_air', 2:n_steps + 1);
minStoichHyd = metric_vector(hist, 'min_Stoich_hyd', 2:n_steps + 1);
airMassResidual = metric_vector(hist, 'air_mass_residual', 2:n_steps + 1);
hydMassResidual = metric_vector(hist, 'hyd_mass_residual', 2:n_steps + 1);

airSolverMaxIter = zeros(n_steps, 1);
hydSolverMaxIter = zeros(n_steps, 1);
airContinuityResidual = zeros(n_steps, 1);
hydContinuityResidual = zeros(n_steps, 1);
airEdgeResidual = zeros(n_steps, 1);
hydEdgeResidual = zeros(n_steps, 1);
predictOutputVIter = zeros(n_steps, 1);
correctOutputVIter = zeros(n_steps, 1);
predictCacheReused = zeros(n_steps, 1);
correctCacheReused = zeros(n_steps, 1);
outputVPredict_s = zeros(n_steps, 1);
thermalOutputT_s = zeros(n_steps, 1);
outputVCorrect_s = zeros(n_steps, 1);
stepTotal_s = zeros(n_steps, 1);

for k = 1:n_steps
    solver_row = k + 1;
    airSolverMaxIter(k) = solver_value(hist, solver_row, 'air', 'max_iter_used');
    hydSolverMaxIter(k) = solver_value(hist, solver_row, 'hyd', 'max_iter_used');
    airContinuityResidual(k) = solver_value(hist, solver_row, 'air', 'max_continuity_residual_inf');
    hydContinuityResidual(k) = solver_value(hist, solver_row, 'hyd', 'max_continuity_residual_inf');
    airEdgeResidual(k) = solver_value(hist, solver_row, 'air', 'max_edge_residual_inf');
    hydEdgeResidual(k) = solver_value(hist, solver_row, 'hyd', 'max_edge_residual_inf');

    step_timing = timing_step(hist, k);
    predictOutputVIter(k) = timing_detail_value(step_timing, 'output_v_predict_detail', 'iterations');
    correctOutputVIter(k) = timing_detail_value(step_timing, 'output_v_correct_detail', 'iterations');
    predictCacheReused(k) = timing_detail_value(step_timing, 'output_v_predict_detail', 'cache_reused');
    correctCacheReused(k) = timing_detail_value(step_timing, 'output_v_correct_detail', 'cache_reused');
    outputVPredict_s(k) = timing_value(step_timing, 'output_v_predict');
    thermalOutputT_s(k) = timing_value(step_timing, 'thermal_output_t');
    outputVCorrect_s(k) = timing_value(step_timing, 'output_v_correct');
    stepTotal_s(k) = timing_value(step_timing, 'total');
end

step_table = table(step, t_s, V_mean, V_min, V_max, dV_inf, dV_mean, ...
    T_mean_C, T_max_C, dT_inf, dT_mean, CV_V, Outpower_net, ...
    minStoichAir, minStoichHyd, airMassResidual, hydMassResidual, ...
    airSolverMaxIter, hydSolverMaxIter, airContinuityResidual, ...
    hydContinuityResidual, airEdgeResidual, hydEdgeResidual, ...
    predictOutputVIter, correctOutputVIter, predictCacheReused, ...
    correctCacheReused, outputVPredict_s, thermalOutputT_s, ...
    outputVCorrect_s, stepTotal_s);
end

function summary = build_fixed_point_summary(hist, state, step_table, elapsed_s, ...
    CV_V, T_max, Outpower_net, Lamda_min, S_max, Q_cathode_in, eff_ac)
summary = struct();
summary.coupling_mode = 'vtv_predict_correct';
summary.thermal_model = option_char(state, 'thermal_model', '');
summary.output_v_mode = option_char(state, 'output_v_mode', '');
summary.elapsed_s = elapsed_s;
summary.n_steps = height(step_table);
summary.dt = hist.t(2) - hist.t(1);
summary.t_end = hist.t(end);
summary.initial_V_mean = mean(hist.V(1, :));
summary.final_V_mean = mean(hist.V(end, :));
summary.initial_T_mean_C = mean(hist.T_mea(1, :)) - 273.15;
summary.final_T_mean_C = mean(hist.T_mea(end, :)) - 273.15;
summary.final_CV_V = CV_V;
summary.final_T_max_C = T_max;
summary.final_Outpower_net = Outpower_net;
summary.final_Lamda_min = Lamda_min;
summary.final_S_max = S_max;
summary.final_Q_cathode_in = Q_cathode_in;
summary.final_eff_ac = eff_ac;
summary.first_dV_inf = step_table.dV_inf(1);
summary.final_dV_inf = step_table.dV_inf(end);
summary.max_dV_inf = max(step_table.dV_inf);
summary.first_dT_inf = step_table.dT_inf(1);
summary.final_dT_inf = step_table.dT_inf(end);
summary.max_dT_inf = max(step_table.dT_inf);
summary.final_min_Stoich_air = step_table.minStoichAir(end);
summary.final_min_Stoich_hyd = step_table.minStoichHyd(end);
summary.max_air_mass_residual = max(step_table.airMassResidual);
summary.max_hyd_mass_residual = max(step_table.hydMassResidual);
summary.max_air_continuity_residual = max(step_table.airContinuityResidual);
summary.max_hyd_continuity_residual = max(step_table.hydContinuityResidual);
summary.mean_step_total_s = mean(step_table.stepTotal_s);
summary.mean_output_v_s = mean(step_table.outputVPredict_s + step_table.outputVCorrect_s);
summary.init_total_s = timing_init_value(hist, 'total');
summary.init_air_s = timing_init_value(hist, 'air_init');
summary.init_hyd_s = timing_init_value(hist, 'hyd_init');
summary.init_coolant_s = timing_init_value(hist, 'coolant_init');
summary.init_initial_output_v_s = timing_init_value(hist, 'initial_output_v');
summary.step_output_v_total_s = sum_finite( ...
    step_table.outputVPredict_s + step_table.outputVCorrect_s);
summary.total_output_v_s = sum_finite([ ...
    summary.init_initial_output_v_s; summary.step_output_v_total_s]);
summary.output_v_call_count_total = count_finite(step_table.outputVPredict_s) ...
    + count_finite(step_table.outputVCorrect_s);
summary.predict_output_v_iterations_total = sum_finite(step_table.predictOutputVIter);
summary.correct_output_v_iterations_total = sum_finite(step_table.correctOutputVIter);
summary.predict_output_v_iterations_max = max_finite(step_table.predictOutputVIter);
summary.correct_output_v_iterations_max = max_finite(step_table.correctOutputVIter);
summary.final_step_is_smaller_than_first = ...
    step_table.dV_inf(end) <= step_table.dV_inf(1) && ...
    step_table.dT_inf(end) <= step_table.dT_inf(1);
end

function print_fixed_point_summary(summary)
fprintf('\n=== Fixed-point summary ===\n');
fprintf('elapsed              = %.3f s\n', summary.elapsed_s);
fprintf('V_mean initial/final = %.9g / %.9g V\n', ...
    summary.initial_V_mean, summary.final_V_mean);
fprintf('T_mean initial/final = %.9g / %.9g degC\n', ...
    summary.initial_T_mean_C, summary.final_T_mean_C);
fprintf('dV_inf first/final/max = %.3e / %.3e / %.3e V\n', ...
    summary.first_dV_inf, summary.final_dV_inf, summary.max_dV_inf);
fprintf('dT_inf first/final/max = %.3e / %.3e / %.3e K\n', ...
    summary.first_dT_inf, summary.final_dT_inf, summary.max_dT_inf);
fprintf('final CV_V / T_max   = %.6g %% / %.6g degC\n', ...
    summary.final_CV_V, summary.final_T_max_C);
fprintf('final min Stoich air/hyd = %.6g / %.6g\n', ...
    summary.final_min_Stoich_air, summary.final_min_Stoich_hyd);
fprintf('max mass residual air/hyd = %.3e / %.3e kg/s\n', ...
    summary.max_air_mass_residual, summary.max_hyd_mass_residual);
fprintf('mean step / Output_V = %.3f / %.3f s\n', ...
    summary.mean_step_total_s, summary.mean_output_v_s);
fprintf('coupling / output_v_mode = %s / %s\n', ...
    summary.coupling_mode, summary.output_v_mode);
fprintf('init total / hyd / initial Output_V = %.3f / %.3f / %.3f s\n', ...
    summary.init_total_s, summary.init_hyd_s, summary.init_initial_output_v_s);
fprintf('total Output_V / calls = %.3f s / %d\n', ...
    summary.total_output_v_s, summary.output_v_call_count_total);
fprintf('final step smaller than first = %d\n', ...
    summary.final_step_is_smaller_than_first);
end

function assert_basic_fixed_point_outputs(hist, state, step_table, expected_steps)
assert(numel(hist.t) == expected_steps + 1);
assert(height(step_table) == expected_steps);
assert(all(isfinite(hist.V(:))));
assert(all(isfinite(hist.T_mea(:))));
assert(all(isfinite(step_table.dV_inf)));
assert(all(isfinite(step_table.dT_inf)));
assert(all(isfinite(state.mapping.air.P_cell)));
assert(all(isfinite(state.mapping.hyd.P_cell)));
assert(all(state.mapping.air.Stoich > 0));
assert(all(state.mapping.hyd.Stoich > 0));
end

function values = metric_vector(hist, field_name, rows)
values = NaN(numel(rows), 1);
for i = 1:numel(rows)
    row = rows(i);
    if numel(hist.metrics) >= row && isfield(hist.metrics(row), field_name)
        values(i) = hist.metrics(row).(field_name);
    end
end
end

function value = solver_value(hist, row, side_name, field_name)
value = NaN;
if ~isfield(hist, 'solver') || numel(hist.solver) < row
    return;
end
if ~isfield(hist.solver(row), side_name)
    return;
end
solver_info = hist.solver(row).(side_name);
if isstruct(solver_info) && isfield(solver_info, field_name)
    value = solver_info.(field_name);
end
end

function step_timing = timing_step(hist, step_index)
step_timing = struct();
if isfield(hist, 'timing_step') && numel(hist.timing_step) >= step_index
    step_timing = hist.timing_step{step_index};
end
end

function value = timing_detail_value(step_timing, detail_name, field_name)
value = NaN;
if ~isstruct(step_timing) || ~isfield(step_timing, detail_name)
    return;
end
detail = step_timing.(detail_name);
if isstruct(detail) && isfield(detail, field_name)
    value = detail.(field_name);
end
end

function value = timing_value(step_timing, field_name)
value = NaN;
if isstruct(step_timing) && isfield(step_timing, field_name)
    value = step_timing.(field_name);
end
end

function value = timing_init_value(hist, field_name)
value = NaN;
if isfield(hist, 'timing_init') && isstruct(hist.timing_init) ...
        && isfield(hist.timing_init, field_name)
    value = hist.timing_init.(field_name);
end
end

function value = option_char(state, field_name, default_value)
value = default_value;
if isstruct(state) && isfield(state, 'options') ...
        && isfield(state.options, field_name)
    raw_value = state.options.(field_name);
    if ischar(raw_value)
        value = raw_value;
    elseif isstring(raw_value)
        value = char(raw_value);
    end
end
end

function value = sum_finite(values)
values = values(:);
values = values(isfinite(values));
if isempty(values)
    value = NaN;
else
    value = sum(values);
end
end

function value = max_finite(values)
values = values(:);
values = values(isfinite(values));
if isempty(values)
    value = NaN;
else
    value = max(values);
end
end

function value = count_finite(values)
value = sum(isfinite(values(:)));
end

function label = dt_label(dt)
label = sprintf('%.0e', dt);
label = strrep(label, '+', '');
label = strrep(label, '-', 'm');
end
