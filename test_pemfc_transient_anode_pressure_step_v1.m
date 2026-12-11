%% test_pemfc_transient_anode_pressure_step_v1.m
% Long coupled transient check with a small anode inlet pressure step.

clear; clc;

this_dir = fileparts(mfilename('fullpath'));
if ~isempty(this_dir)
    addpath(this_dir);
end

I0 = 10000;
P_cathode = 2 * 101325;
P_anode_base = P_cathode + 10000;
Q_coolant = 900;
RH_cathode = 0.5;
RH_anode = 1.0;
Stoich_air_in = 1.8;
Stoich_hyd_in = 1.8;

dt = 1e-3;
n_pre_steps = 20;
n_after_steps = 80;
n_steps = n_pre_steps + n_after_steps;
t_step = n_pre_steps * dt;
t_end = n_steps * dt;
step_ratio = 0.01;

options = anode_pressure_step_options(P_anode_base, t_step, step_ratio);

fprintf('\n=== Anode inlet pressure step long check ===\n');
fprintf('n_steps = %d, t_step = %.6g s, t_end = %.6g s, dt = %.6g s\n', ...
    n_steps, t_step, t_end, dt);
fprintf('P_anode base/final = %.3f / %.3f atm, step = %.3g %%\n', ...
    P_anode_base / 101325, P_anode_base * (1 + step_ratio) / 101325, ...
    step_ratio * 100);
fprintf('post_output = %d, compressor = %d, output_v_mode = %s\n', ...
    options.enable_post_output, options.enable_compressor, options.output_v_mode);

run_timer = tic;
[CV_V, T_max, Outpower_net, Lamda_min, S_max, Q_cathode_in, eff_ac, state, hist] = ...
    Pemfc_process_transient_v1( ...
    I0, P_cathode, P_anode_base, Q_coolant, RH_cathode, RH_anode, ...
    Stoich_air_in, Stoich_hyd_in, t_end, dt, options);
elapsed_s = toc(run_timer);

step_table = build_step_table(hist, options.P_anode_in_fn);
summary = build_step_summary(hist, state, step_table, elapsed_s, ...
    CV_V, T_max, Outpower_net, Lamda_min, S_max, Q_cathode_in, eff_ac, ...
    P_anode_base, t_step, step_ratio, n_pre_steps, n_after_steps);

print_step_summary(summary);

output_dir = fullfile(fileparts(this_dir), 'transient_results', ...
    'anode_pressure_step');
if ~exist(output_dir, 'dir')
    mkdir(output_dir);
end

timestamp = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
basename = sprintf('anode_pressure_step_%dsteps_dt_%s_step%03d_%s_%s', ...
    n_steps, dt_label(dt), n_pre_steps, pct_label(step_ratio), timestamp);
mat_path = fullfile(output_dir, [basename '.mat']);
csv_path = fullfile(output_dir, [basename '_steps.csv']);

save(mat_path, 'summary', 'step_table', 'state', 'hist');
writetable(step_table, csv_path);

plot_dir = fullfile(output_dir, [basename '_plots']);
plot_paths = plot_pemfc_anode_pressure_step_results_v1(mat_path, plot_dir);

fprintf('\nSaved anode pressure-step results:\n');
fprintf('  MAT: %s\n', mat_path);
fprintf('  CSV: %s\n', csv_path);
fprintf('  PLOTS: %s\n', plot_dir);
fprintf('  Plot files: %d\n', numel(fieldnames(plot_paths)));

assert_basic_anode_step_outputs(hist, state, step_table, summary);

if summary.hyd_solver_hit_max_iter_after_step
    warning('PemfcTransientV1:HydSolverMaxIterAfterStep', ...
        'Hyd solver reached max_iter=%d after the anode pressure step.', ...
        summary.hyd_solver_max_iter_limit);
end

fprintf('\nAnode inlet pressure step long check finished.\n');

function options = anode_pressure_step_options(P_anode_base, t_step, step_ratio)
options.gas_boundary_mode = 'pressure_pressure';
options.enable_electrochem = true;
options.enable_post_output = false;
options.enable_compressor = false;
options.save_full_state = false;
options.thermal_model = 'steady_output_t';
options.output_v_mode = 'cached_fast';
options.verbose_timing = false;
options.verbose_output_v_timing = false;
options.P_anode_in_fn = @(t) P_anode_base * ...
    (1 + step_ratio * double(t >= t_step));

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

function step_table = build_step_table(hist, P_anode_in_fn)
n_steps = numel(hist.t) - 1;
step = (1:n_steps).';
t_s = hist.t(2:end);
P_anode_in = arrayfun(P_anode_in_fn, t_s);
P_anode_in_atm = P_anode_in / 101325;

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

[airPMean, airPMin, airPMax] = matrix_envelope(hist.air.P_cell(2:end, :));
[airQEntryMean, airQEntryMin, airQEntryMax] = ...
    matrix_envelope(hist.air.Q_entry(2:end, :));
[airQExitMean, airQExitMin, airQExitMax] = ...
    matrix_envelope(hist.air.Q_exit(2:end, :));
[hydPMean, hydPMin, hydPMax] = matrix_envelope(hist.hyd.P_cell(2:end, :));
[hydQEntryMean, hydQEntryMin, hydQEntryMax] = ...
    matrix_envelope(hist.hyd.Q_entry(2:end, :));
[hydQExitMean, hydQExitMin, hydQExitMax] = ...
    matrix_envelope(hist.hyd.Q_exit(2:end, :));

airSolverMaxIter = zeros(n_steps, 1);
hydSolverMaxIter = zeros(n_steps, 1);
airContinuityResidual = zeros(n_steps, 1);
hydContinuityResidual = zeros(n_steps, 1);
airEdgeResidual = zeros(n_steps, 1);
hydEdgeResidual = zeros(n_steps, 1);
predictOutputVIter = zeros(n_steps, 1);
correctOutputVIter = zeros(n_steps, 1);
outputVPredict_s = zeros(n_steps, 1);
thermalOutputT_s = zeros(n_steps, 1);
outputVCorrect_s = zeros(n_steps, 1);
stepTotal_s = zeros(n_steps, 1);

for k = 1:n_steps
    solver_row = k + 1;
    airSolverMaxIter(k) = solver_value(hist, solver_row, 'air', 'max_iter_used');
    hydSolverMaxIter(k) = solver_value(hist, solver_row, 'hyd', 'max_iter_used');
    airContinuityResidual(k) = solver_value(hist, solver_row, 'air', ...
        'max_continuity_residual_inf');
    hydContinuityResidual(k) = solver_value(hist, solver_row, 'hyd', ...
        'max_continuity_residual_inf');
    airEdgeResidual(k) = solver_value(hist, solver_row, 'air', ...
        'max_edge_residual_inf');
    hydEdgeResidual(k) = solver_value(hist, solver_row, 'hyd', ...
        'max_edge_residual_inf');

    step_timing = timing_step(hist, k);
    predictOutputVIter(k) = timing_detail_value(step_timing, ...
        'output_v_predict_detail', 'iterations');
    correctOutputVIter(k) = timing_detail_value(step_timing, ...
        'output_v_correct_detail', 'iterations');
    outputVPredict_s(k) = timing_value(step_timing, 'output_v_predict');
    thermalOutputT_s(k) = timing_value(step_timing, 'thermal_output_t');
    outputVCorrect_s(k) = timing_value(step_timing, 'output_v_correct');
    stepTotal_s(k) = timing_value(step_timing, 'total');
end

step_table = table(step, t_s, P_anode_in, P_anode_in_atm, ...
    V_mean, V_min, V_max, dV_inf, dV_mean, ...
    T_mean_C, T_max_C, dT_inf, dT_mean, CV_V, Outpower_net, ...
    minStoichAir, minStoichHyd, ...
    airPMean, airPMin, airPMax, airQEntryMean, airQEntryMin, ...
    airQEntryMax, airQExitMean, airQExitMin, airQExitMax, ...
    hydPMean, hydPMin, hydPMax, hydQEntryMean, hydQEntryMin, ...
    hydQEntryMax, hydQExitMean, hydQExitMin, hydQExitMax, ...
    airMassResidual, hydMassResidual, airSolverMaxIter, ...
    hydSolverMaxIter, airContinuityResidual, hydContinuityResidual, ...
    airEdgeResidual, hydEdgeResidual, predictOutputVIter, ...
    correctOutputVIter, outputVPredict_s, thermalOutputT_s, ...
    outputVCorrect_s, stepTotal_s);
end

function summary = build_step_summary(hist, state, step_table, elapsed_s, ...
    CV_V, T_max, Outpower_net, Lamda_min, S_max, Q_cathode_in, eff_ac, ...
    P_anode_base, t_step, step_ratio, n_pre_steps, n_after_steps)
pre_idx = find(step_table.t_s < t_step, 1, 'last');
if isempty(pre_idx)
    pre_idx = 1;
end
after_rows = step_table.step >= n_pre_steps;
hyd_iter_after = step_table.hydSolverMaxIter(after_rows);
max_iter_limit = option_number(state, {'hyd_solver', 'max_iter'}, 80);

summary = struct();
summary.coupling_mode = 'vtv_predict_correct';
summary.thermal_model = option_char(state, 'thermal_model', '');
summary.output_v_mode = option_char(state, 'output_v_mode', '');
summary.elapsed_s = elapsed_s;
summary.n_steps = height(step_table);
summary.n_pre_steps = n_pre_steps;
summary.n_after_steps = n_after_steps;
summary.dt = hist.t(2) - hist.t(1);
summary.t_step = t_step;
summary.t_end = hist.t(end);
summary.step_ratio = step_ratio;
summary.P_anode_base = P_anode_base;
summary.P_anode_final = P_anode_base * (1 + step_ratio);
summary.P_anode_step_delta = P_anode_base * step_ratio;
summary.pre_step_index = step_table.step(pre_idx);
summary.pre_step_time = step_table.t_s(pre_idx);
summary.initial_V_mean = mean(hist.V(1, :));
summary.pre_step_V_mean = step_table.V_mean(pre_idx);
summary.final_V_mean = mean(hist.V(end, :));
summary.final_delta_V_mean_from_pre = ...
    summary.final_V_mean - summary.pre_step_V_mean;
summary.initial_T_mean_C = mean(hist.T_mea(1, :)) - 273.15;
summary.pre_step_T_mean_C = step_table.T_mean_C(pre_idx);
summary.final_T_mean_C = mean(hist.T_mea(end, :)) - 273.15;
summary.final_delta_T_mean_C_from_pre = ...
    summary.final_T_mean_C - summary.pre_step_T_mean_C;
summary.pre_step_dV_inf = step_table.dV_inf(pre_idx);
summary.final_dV_inf = step_table.dV_inf(end);
summary.max_dV_inf = max(step_table.dV_inf);
summary.pre_step_dT_inf = step_table.dT_inf(pre_idx);
summary.final_dT_inf = step_table.dT_inf(end);
summary.max_dT_inf = max(step_table.dT_inf);
summary.final_CV_V = CV_V;
summary.final_T_max_C = T_max;
summary.final_Outpower_net = Outpower_net;
summary.final_Lamda_min = Lamda_min;
summary.final_S_max = S_max;
summary.final_Q_cathode_in = Q_cathode_in;
summary.final_eff_ac = eff_ac;
summary.pre_step_min_Stoich_hyd = step_table.minStoichHyd(pre_idx);
summary.final_min_Stoich_air = step_table.minStoichAir(end);
summary.final_min_Stoich_hyd = step_table.minStoichHyd(end);
summary.final_delta_min_Stoich_hyd_from_pre = ...
    summary.final_min_Stoich_hyd - summary.pre_step_min_Stoich_hyd;
summary.max_air_mass_residual = max(step_table.airMassResidual);
summary.max_hyd_mass_residual = max(step_table.hydMassResidual);
summary.max_air_continuity_residual = max(step_table.airContinuityResidual);
summary.max_hyd_continuity_residual = max(step_table.hydContinuityResidual);
summary.max_air_edge_residual = max(step_table.airEdgeResidual);
summary.max_hyd_edge_residual = max(step_table.hydEdgeResidual);
summary.max_air_solver_iter = max(step_table.airSolverMaxIter);
summary.max_hyd_solver_iter = max(step_table.hydSolverMaxIter);
summary.hyd_solver_max_iter_limit = max_iter_limit;
summary.hyd_solver_hit_max_iter_after_step = ...
    any(hyd_iter_after >= max_iter_limit);
summary.mean_step_total_s = mean(step_table.stepTotal_s);
summary.mean_output_v_s = mean( ...
    step_table.outputVPredict_s + step_table.outputVCorrect_s);
summary.init_total_s = timing_init_value(hist, 'total');
summary.init_hyd_s = timing_init_value(hist, 'hyd_init');
summary.init_initial_output_v_s = timing_init_value(hist, 'initial_output_v');
summary.total_output_v_s = sum_finite([summary.init_initial_output_v_s; ...
    step_table.outputVPredict_s; step_table.outputVCorrect_s]);
summary.output_v_call_count_total = count_finite(step_table.outputVPredict_s) ...
    + count_finite(step_table.outputVCorrect_s);
end

function print_step_summary(summary)
fprintf('\n=== Anode pressure-step summary ===\n');
fprintf('elapsed              = %.3f s\n', summary.elapsed_s);
fprintf('P_anode base/final   = %.6g / %.6g atm\n', ...
    summary.P_anode_base / 101325, summary.P_anode_final / 101325);
fprintf('pre-step reference   = step %d, t = %.6g s\n', ...
    summary.pre_step_index, summary.pre_step_time);
fprintf('V_mean pre/final/delta = %.9g / %.9g / %.3e V\n', ...
    summary.pre_step_V_mean, summary.final_V_mean, ...
    summary.final_delta_V_mean_from_pre);
fprintf('T_mean pre/final/delta = %.9g / %.9g / %.3e degC\n', ...
    summary.pre_step_T_mean_C, summary.final_T_mean_C, ...
    summary.final_delta_T_mean_C_from_pre);
fprintf('dV_inf pre/final/max = %.3e / %.3e / %.3e V\n', ...
    summary.pre_step_dV_inf, summary.final_dV_inf, summary.max_dV_inf);
fprintf('dT_inf pre/final/max = %.3e / %.3e / %.3e K\n', ...
    summary.pre_step_dT_inf, summary.final_dT_inf, summary.max_dT_inf);
fprintf('min Stoich hyd pre/final/delta = %.6g / %.6g / %.3e\n', ...
    summary.pre_step_min_Stoich_hyd, summary.final_min_Stoich_hyd, ...
    summary.final_delta_min_Stoich_hyd_from_pre);
fprintf('max hyd continuity/edge residual = %.3e kg/s / %.3e Pa\n', ...
    summary.max_hyd_continuity_residual, summary.max_hyd_edge_residual);
fprintf('hyd solver max iter / hit limit after step = %d / %d\n', ...
    summary.max_hyd_solver_iter, summary.hyd_solver_hit_max_iter_after_step);
fprintf('mean step / Output_V = %.3f / %.3f s\n', ...
    summary.mean_step_total_s, summary.mean_output_v_s);
fprintf('init total / hyd / initial Output_V = %.3f / %.3f / %.3f s\n', ...
    summary.init_total_s, summary.init_hyd_s, summary.init_initial_output_v_s);
fprintf('total Output_V / calls = %.3f s / %d\n', ...
    summary.total_output_v_s, summary.output_v_call_count_total);
end

function assert_basic_anode_step_outputs(hist, state, step_table, summary)
assert(numel(hist.t) == summary.n_steps + 1);
assert(height(step_table) == summary.n_steps);
assert(all(isfinite(hist.V(:))));
assert(all(isfinite(hist.T_mea(:))));
assert(all(isfinite(hist.air.P_cell(:))));
assert(all(isfinite(hist.air.Q_entry(:))));
assert(all(isfinite(hist.air.Q_exit(:))));
assert(all(isfinite(hist.hyd.P_cell(:))));
assert(all(isfinite(hist.hyd.Q_entry(:))));
assert(all(isfinite(hist.hyd.Q_exit(:))));
step_values = table2array(step_table);
assert(all(isfinite(step_values(:))));
assert(all(isfinite(state.mapping.air.P_cell)));
assert(all(isfinite(state.mapping.hyd.P_cell)));
assert(all(state.mapping.air.Stoich > 0));
assert(all(state.mapping.hyd.Stoich > 0));
assert(min(step_table.minStoichAir) > 0);
assert(min(step_table.minStoichHyd) > 0);
assert(summary.max_hyd_continuity_residual <= 1e-8);
assert(summary.max_hyd_edge_residual <= 1e-3);
end

function [row_mean, row_min, row_max] = matrix_envelope(values)
row_mean = mean(values, 2);
row_min = min(values, [], 2);
row_max = max(values, [], 2);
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

function value = option_number(state, path, default_value)
value = default_value;
if ~isstruct(state) || ~isfield(state, 'options')
    return;
end
cursor = state.options;
for i = 1:numel(path)
    if ~isstruct(cursor) || ~isfield(cursor, path{i})
        return;
    end
    cursor = cursor.(path{i});
end
if isnumeric(cursor) && isscalar(cursor)
    value = cursor;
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

function value = count_finite(values)
value = sum(isfinite(values(:)));
end

function label = dt_label(dt)
label = sprintf('%.0e', dt);
label = strrep(label, '+', '');
label = strrep(label, '-', 'm');
end

function label = pct_label(step_ratio)
pct_value = step_ratio * 100;
label = sprintf('p%.3gpct', pct_value);
label = strrep(label, '.', 'p');
label = strrep(label, '+', '');
label = strrep(label, '-', 'm');
end
