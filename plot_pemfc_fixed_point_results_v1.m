function plot_paths = plot_pemfc_fixed_point_results_v1(mat_path, output_dir)
%PLOT_PEMFC_FIXED_POINT_RESULTS_V1 Create fixed-point diagnostic PNG plots.

if nargin < 1 || isempty(mat_path)
    error('plot_pemfc_fixed_point_results_v1:MissingInput', ...
        'mat_path is required.');
end

mat_path = char(mat_path);
if nargin < 2 || isempty(output_dir)
    [mat_dir, mat_name] = fileparts(mat_path);
    output_dir = fullfile(mat_dir, [mat_name '_plots']);
else
    output_dir = char(output_dir);
end

if ~exist(output_dir, 'dir')
    mkdir(output_dir);
end

data = load(mat_path);
required_names = {'summary', 'step_table', 'hist', 'state'};
for i = 1:numel(required_names)
    if ~isfield(data, required_names{i})
        error('plot_pemfc_fixed_point_results_v1:MissingData', ...
            'MAT file is missing required variable: %s', required_names{i});
    end
end

summary = data.summary;
step_table = data.step_table;
hist = data.hist;
state = data.state;

plot_paths = struct();
plot_paths.convergence = fullfile(output_dir, 'convergence.png');
plot_paths.timing = fullfile(output_dir, 'timing.png');
plot_paths.step_timing_breakdown = ...
    fullfile(output_dir, 'step_timing_breakdown.png');
plot_paths.voltage_temperature_profiles = ...
    fullfile(output_dir, 'voltage_temperature_profiles.png');
plot_paths.voltage_temperature_heatmap = ...
    fullfile(output_dir, 'voltage_temperature_heatmap.png');
plot_paths.flow_pressure_profiles = ...
    fullfile(output_dir, 'flow_pressure_profiles.png');
plot_paths.stoich_residual_solver = ...
    fullfile(output_dir, 'stoich_residual_solver.png');

save_convergence_plot(step_table, summary, plot_paths.convergence);
save_timing_plot(step_table, summary, plot_paths.timing);
save_step_timing_breakdown_plot(hist, step_table, ...
    plot_paths.step_timing_breakdown);
save_voltage_temperature_profiles(hist, plot_paths.voltage_temperature_profiles);
save_voltage_temperature_heatmap(hist, plot_paths.voltage_temperature_heatmap);
save_flow_pressure_profiles(hist, state, plot_paths.flow_pressure_profiles);
save_stoich_residual_solver_plot(step_table, plot_paths.stoich_residual_solver);
end

function save_convergence_plot(step_table, summary, output_path)
fig = figure('Visible', 'off', 'Color', 'w');
step = table_vector(step_table, 'step');

subplot(2, 2, 1);
semilogy(step, table_vector(step_table, 'dV_inf'), '-o', 'LineWidth', 1.3);
grid on;
xlabel('Step');
ylabel('dV inf (V)');
title('Voltage Fixed-Point Change');

subplot(2, 2, 2);
semilogy(step, table_vector(step_table, 'dT_inf'), '-o', 'LineWidth', 1.3);
grid on;
xlabel('Step');
ylabel('dT inf (K)');
title('Temperature Fixed-Point Change');

subplot(2, 2, 3);
plot(step, table_vector(step_table, 'V_mean'), '-o', 'LineWidth', 1.3);
grid on;
xlabel('Step');
ylabel('V mean (V)');
title('Mean Cell Voltage');

subplot(2, 2, 4);
plot(step, table_vector(step_table, 'T_mean_C'), '-o', ...
    step, table_vector(step_table, 'T_max_C'), '-s', 'LineWidth', 1.3);
grid on;
xlabel('Step');
ylabel('Temperature (degC)');
title('MEA Temperature');
legend({'Mean', 'Max'}, 'Location', 'best');

sgtitle(sprintf('Zero Fixed Point: %s, %.0f steps', ...
    summary_field(summary, 'coupling_mode', 'unknown'), ...
    summary_field(summary, 'n_steps', height(step_table))));
saveas(fig, output_path);
close(fig);
end

function save_timing_plot(step_table, summary, output_path)
fig = figure('Visible', 'off', 'Color', 'w');
step = table_vector(step_table, 'step');
predict_s = table_vector(step_table, 'outputVPredict_s');
correct_s = table_vector(step_table, 'outputVCorrect_s');

subplot(2, 2, 1);
plot(step, table_vector(step_table, 'stepTotal_s'), '-o', 'LineWidth', 1.3);
grid on;
xlabel('Step');
ylabel('Seconds');
title('Step Total Time');

subplot(2, 2, 2);
plot(step, predict_s, '-o', step, correct_s, '-s', ...
    step, predict_s + correct_s, '-^', 'LineWidth', 1.3);
grid on;
xlabel('Step');
ylabel('Seconds');
title('Output V Time');
legend({'Predict', 'Correct', 'Total'}, 'Location', 'best');

subplot(2, 2, 3);
plot(step, table_vector(step_table, 'predictOutputVIter'), '-o', ...
    step, table_vector(step_table, 'correctOutputVIter'), '-s', ...
    'LineWidth', 1.3);
grid on;
xlabel('Step');
ylabel('Iterations');
title('Output V Iterations');
legend({'Predict', 'Correct'}, 'Location', 'best');

subplot(2, 2, 4);
plot(step, table_vector(step_table, 'thermalOutputT_s'), '-o', ...
    step, table_vector(step_table, 'airSolverMaxIter'), '-s', ...
    step, table_vector(step_table, 'hydSolverMaxIter'), '-^', ...
    'LineWidth', 1.3);
grid on;
xlabel('Step');
title('Output T Time and Solver Iterations');
legend({'Output T (s)', 'Air iter', 'Hyd iter'}, 'Location', 'best');

sgtitle(sprintf('Timing: total Output V %.3f s', ...
    summary_field(summary, 'total_output_v_s', NaN)));
saveas(fig, output_path);
close(fig);
end

function save_step_timing_breakdown_plot(hist, step_table, output_path)
fig = figure('Visible', 'off', 'Color', 'w');
step = table_vector(step_table, 'step');
[timing_data, percent_data, labels, total_s] = step_timing_breakdown( ...
    hist, step_table, numel(step));

subplot(2, 1, 1);
bar(step, timing_data, 'stacked');
hold on;
plot(step, total_s, 'k-o', 'LineWidth', 1.2, 'MarkerSize', 4);
hold off;
grid on;
xlabel('Step');
ylabel('Seconds');
title('Per-Step Timing Breakdown');
legend([labels, {'Total'}], 'Location', 'eastoutside');

subplot(2, 1, 2);
bar(step, percent_data, 'stacked');
grid on;
xlabel('Step');
ylabel('Percent of step total');
ylim([0 100]);
title('Per-Step Timing Share');
legend(labels, 'Location', 'eastoutside');

sgtitle('Zero Fixed-Point Step Timing Distribution');
saveas(fig, output_path);
close(fig);
end

function save_voltage_temperature_profiles(hist, output_path)
fig = figure('Visible', 'off', 'Color', 'w');
V_hist = matrix_field(hist, 'V');
T_hist = matrix_field(hist, 'T_mea') - 273.15;
rows = profile_rows(size(V_hist, 1));
cell_id = 1:size(V_hist, 2);
labels = profile_labels(rows);

subplot(2, 1, 1);
plot(cell_id, V_hist(rows, :).', 'LineWidth', 1.3);
grid on;
xlabel('Cell index');
ylabel('Voltage (V)');
title('Voltage Profiles');
legend(labels, 'Location', 'best');

subplot(2, 1, 2);
plot(cell_id, T_hist(rows, :).', 'LineWidth', 1.3);
grid on;
xlabel('Cell index');
ylabel('MEA temperature (degC)');
title('Temperature Profiles');
legend(labels, 'Location', 'best');

sgtitle('Zero Fixed-Point Cell Profiles');
saveas(fig, output_path);
close(fig);
end

function save_voltage_temperature_heatmap(hist, output_path)
fig = figure('Visible', 'off', 'Color', 'w');
V_hist = matrix_field(hist, 'V');
T_hist = matrix_field(hist, 'T_mea') - 273.15;
time_s = vector_field(hist, 't', size(V_hist, 1));
cell_id = 1:size(V_hist, 2);

subplot(2, 1, 1);
imagesc(cell_id, time_s, V_hist);
set(gca, 'YDir', 'normal');
colorbar;
xlabel('Cell index');
ylabel('Time (s)');
title('Voltage Heatmap (V)');

subplot(2, 1, 2);
imagesc(cell_id, time_s, T_hist);
set(gca, 'YDir', 'normal');
colorbar;
xlabel('Cell index');
ylabel('Time (s)');
title('MEA Temperature Heatmap (degC)');

sgtitle('Zero Fixed-Point Heatmaps');
saveas(fig, output_path);
close(fig);
end

function save_flow_pressure_profiles(hist, state, output_path)
fig = figure('Visible', 'off', 'Color', 'w');
air = struct_field(hist, 'air');
hyd = struct_field(hist, 'hyd');
rows = profile_rows(size(matrix_field(air, 'P_cell'), 1));
labels = profile_labels(rows);

plot_profile_subplot(2, 3, 1, matrix_field(air, 'P_cell') / 101325, rows, ...
    'Air P cell', 'Pressure (atm)', labels);
plot_profile_subplot(2, 3, 2, matrix_field(air, 'Q_entry'), rows, ...
    'Air Q entry', 'Mass flow (kg/s)', labels);
plot_profile_subplot(2, 3, 3, matrix_field(air, 'Q_exit'), rows, ...
    'Air Q exit', 'Mass flow (kg/s)', labels);
plot_profile_subplot(2, 3, 4, matrix_field(hyd, 'P_cell') / 101325, rows, ...
    'Hyd P cell', 'Pressure (atm)', labels);
plot_profile_subplot(2, 3, 5, matrix_field(hyd, 'Q_entry'), rows, ...
    'Hyd Q entry', 'Mass flow (kg/s)', labels);
plot_profile_subplot(2, 3, 6, matrix_field(hyd, 'Q_exit'), rows, ...
    'Hyd Q exit', 'Mass flow (kg/s)', labels);

sgtitle(sprintf('Flow and Pressure Profiles, final hyd min stoich %.4g', ...
    final_hyd_stoich(state)));
saveas(fig, output_path);
close(fig);
end

function save_stoich_residual_solver_plot(step_table, output_path)
fig = figure('Visible', 'off', 'Color', 'w');
step = table_vector(step_table, 'step');

subplot(3, 2, 1);
plot(step, table_vector(step_table, 'minStoichAir'), '-o', ...
    step, table_vector(step_table, 'minStoichHyd'), '-s', ...
    'LineWidth', 1.3);
grid on;
xlabel('Step');
ylabel('Minimum stoich');
title('Stoichiometry');
legend({'Air', 'Hyd'}, 'Location', 'best');

subplot(3, 2, 2);
semilogy(step, table_vector(step_table, 'airMassResidual'), '-o', ...
    step, table_vector(step_table, 'hydMassResidual'), '-s', ...
    'LineWidth', 1.3);
grid on;
xlabel('Step');
ylabel('kg/s');
title('Cell Mass Residual');
legend({'Air', 'Hyd'}, 'Location', 'best');

subplot(3, 2, 3);
semilogy(step, table_vector(step_table, 'airContinuityResidual'), '-o', ...
    step, table_vector(step_table, 'hydContinuityResidual'), '-s', ...
    'LineWidth', 1.3);
grid on;
xlabel('Step');
ylabel('kg/s');
title('Network Continuity Residual');
legend({'Air', 'Hyd'}, 'Location', 'best');

subplot(3, 2, 4);
semilogy(step, table_vector(step_table, 'airEdgeResidual'), '-o', ...
    step, table_vector(step_table, 'hydEdgeResidual'), '-s', ...
    'LineWidth', 1.3);
grid on;
xlabel('Step');
ylabel('Pa');
title('Network Edge Residual');
legend({'Air', 'Hyd'}, 'Location', 'best');

subplot(3, 2, 5);
plot(step, table_vector(step_table, 'airSolverMaxIter'), '-o', ...
    step, table_vector(step_table, 'hydSolverMaxIter'), '-s', ...
    'LineWidth', 1.3);
grid on;
xlabel('Step');
ylabel('Iterations');
title('Flow Solver Max Iterations');
legend({'Air', 'Hyd'}, 'Location', 'best');

subplot(3, 2, 6);
plot(step, table_vector(step_table, 'predictCacheReused'), '-o', ...
    step, table_vector(step_table, 'correctCacheReused'), '-s', ...
    'LineWidth', 1.3);
grid on;
xlabel('Step');
ylabel('Cache reused flag');
title('Output V Cache Reuse');
legend({'Predict', 'Correct'}, 'Location', 'best');

sgtitle('Stoichiometry, Residual, and Solver Diagnostics');
saveas(fig, output_path);
close(fig);
end

function plot_profile_subplot(n_rows, n_cols, idx, data, rows, chart_title, y_label, labels)
subplot(n_rows, n_cols, idx);
if isempty(data)
    text(0.5, 0.5, 'No data', 'HorizontalAlignment', 'center');
    axis off;
    title(chart_title);
    return;
end
cell_id = 1:size(data, 2);
plot(cell_id, data(rows, :).', 'LineWidth', 1.2);
grid on;
xlabel('Cell index');
ylabel(y_label);
title(chart_title);
legend(labels, 'Location', 'best');
end

function values = table_vector(step_table, field_name)
if istable(step_table) && ismember(field_name, step_table.Properties.VariableNames)
    values = step_table.(field_name);
else
    values = NaN(height(step_table), 1);
end
values = values(:);
end

function [timing_data, percent_data, labels, total_s] = step_timing_breakdown( ...
    hist, step_table, n_steps)
labels = {'Air solve', 'Hyd solve', 'Coolant solve', 'Output T', ...
    'Output V predict', 'Output V correct', 'Other'};
timing_data = zeros(n_steps, numel(labels));

for k = 1:n_steps
    step_timing = timing_step(hist, k);
    timing_data(k, 1) = timing_value(step_timing, 'air_solve');
    timing_data(k, 2) = timing_value(step_timing, 'hyd_solve');
    timing_data(k, 3) = timing_value(step_timing, 'coolant_solve');
    timing_data(k, 4) = timing_value(step_timing, 'thermal_output_t');
    timing_data(k, 5) = timing_value(step_timing, 'output_v_predict');
    timing_data(k, 6) = timing_value(step_timing, 'output_v_correct');
end

total_s = table_vector(step_table, 'stepTotal_s');
if numel(total_s) ~= n_steps || all(isnan(total_s))
    total_s = zeros(n_steps, 1);
    for k = 1:n_steps
        total_s(k) = timing_value(timing_step(hist, k), 'total');
    end
end

timing_data(~isfinite(timing_data)) = 0;
total_s(~isfinite(total_s)) = 0;
known_s = sum(timing_data(:, 1:6), 2);
timing_data(:, 7) = max(total_s - known_s, 0);

percent_data = zeros(size(timing_data));
for k = 1:n_steps
    if total_s(k) > 0
        percent_data(k, :) = timing_data(k, :) / total_s(k) * 100;
    end
end
end

function step_timing = timing_step(hist, step_index)
step_timing = struct();
if isstruct(hist) && isfield(hist, 'timing_step') ...
        && numel(hist.timing_step) >= step_index
    step_timing = hist.timing_step{step_index};
end
end

function value = timing_value(step_timing, field_name)
value = NaN;
if isstruct(step_timing) && isfield(step_timing, field_name)
    value = step_timing.(field_name);
end
end

function value = summary_field(summary, field_name, default_value)
value = default_value;
if isstruct(summary) && isfield(summary, field_name)
    value = summary.(field_name);
end
end

function value = struct_field(s, field_name)
if isstruct(s) && isfield(s, field_name)
    value = s.(field_name);
else
    value = struct();
end
end

function data = matrix_field(s, field_name)
if isstruct(s) && isfield(s, field_name)
    data = s.(field_name);
else
    data = [];
end
end

function values = vector_field(s, field_name, expected_len)
if isstruct(s) && isfield(s, field_name)
    values = s.(field_name)(:);
else
    values = (0:expected_len - 1).';
end
end

function rows = profile_rows(n_rows)
if n_rows <= 0
    rows = [];
    return;
end
candidates = [1, min(2, n_rows), min(6, n_rows), min(11, n_rows), n_rows];
rows = [];
for i = 1:numel(candidates)
    if ~ismember(candidates(i), rows)
        rows(end + 1) = candidates(i); %#ok<AGROW>
    end
end
end

function labels = profile_labels(rows)
labels = cell(numel(rows), 1);
for i = 1:numel(rows)
    if rows(i) == 1
        labels{i} = 't=0';
    else
        labels{i} = sprintf('step %d', rows(i) - 1);
    end
end
end

function value = final_hyd_stoich(state)
value = NaN;
if isstruct(state) && isfield(state, 'mapping') ...
        && isfield(state.mapping, 'hyd') ...
        && isfield(state.mapping.hyd, 'Stoich')
    value = min(state.mapping.hyd.Stoich);
end
end
