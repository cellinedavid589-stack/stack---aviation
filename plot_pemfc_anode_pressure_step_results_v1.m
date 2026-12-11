function plot_paths = plot_pemfc_anode_pressure_step_results_v1(mat_path, output_dir)
%PLOT_PEMFC_ANODE_PRESSURE_STEP_RESULTS_V1 Plot anode pressure-step results.

if nargin < 1 || isempty(mat_path)
    error('plot_pemfc_anode_pressure_step_results_v1:MissingInput', ...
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
        error('plot_pemfc_anode_pressure_step_results_v1:MissingData', ...
            'MAT file is missing required variable: %s', required_names{i});
    end
end

summary = data.summary;
step_table = data.step_table;
hist = data.hist;
state = data.state;

plot_paths = struct();
plot_paths.timeseries = fullfile(output_dir, ...
    'anode_pressure_step_timeseries.png');
plot_paths.profiles = fullfile(output_dir, ...
    'anode_pressure_step_profiles.png');
plot_paths.heatmaps = fullfile(output_dir, ...
    'anode_pressure_step_heatmaps.png');
plot_paths.solver_timing = fullfile(output_dir, ...
    'anode_pressure_step_solver_timing.png');

save_timeseries_plot(step_table, summary, plot_paths.timeseries);
save_profiles_plot(hist, summary, plot_paths.profiles);
save_heatmaps_plot(hist, summary, plot_paths.heatmaps);
save_solver_timing_plot(step_table, state, plot_paths.solver_timing);
end

function save_timeseries_plot(step_table, summary, output_path)
fig = figure('Visible', 'off', 'Color', 'w');
t = table_vector(step_table, 't_s');
t_step = summary_field(summary, 't_step', NaN);

subplot(2, 2, 1);
plot(t, table_vector(step_table, 'P_anode_in_atm'), 'k-', ...
    t, table_vector(step_table, 'hydPMean') / 101325, 'b-', ...
    t, table_vector(step_table, 'hydPMin') / 101325, 'b--', ...
    t, table_vector(step_table, 'hydPMax') / 101325, 'b--', ...
    'LineWidth', 1.3);
grid on;
xlabel('Time (s)');
ylabel('Pressure (atm)');
title('Anode Inlet and Hyd Cell Pressure');
legend({'P anode in', 'Hyd mean', 'Hyd min', 'Hyd max'}, ...
    'Location', 'best');
add_step_marker(t_step);

subplot(2, 2, 2);
plot(t, table_vector(step_table, 'hydQEntryMean'), 'b-', ...
    t, table_vector(step_table, 'hydQEntryMin'), 'b--', ...
    t, table_vector(step_table, 'hydQEntryMax'), 'b--', ...
    t, table_vector(step_table, 'hydQExitMean'), 'r-', ...
    'LineWidth', 1.3);
grid on;
xlabel('Time (s)');
ylabel('Mass flow (kg/s)');
title('Hyd Channel Flow Envelope');
legend({'Q entry mean', 'Q entry min', 'Q entry max', 'Q exit mean'}, ...
    'Location', 'best');
add_step_marker(t_step);

subplot(2, 2, 3);
plot(t, table_vector(step_table, 'minStoichAir'), 'b-', ...
    t, table_vector(step_table, 'minStoichHyd'), 'r-', ...
    'LineWidth', 1.3);
grid on;
xlabel('Time (s)');
ylabel('Minimum stoich');
title('Stoichiometry Margin');
legend({'Air', 'Hyd'}, 'Location', 'best');
add_step_marker(t_step);

subplot(2, 2, 4);
yyaxis left;
plot(t, table_vector(step_table, 'V_mean'), 'b-', ...
    t, table_vector(step_table, 'V_min'), 'b--', ...
    t, table_vector(step_table, 'V_max'), 'b--', 'LineWidth', 1.3);
ylabel('Voltage (V)');
yyaxis right;
plot(t, table_vector(step_table, 'T_mean_C'), 'r-', ...
    t, table_vector(step_table, 'T_max_C'), 'r--', 'LineWidth', 1.3);
ylabel('Temperature (degC)');
grid on;
xlabel('Time (s)');
title('Voltage and Temperature Response');
legend({'V mean', 'V min', 'V max', 'T mean', 'T max'}, ...
    'Location', 'best');
add_step_marker(t_step);

sgtitle(sprintf('Anode Pressure Step: %.3g%% at %.4g s', ...
    100 * summary_field(summary, 'step_ratio', NaN), t_step));
saveas(fig, output_path);
close(fig);
end

function save_profiles_plot(hist, summary, output_path)
fig = figure('Visible', 'off', 'Color', 'w');
rows = profile_rows(hist, summary);
labels = profile_labels(hist, rows);
hyd = struct_field(hist, 'hyd');

plot_profile_subplot(2, 3, 1, matrix_field(hyd, 'P_cell') / 101325, rows, ...
    'Hyd P cell', 'Pressure (atm)', labels);
plot_profile_subplot(2, 3, 2, matrix_field(hyd, 'Q_entry'), rows, ...
    'Hyd Q entry', 'Mass flow (kg/s)', labels);
plot_profile_subplot(2, 3, 3, matrix_field(hyd, 'Q_exit'), rows, ...
    'Hyd Q exit', 'Mass flow (kg/s)', labels);
plot_profile_subplot(2, 3, 4, matrix_field(hist, 'V'), rows, ...
    'Cell voltage', 'Voltage (V)', labels);
plot_profile_subplot(2, 3, 5, matrix_field(hist, 'T_mea') - 273.15, rows, ...
    'MEA temperature', 'Temperature (degC)', labels);

subplot(2, 3, 6);
hyd_q_entry = matrix_field(hyd, 'Q_entry');
if isempty(hyd_q_entry)
    text(0.5, 0.5, 'No data', 'HorizontalAlignment', 'center');
    axis off;
else
    pre_row = min(summary_field(summary, 'n_pre_steps', 1) + 1, ...
        size(hyd_q_entry, 1));
    cell_id = 1:size(hyd_q_entry, 2);
    plot(cell_id, (hyd_q_entry(rows, :) - hyd_q_entry(pre_row, :)).', ...
        'LineWidth', 1.2);
    grid on;
    xlabel('Cell index');
    ylabel('Delta Q entry (kg/s)');
    title('Hyd Q Entry Change from Pre-Step');
    legend(labels, 'Location', 'best');
end

sgtitle('Anode Pressure Step Cell Profiles');
saveas(fig, output_path);
close(fig);
end

function save_heatmaps_plot(hist, summary, output_path)
fig = figure('Visible', 'off', 'Color', 'w');
hyd = struct_field(hist, 'hyd');
time_s = vector_field(hist, 't', size(matrix_field(hist, 'V'), 1));
cell_id = 1:size(matrix_field(hist, 'V'), 2);
t_step = summary_field(summary, 't_step', NaN);

subplot(2, 2, 1);
plot_heatmap(cell_id, time_s, matrix_field(hyd, 'P_cell') / 101325, ...
    'Hyd P cell (atm)', t_step);

subplot(2, 2, 2);
plot_heatmap(cell_id, time_s, matrix_field(hyd, 'Q_entry'), ...
    'Hyd Q entry (kg/s)', t_step);

subplot(2, 2, 3);
plot_heatmap(cell_id, time_s, matrix_field(hist, 'V'), ...
    'Voltage (V)', t_step);

subplot(2, 2, 4);
plot_heatmap(cell_id, time_s, matrix_field(hist, 'T_mea') - 273.15, ...
    'MEA temperature (degC)', t_step);

sgtitle('Anode Pressure Step Time-Cell Heatmaps');
saveas(fig, output_path);
close(fig);
end

function save_solver_timing_plot(step_table, state, output_path)
fig = figure('Visible', 'off', 'Color', 'w');
t = table_vector(step_table, 't_s');
t_step = step_time_for_marker(step_table);

subplot(2, 2, 1);
plot(t, table_vector(step_table, 'airSolverMaxIter'), 'b-', ...
    t, table_vector(step_table, 'hydSolverMaxIter'), 'r-', ...
    'LineWidth', 1.3);
hold on;
hyd_limit = option_number(state, {'options', 'hyd_solver', 'max_iter'}, NaN);
if isfinite(hyd_limit)
    plot(t, ones(size(t)) * hyd_limit, 'r--', 'LineWidth', 1.0);
end
hold off;
grid on;
xlabel('Time (s)');
ylabel('Iterations');
title('Flow Solver Iterations');
legend({'Air', 'Hyd', 'Hyd max'}, 'Location', 'best');
add_step_marker(t_step);

subplot(2, 2, 2);
semilogy(t, max(table_vector(step_table, 'hydContinuityResidual'), eps), ...
    'r-', t, max(table_vector(step_table, 'hydEdgeResidual'), eps), ...
    'm-', t, max(table_vector(step_table, 'airContinuityResidual'), eps), ...
    'b--', t, max(table_vector(step_table, 'airEdgeResidual'), eps), ...
    'c--', 'LineWidth', 1.3);
grid on;
xlabel('Time (s)');
ylabel('Residual');
title('Network Residuals');
legend({'Hyd mass', 'Hyd edge', 'Air mass', 'Air edge'}, 'Location', 'best');
add_step_marker(t_step);

subplot(2, 2, 3);
plot(t, table_vector(step_table, 'stepTotal_s'), 'k-', ...
    t, table_vector(step_table, 'outputVPredict_s') ...
    + table_vector(step_table, 'outputVCorrect_s'), 'b-', ...
    t, table_vector(step_table, 'thermalOutputT_s'), 'r-', ...
    'LineWidth', 1.3);
grid on;
xlabel('Time (s)');
ylabel('Seconds');
title('Step Timing');
legend({'Total', 'Output V total', 'Output T'}, 'Location', 'best');
add_step_marker(t_step);

subplot(2, 2, 4);
plot(t, table_vector(step_table, 'predictOutputVIter'), 'b-', ...
    t, table_vector(step_table, 'correctOutputVIter'), 'r-', ...
    'LineWidth', 1.3);
grid on;
xlabel('Time (s)');
ylabel('Iterations');
title('Output V Iterations');
legend({'Predict', 'Correct'}, 'Location', 'best');
add_step_marker(t_step);

sgtitle('Anode Pressure Step Solver and Timing Diagnostics');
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

function plot_heatmap(cell_id, time_s, values, chart_title, t_step)
if isempty(values)
    text(0.5, 0.5, 'No data', 'HorizontalAlignment', 'center');
    axis off;
    title(chart_title);
    return;
end
imagesc(time_s, cell_id, values.');
set(gca, 'YDir', 'normal');
colorbar;
xlabel('Time (s)');
ylabel('Cell index');
title(chart_title);
add_step_marker(t_step);
end

function add_step_marker(t_step)
if ~isfinite(t_step)
    return;
end
yl = ylim;
line([t_step t_step], yl, 'Color', [0.2 0.2 0.2], ...
    'LineStyle', '--', 'LineWidth', 1.0, 'HandleVisibility', 'off');
ylim(yl);
end

function values = table_vector(step_table, field_name)
if istable(step_table) && ismember(field_name, step_table.Properties.VariableNames)
    values = step_table.(field_name);
else
    values = NaN(height(step_table), 1);
end
values = values(:);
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

function rows = profile_rows(hist, summary)
n_rows = numel(hist.t);
candidate_steps = [0, summary_field(summary, 'n_pre_steps', 20) - 1, ...
    summary_field(summary, 'n_pre_steps', 20), ...
    summary_field(summary, 'n_pre_steps', 20) + 1, ...
    summary_field(summary, 'n_pre_steps', 20) + 5, ...
    summary_field(summary, 'n_pre_steps', 20) + 10, ...
    n_rows - 1];
rows = [];
for i = 1:numel(candidate_steps)
    row = min(max(round(candidate_steps(i)) + 1, 1), n_rows);
    if ~ismember(row, rows)
        rows(end + 1) = row; %#ok<AGROW>
    end
end
end

function labels = profile_labels(hist, rows)
labels = cell(numel(rows), 1);
for i = 1:numel(rows)
    step = rows(i) - 1;
    labels{i} = sprintf('step %d, t=%.4g s', step, hist.t(rows(i)));
end
end

function value = option_number(s, path, default_value)
value = default_value;
cursor = s;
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

function t_step = step_time_for_marker(step_table)
t_step = NaN;
if ~istable(step_table) || ~ismember('P_anode_in', step_table.Properties.VariableNames)
    return;
end
P = step_table.P_anode_in(:);
idx = find(abs(P - P(1)) > max(abs(P(1)) * 1e-12, eps), 1, 'first');
if ~isempty(idx) && ismember('t_s', step_table.Properties.VariableNames)
    t_step = step_table.t_s(idx);
end
end
