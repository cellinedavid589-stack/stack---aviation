%% test_pemfc_transient_coupling_v1.m
% Formal validation tests for the coupled transient PEMFC driver.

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
t_end = 2e-3;
run_legacy_voltage_check = strcmp(getenv('RUN_LEGACY_OUTPUT_V_CHECK'), '1');

base_options.enable_electrochem = true;
base_options.gas_boundary_mode = 'pressure_pressure';
base_options.enable_post_output = false;
base_options.enable_compressor = false;
base_options.save_full_state = false;
base_options.thermal_model = 'steady_output_t';
base_options.output_v_mode = 'cached_fast';
base_options.verbose_timing = true;
base_options.air_solver.max_iter = 80;
base_options.air_solver.tol_P = 1e-5;
base_options.air_solver.tol_Q = 1e-10;
base_options.air_solver.relaxation = 0.75;
base_options.air_solver.verbose = false;
base_options.hyd_solver.max_iter = 80;
base_options.hyd_solver.tol_P = 1e-2;
base_options.hyd_solver.tol_Q = 1e-9;
base_options.hyd_solver.relaxation = 1.0;
base_options.hyd_solver.verbose = false;

if run_legacy_voltage_check
    run_legacy_voltage_baseline(I0, P_cathode, P_anode, Q_coolant, ...
        RH_cathode, RH_anode, Stoich_air_in, Stoich_hyd_in, dt, base_options);
else
    fprintf('\nLegacy Output_V baseline skipped. Set run_legacy_voltage_check=true for the full compatibility check.\n');
end

[seed_state, seed_hist, seed_output_v_cache] = initialize_validation_seed( ...
    I0, P_cathode, P_anode, Q_coolant, RH_cathode, RH_anode, ...
    Stoich_air_in, Stoich_hyd_in, dt, base_options);

test_cases = build_validation_cases(I0, P_cathode, P_anode, dt);
timing_summary = repmat(empty_timing_summary(), numel(test_cases), 1);

for test_id = 1:numel(test_cases)
    test_case = test_cases(test_id);

    fprintf('\n=== Test %d: %s ===\n', test_case.id, test_case.name);
    fprintf('time steps = %d, t_end = %.6g s, dt = %.6g s\n', ...
        round(t_end / dt), t_end, dt);

    [state, hist] = run_validation_case_from_seed( ...
        seed_state, seed_hist, seed_output_v_cache, test_case, t_end, dt);
    metrics = state.metrics;
    CV_V = metrics.CV_V;
    T_max = metrics.T_max;
    Outpower_net = metrics.Outpower_net;
    Lamda_min = metrics.Lamda_min;
    S_max = metrics.S_max;
    Q_cathode_in = metrics.Q_cathode_in;
    eff_ac = metrics.eff_ac;

    print_validation_outputs(CV_V, T_max, Outpower_net, Lamda_min, S_max, ...
        Q_cathode_in, eff_ac, state);
    assert_validation_result(hist, state, Q_cathode_in, round(t_end / dt));

    timing_summary(test_id) = summarize_timing(test_case, hist);
    print_timing_summary(timing_summary(test_id));
end

print_timing_tables(timing_summary);
plot_timing_summary(timing_summary, fullfile(fileparts(this_dir), 'transient_results', 'timing'));

fprintf('\nTransient coupling validation tests finished.\n');

function [seed_state, seed_hist, seed_output_v_cache] = initialize_validation_seed(I0, P_cathode, P_anode, Q_coolant, RH_cathode, RH_anode, Stoich_air_in, Stoich_hyd_in, dt, base_options)
global Output_V_cache
inputs = make_validation_inputs(I0, P_cathode, P_anode, Q_coolant, ...
    RH_cathode, RH_anode, Stoich_air_in, Stoich_hyd_in, dt, base_options);
[seed_state, seed_hist] = initialize_pemfc_transient_v1(inputs, base_options);
seed_output_v_cache = Output_V_cache;
end

function [state, hist] = run_validation_case_from_seed(seed_state, seed_hist, seed_output_v_cache, test_case, t_end, dt)
global Output_V_cache Output_V_timing
state = seed_state;
hist = seed_hist;
state.inputs.i_current_fn = make_fn(test_case.I_input);

option_names = fieldnames(test_case.options);
for i = 1:numel(option_names)
    option_name = option_names{i};
    state.inputs.(option_name) = test_case.options.(option_name);
end

Output_V_cache = seed_output_v_cache;
Output_V_timing = [];

n_steps = round(t_end / dt);
for k = 1:n_steps
    [state, metrics] = step_pemfc_transient_v1(state);
    hist = append_validation_history(hist, state, metrics, k + 1);
end
end

function inputs = make_validation_inputs(I_input, P_cathode, P_anode, Q_coolant, RH_cathode, RH_anode, Stoich_air_in, Stoich_hyd_in, dt, options)
inputs.i_current_fn = make_fn(I_input);
inputs.P_cathode_in_fn = make_fn(P_cathode);
inputs.P_anode_in_fn = make_fn(P_anode);
inputs.Q_coolant_in_fn = make_fn(Q_coolant);
inputs.RH_cathode_fn = make_fn(RH_cathode);
inputs.RH_anode_fn = make_fn(RH_anode);
inputs.Stoich_air_in = Stoich_air_in;
inputs.Stoich_hyd_in = Stoich_hyd_in;
inputs.T_air_in = option_value(options, 'T_air_in', 75 + 273.15);
inputs.T_hyd_in = option_value(options, 'T_hyd_in', 75 + 273.15);
inputs.T_coolant_in = option_value(options, 'T_coolant_in', 75 + 273.15);
inputs.t_end = dt;
inputs.dt_global = dt;
end

function fn = make_fn(value)
if isa(value, 'function_handle')
    fn = value;
else
    fn = @(t) value;
end
end

function value = option_value(options, field_name, default_value)
if isfield(options, field_name) && ~isempty(options.(field_name))
    value = options.(field_name);
else
    value = default_value;
end
end

function hist = append_validation_history(hist, state, metrics, row)
hist.t(row, 1) = state.t;
hist.V(row, :) = state.elec.V(:).';
hist.T_mea(row, :) = state.thermal.T_mea(:).';
hist.T_cell(row, 1) = state.thermal.T_cell;
if ~isfield(hist, 'metrics') || isempty(hist.metrics)
    hist.metrics = repmat(metrics, row, 1);
else
    hist.metrics(row) = metrics;
end
if state.options.save_full_state
    hist.air.P_nodes(row, :) = state.air.P_nodes(:).';
    hist.air.Q_edges(row, :) = state.air.Q_edges(:).';
    hist.hyd.P_nodes(row, :) = state.hyd.P_nodes(:).';
    hist.hyd.Q_edges(row, :) = state.hyd.Q_edges(:).';
end
hist.air.P_cell(row, :) = state.mapping.air.P_cell(:).';
hist.air.Q_entry(row, :) = state.mapping.air.Q_entry(:).';
hist.air.Q_exit(row, :) = state.mapping.air.Q_exit(:).';
hist.hyd.P_cell(row, :) = state.mapping.hyd.P_cell(:).';
hist.hyd.Q_entry(row, :) = state.mapping.hyd.Q_entry(:).';
hist.hyd.Q_exit(row, :) = state.mapping.hyd.Q_exit(:).';
hist.coolant.m_cell(row, :) = state.coolant.m_cell(:).';
hist.solver(row).air = state.solver.air;
hist.solver(row).hyd = state.solver.hyd;
if isfield(state, 'timing') && isfield(state.timing, 'last_step')
    hist.timing_step{row - 1, 1} = state.timing.last_step;
end
end

function run_legacy_voltage_baseline(I0, P_cathode, P_anode, Q_coolant, RH_cathode, RH_anode, Stoich_air_in, Stoich_hyd_in, dt, base_options)
legacy_options = base_options;
legacy_options.output_v_mode = 'legacy';
legacy_options.thermal_model = 'fixed';
legacy_options.verbose_timing = false;
legacy_options.verbose_output_v_timing = false;

fast_options = legacy_options;
fast_options.output_v_mode = 'cached_fast';
fast_options.verbose_timing = true;
fast_options.verbose_output_v_timing = true;

fprintf('\n=== Legacy Output_V baseline ===\n');
[~, ~, ~, ~, ~, ~, ~, legacy_state] = Pemfc_process_transient_v1( ...
    I0, P_cathode, P_anode, Q_coolant, RH_cathode, RH_anode, ...
    Stoich_air_in, Stoich_hyd_in, 0, dt, legacy_options);

fprintf('\n=== cached_fast Output_V baseline ===\n');
[~, ~, ~, ~, ~, ~, ~, fast_state, fast_hist] = Pemfc_process_transient_v1( ...
    I0, P_cathode, P_anode, Q_coolant, RH_cathode, RH_anode, ...
    Stoich_air_in, Stoich_hyd_in, dt, dt, fast_options);

initial_error = abs(fast_hist.V(1,:).' - legacy_state.elec.V(:));
warm_error = abs(fast_state.elec.V(:) - legacy_state.elec.V(:));
assert(max(initial_error) < 1e-10);
assert(max(warm_error) < 1e-4);
assert(mean(warm_error) < 1e-5);

warm_detail = fast_hist.timing_step{1}.output_v_detail;
assert(warm_detail.cache_reused == 1);
fprintf('legacy/cached_fast baseline max warm error = %.3e V, mean = %.3e V, warm iterations = %d\n', ...
    max(warm_error), mean(warm_error), warm_detail.iterations);
end

function test_cases = build_validation_cases(I0, P_cathode, P_anode, dt)
test_cases = repmat(struct( ...
    'id', [], ...
    'name', '', ...
    'I_input', I0, ...
    'options', struct()), 4, 1);

test_cases(1).id = 1;
test_cases(1).name = 'Zero-disturbance validation';
test_cases(1).I_input = I0;

test_cases(2).id = 2;
test_cases(2).name = 'Current-step validation';
test_cases(2).I_input = @(t) I0 + 1000 * (t >= dt);

test_cases(3).id = 3;
test_cases(3).name = 'Cathode inlet pressure-step validation';
test_cases(3).I_input = I0;
test_cases(3).options.P_cathode_in_fn = @(t) P_cathode + 0.01 * 101325 * (t >= dt);

test_cases(4).id = 4;
test_cases(4).name = 'Anode inlet pressure-step validation';
test_cases(4).I_input = I0;
test_cases(4).options.P_anode_in_fn = @(t) P_anode + 0.01 * 101325 * (t >= dt);
end

function print_validation_outputs(CV_V, T_max, Outpower_net, Lamda_min, S_max, Q_cathode_in, eff_ac, state)
fprintf('CV_V              = %.6g %%\n', CV_V);
fprintf('T_max             = %.6g degC\n', T_max);
fprintf('Outpower_net      = %.6g W\n', Outpower_net);
fprintf('Lamda_min         = %.6g\n', Lamda_min);
fprintf('S_max             = %.6g\n', S_max);
fprintf('Q_cathode_in      = %.6e kg/s\n', Q_cathode_in);
fprintf('eff_ac            = %.6g\n', eff_ac);
fprintf('min Stoich air/hyd = %.6g / %.6g\n', ...
    state.metrics.min_Stoich_air, state.metrics.min_Stoich_hyd);
fprintf('air/hyd mass residual = %.3e / %.3e kg/s\n', ...
    state.metrics.air_mass_residual, state.metrics.hyd_mass_residual);
end

function assert_validation_result(hist, state, Q_cathode_in, expected_steps)
assert(numel(hist.t) == expected_steps + 1);
assert(all(isfinite(hist.V(:))));
assert(all(isfinite(hist.T_mea(:))));
assert(all(isfinite(state.mapping.air.P_cell)));
assert(all(isfinite(state.mapping.hyd.P_cell)));
assert(all(state.mapping.air.Stoich > 0));
assert(all(state.mapping.hyd.Stoich > 0));
assert(abs(Q_cathode_in - 2 * state.mapping.air.Q_inlet(1)) < 1e-12);
end

function summary = empty_timing_summary()
summary.test_id = NaN;
summary.name = '';
summary.n_steps = NaN;
summary.init = struct();
summary.step_mean = struct();
summary.step_total = [];
end

function summary = summarize_timing(test_case, hist)
summary = empty_timing_summary();
summary.test_id = test_case.id;
summary.name = test_case.name;
summary.n_steps = numel(hist.t) - 1;

init = hist.timing_init;
summary.init.air_init = timing_value(init, 'air_init');
summary.init.hyd_init = timing_value(init, 'hyd_init');
summary.init.coolant_init = timing_value(init, 'coolant_init');
summary.init.initial_output_v = timing_value(init, 'initial_output_v');
summary.init.total = timing_value(init, 'total');
summary.init.other = max(summary.init.total ...
    - summary.init.air_init ...
    - summary.init.hyd_init ...
    - summary.init.coolant_init ...
    - summary.init.initial_output_v, 0);

summary.step_mean.air_solve = mean_timing(hist, 'air_solve');
summary.step_mean.hyd_solve = mean_timing(hist, 'hyd_solve');
summary.step_mean.coolant_solve = mean_timing(hist, 'coolant_solve');
summary.step_mean.thermal_output_t = mean_timing(hist, 'thermal_output_t');
summary.step_mean.output_v = mean_timing(hist, 'output_v') ...
    + mean_timing(hist, 'output_v_predict') ...
    + mean_timing(hist, 'output_v_correct');
summary.step_mean.total = mean_timing(hist, 'total');
summary.step_mean.other = max(summary.step_mean.total ...
    - summary.step_mean.air_solve ...
    - summary.step_mean.hyd_solve ...
    - summary.step_mean.coolant_solve ...
    - summary.step_mean.thermal_output_t ...
    - summary.step_mean.output_v, 0);
summary.step_total = vector_timing(hist, 'total');
end

function value = timing_value(timing, field_name)
if isstruct(timing) && isfield(timing, field_name)
    value = timing.(field_name);
else
    value = 0;
end
end

function value = mean_timing(hist, field_name)
values = vector_timing(hist, field_name);
if isempty(values)
    value = 0;
else
    value = mean(values);
end
end

function values = vector_timing(hist, field_name)
if ~isfield(hist, 'timing_step') || isempty(hist.timing_step)
    values = [];
    return;
end

n_steps = numel(hist.timing_step);
values = zeros(n_steps, 1);
for k = 1:n_steps
    step_timing = hist.timing_step{k};
    values(k) = timing_value(step_timing, field_name);
end
end

function print_timing_summary(summary)
fprintf('init total        = %.4f s\n', summary.init.total);
fprintf('mean step total   = %.4f s/step\n', summary.step_mean.total);
fprintf('mean Output_V     = %.4f s/step\n', summary.step_mean.output_v);
fprintf('mean air/hyd flow = %.4f / %.4f s/step\n', ...
    summary.step_mean.air_solve, summary.step_mean.hyd_solve);
end

function print_timing_tables(timing_summary)
test_names = {timing_summary.name}.';

init_table = table(test_names, ...
    summary_group_vector(timing_summary, 'init', 'air_init'), ...
    summary_group_vector(timing_summary, 'init', 'hyd_init'), ...
    summary_group_vector(timing_summary, 'init', 'coolant_init'), ...
    summary_group_vector(timing_summary, 'init', 'initial_output_v'), ...
    summary_group_vector(timing_summary, 'init', 'other'), ...
    summary_group_vector(timing_summary, 'init', 'total'), ...
    'VariableNames', {'Test', 'AirInit_s', 'HydInit_s', 'CoolantInit_s', ...
    'InitialOutputV_s', 'Other_s', 'Total_s'});

step_table = table(test_names, ...
    summary_group_vector(timing_summary, 'step_mean', 'air_solve'), ...
    summary_group_vector(timing_summary, 'step_mean', 'hyd_solve'), ...
    summary_group_vector(timing_summary, 'step_mean', 'coolant_solve'), ...
    summary_group_vector(timing_summary, 'step_mean', 'thermal_output_t'), ...
    summary_group_vector(timing_summary, 'step_mean', 'output_v'), ...
    summary_group_vector(timing_summary, 'step_mean', 'other'), ...
    summary_group_vector(timing_summary, 'step_mean', 'total'), ...
    'VariableNames', {'Test', 'AirSolve_s', 'HydSolve_s', 'CoolantSolve_s', ...
    'ThermalOutputT_s', 'OutputV_s', 'Other_s', 'Total_s'});

fprintf('\n=== Timing table: initialization ===\n');
disp(init_table);
fprintf('\n=== Timing table: mean per step ===\n');
disp(step_table);
end

function plot_timing_summary(timing_summary, output_dir)
if ~exist(output_dir, 'dir')
    mkdir(output_dir);
end

test_labels = arrayfun(@(s) sprintf('Test %d', s.test_id), timing_summary, ...
    'UniformOutput', false);

init_data = [
    summary_group_vector(timing_summary, 'init', 'air_init'), ...
    summary_group_vector(timing_summary, 'init', 'hyd_init'), ...
    summary_group_vector(timing_summary, 'init', 'coolant_init'), ...
    summary_group_vector(timing_summary, 'init', 'initial_output_v'), ...
    summary_group_vector(timing_summary, 'init', 'other')];
save_stacked_bar(init_data, test_labels, ...
    {'Air init', 'Hyd init', 'Coolant init', 'Initial Output_V', 'Other'}, ...
    'Initialization Timing by Validation Test', 'Seconds', ...
    fullfile(output_dir, 'timing_init_stack.png'));

step_data = [
    summary_group_vector(timing_summary, 'step_mean', 'air_solve'), ...
    summary_group_vector(timing_summary, 'step_mean', 'hyd_solve'), ...
    summary_group_vector(timing_summary, 'step_mean', 'coolant_solve'), ...
    summary_group_vector(timing_summary, 'step_mean', 'thermal_output_t'), ...
    summary_group_vector(timing_summary, 'step_mean', 'output_v'), ...
    summary_group_vector(timing_summary, 'step_mean', 'other')];
save_stacked_bar(step_data, test_labels, ...
    {'Air solve', 'Hyd solve', 'Coolant solve', 'Output_T', 'Output_V', 'Other'}, ...
    'Mean Step Timing by Validation Test', 'Seconds per step', ...
    fullfile(output_dir, 'timing_step_mean_stack.png'));

    fig = figure('Visible', 'off');
    hold on;
    for i = 1:numel(timing_summary)
        plot(1:numel(timing_summary(i).step_total), timing_summary(i).step_total, ...
            '-o', 'LineWidth', 1.5);
    end
    hold off;
    grid on;
    xlabel('Time step');
    ylabel('Seconds');
    title('Step Total Timing by Validation Test');
    legend(test_labels, 'Location', 'best');
    saveas(fig, fullfile(output_dir, 'timing_step_total_lines.png'));
    close(fig);

fprintf('\nTiming plots saved to: %s\n', output_dir);
end

function save_stacked_bar(data, x_labels, legend_labels, chart_title, y_label, output_path)
fig = figure('Visible', 'off');
bar(data, 'stacked');
grid on;
set(gca, 'XTickLabel', x_labels);
ylabel(y_label);
title(chart_title);
legend(legend_labels, 'Location', 'best');
saveas(fig, output_path);
close(fig);
end

function values = summary_group_vector(timing_summary, group_name, field_name)
values = zeros(numel(timing_summary), 1);
for i = 1:numel(timing_summary)
    group = timing_summary(i).(group_name);
    values(i) = timing_value(group, field_name);
end
end
