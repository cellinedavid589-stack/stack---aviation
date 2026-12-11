function [run_summary, mission_summary, outputs] = ...
    run_ccl_life_aviation_parallel_case( ...
    input_csv_path, cell_ids, overrides, root_run_dir, n_workers)
%RUN_CCL_LIFE_AVIATION_PARALLEL_CASE Run independent cells with PARFOR.

this_dir = fileparts(mfilename('fullpath'));
if ~isempty(this_dir)
    addpath(this_dir, '-begin');
end
if nargin < 2 || isempty(cell_ids)
    cell_ids = [1, 40, 80, 120, 160, 175, 220, 265, 310, 350];
end
if nargin < 3 || isempty(overrides)
    overrides = struct();
end
if nargin < 4 || isempty(root_run_dir)
    root_run_dir = fullfile(fileparts(this_dir), ...
        'life_results_fast_clean', 'ccl_aviation_parallel_10cells');
end
if nargin < 5 || isempty(n_workers)
    n_workers = min(4, numel(cell_ids));
end

overrides = apply_parallel_defaults(overrides);
params = ccl_life_default_params(overrides);
[stack_profiles, batch_meta] = ccl_life_load_aviation_stack_columns( ...
    input_csv_path, cell_ids, params);
cell_ids = batch_meta.cell_ids;
n_cells = numel(cell_ids);
n_workers = validate_worker_count(n_workers, n_cells);
target_n_missions = params.aviation.n_missions;

% Keep the large forcing arrays as separate sliced variables. PARFOR sends
% only (:, i) to the worker handling cell i; workers never read the CSV.
mission_id = stack_profiles.mission_id;
profile_t_s = stack_profiles.t_s;
flight_phase = stack_profiles.flight_phase;
V_columns = stack_profiles.V_ccl_rhe_V;
T_columns = stack_profiles.T_ccl_K;
RH_columns = stack_profiles.RH_ccl_frac;
pO2_columns = stack_profiles.pO2_ccl_Pa;
pH2_columns = stack_profiles.pH2_acl_Pa;
residual_columns = stack_profiles.V_ccl_identity_residual_V;
has_residual = ~isempty(residual_columns);
source_path = stack_profiles.source_path;
source_signature = stack_profiles.input_signature;
clear stack_profiles;

if ~exist(root_run_dir, 'dir')
    mkdir(root_run_dir);
end
pool = gcp('nocreate');
if isempty(pool)
    pool = parpool('local', n_workers);
elseif pool.NumWorkers ~= n_workers
    fprintf(['Using existing parallel pool with %d workers; requested %d. ' ...
        'The existing pool is not replaced.\n'], pool.NumWorkers, n_workers);
end

progress_queue = parallel.pool.DataQueue;
afterEach(progress_queue, @print_parallel_progress);
empty_result = struct('cell_id', 0, 'status', '', 'message', '', ...
    'mat_path', '', 'history_csv_path', '', 'mission_csv_path', '', ...
    'run_dir', '', 'last_completed_mission', 0, ...
    'ECSA_retention', NaN, 'Pt_mass_retention', NaN, ...
    'mean_diameter_nm', NaN, 'elapsed_s', NaN);
results = repmat(empty_result, n_cells, 1);
batch_tic = tic;

parfor i = 1:n_cells
    cell_tic = tic;
    cell_id = cell_ids(i);
    result = empty_result;
    result.cell_id = cell_id;
    result.run_dir = fullfile(root_run_dir, sprintf('cell_%03d', cell_id));
    send(progress_queue, struct('event', 'start', 'cell_id', cell_id));
    try
        if has_residual
            identity_residual = residual_columns(:, i);
        else
            identity_residual = [];
        end
        profile_case = ccl_life_build_aviation_profile_case( ...
            mission_id, profile_t_s, flight_phase, cell_id, ...
            V_columns(:, i), T_columns(:, i), RH_columns(:, i), ...
            pO2_columns(:, i), pH2_columns(:, i), identity_residual, ...
            source_path, source_signature);
        cell_overrides = overrides;
        cell_overrides.aviation.representative_cell_id = cell_id;
        cell_overrides.output.print_progress = false;
        cell_overrides.output.print_run_messages = false;
        case_label = sprintf('cell%03d', cell_id);
        [result.mat_path, result.history_csv_path, ...
            result.mission_csv_path, final_metrics] = ...
            run_ccl_life_aviation_profile_case(profile_case, ...
            cell_overrides, case_label, result.run_dir, progress_queue);
        checkpoint = load(fullfile(result.run_dir, ...
            'checkpoint_latest.mat'), 'last_completed_mission');
        result.last_completed_mission = checkpoint.last_completed_mission;
        if result.last_completed_mission >= target_n_missions
            result.status = 'complete';
        else
            result.status = 'partial';
        end
        result.ECSA_retention = final_metrics.ECSA_retention;
        result.Pt_mass_retention = final_metrics.Pt_mass_retention;
        result.mean_diameter_nm = final_metrics.mean_diameter * 1e9;
    catch ME
        result.status = 'failed';
        result.message = getReport(ME, 'basic', 'hyperlinks', 'off');
    end
    result.elapsed_s = toc(cell_tic);
    results(i) = result;
    send(progress_queue, struct('event', 'finish', 'cell_id', cell_id, ...
        'status', result.status, 'elapsed_s', result.elapsed_s));
end

run_summary = struct2table(results);
mission_summary = combine_mission_summaries(results);
outputs = struct();
outputs.root_run_dir = root_run_dir;
outputs.run_summary_csv_path = fullfile(root_run_dir, ...
    'parallel_run_summary.csv');
outputs.mission_summary_csv_path = fullfile(root_run_dir, ...
    'parallel_mission_summary.csv');
outputs.mat_path = fullfile(root_run_dir, 'parallel_run.mat');
outputs.elapsed_s = toc(batch_tic);
writetable(run_summary, outputs.run_summary_csv_path);
writetable(mission_summary, outputs.mission_summary_csv_path);
save(outputs.mat_path, 'run_summary', 'mission_summary', 'batch_meta', ...
    'cell_ids', 'params', 'outputs');

fprintf(['Parallel aviation CCL batch finished: cells=%d, workers=%d, ' ...
    'elapsed=%.2f s, complete=%d, partial=%d, failed=%d\n'], ...
    n_cells, pool.NumWorkers, outputs.elapsed_s, ...
    nnz(strcmp(run_summary.status, 'complete')), ...
    nnz(strcmp(run_summary.status, 'partial')), ...
    nnz(strcmp(run_summary.status, 'failed')));
end

function overrides = apply_parallel_defaults(overrides)
if ~isfield(overrides, 'boundary') || ~isstruct(overrides.boundary)
    overrides.boundary = struct();
end
if ~isfield(overrides.boundary, 'mode')
    overrides.boundary.mode = 'H2Air';
end
if ~isfield(overrides, 'output') || ~isstruct(overrides.output)
    overrides.output = struct();
end
if ~isfield(overrides.output, 'print_run_messages')
    overrides.output.print_run_messages = false;
end
end

function n_workers = validate_worker_count(n_workers, n_cells)
if ~(isnumeric(n_workers) && isscalar(n_workers) && isfinite(n_workers) ...
        && n_workers >= 1 && n_workers == round(n_workers))
    error('run_ccl_life_aviation_parallel_case:workerCount', ...
        'n_workers must be a positive integer.');
end
n_workers = min(n_workers, n_cells);
if ~license('test', 'Distrib_Computing_Toolbox')
    error('run_ccl_life_aviation_parallel_case:parallelToolbox', ...
        'Parallel Computing Toolbox is required.');
end
end

function summary = combine_mission_summaries(results)
summary = table();
for i = 1:numel(results)
    path = results(i).mission_csv_path;
    if isempty(path) || ~isfile(path)
        continue;
    end
    cell_summary = readtable(path);
    cell_summary.cell_id = repmat(results(i).cell_id, ...
        height(cell_summary), 1);
    cell_summary = movevars(cell_summary, 'cell_id', 'Before', 1);
    if isempty(summary)
        summary = cell_summary;
    else
        summary = [summary; cell_summary]; %#ok<AGROW>
    end
end
end

function print_parallel_progress(event)
switch event.event
    case 'start'
        fprintf('[cell %03d] started or checking checkpoint\n', ...
            event.cell_id);
    case 'mission'
        fprintf(['[cell %03d] mission %d/%d | %.2f s | ECSA %.6g | ' ...
            'PtMass %.6g\n'], event.cell_id, event.mission, ...
            event.n_missions, event.elapsed_s, event.ECSA_retention, ...
            event.Pt_mass_retention);
    case 'finish'
        fprintf('[cell %03d] %s | %.2f s this call\n', ...
            event.cell_id, event.status, event.elapsed_s);
end
drawnow;
end
