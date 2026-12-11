function [state, info] = ccl_life_step(state, V, T, RH, dt, params, ...
    t_start, step_options)
%CCL_LIFE_STEP Advance the fast-clean CCL life state by one outer step.
% state: complete life struct, native layers gas-to-membrane; params SI.
% T K, RH fraction, dt/t_start seconds. step_options.voltage_mode selects
% external_layer_constant (V N x 1) or external_layer_linear (V N x 2,
% start/end columns); existing scalar, two-endpoint and AST modes remain.
% Potentials are V vs RHE. The original substep-left sampling and RK4
% are retained; state.t advances by dt. info includes layer input endpoints,
% used extrema and events carrying the affected layer's potential.
% Scalar voltage statistics summarize layers; V_end is the last USED
% substep voltage, not the supplied endpoint. Invalid layer shapes throw.

if nargin < 3 || isempty(T)
    T = params.kinetics.T;
end
if nargin < 4 || isempty(RH)
    RH = params.kinetics.RH;
end
if nargin < 5 || isempty(dt)
    dt = params.numerics.dt;
end
if nargin < 7
    t_start = [];
end
if nargin < 8 || isempty(step_options)
    step_options = struct();
end

params = synchronize_rate_constants(params, T, RH);
voltage_mode = resolve_voltage_mode(step_options, t_start);
% All internal rate inputs are N-by-1; layer/time layouts are explicit.
if strcmp(voltage_mode,'external_layer_linear')
    validateattributes(V,{'numeric'},{'real','finite','size',[params.geometry.N,2]});
elseif strcmp(voltage_mode,'external_layer_constant')
    validateattributes(V,{'numeric'},{'real','finite','size',[params.geometry.N,1]});
end

timing_on = timing_enabled(params);
if timing_on
    step_tic = tic;
end
info = initialize_step_info(params);
dt_sub = dt / params.numerics.substeps;
info.U_input_start_layers_V = substep_voltage(V,t_start,params,1,params.numerics.substeps,voltage_mode);
info.U_input_end_layers_V = substep_voltage(V,absolute_time(t_start,dt),params,params.numerics.substeps+1,params.numerics.substeps,voltage_mode);

for k = 1:params.numerics.substeps
    t_abs = absolute_time(t_start, (k - 1) * dt_sub);
    V_sub = substep_voltage(V, t_abs, params, k, ...
        params.numerics.substeps, voltage_mode);
    [state, sub] = advance_one_substep(state, V_sub, dt_sub, params, ...
        t_abs);
    info = accumulate_step_info(info, dt_sub, V_sub, sub);
    service_ui_events(k, params);
end

state.t = state.t + dt;
info.dt_sub_mean = info.dt_sub_sum / info.step_count;
if timing_on
    metrics_tic = tic;
end
info.metrics = ccl_life_metrics(state, params);
if timing_on
    info.timing_metrics_s = toc(metrics_tic);
    info.timing_total_s = toc(step_tic);
    info.timing_step_overhead_s = max(info.timing_total_s ...
        - info.timing_substep_s - info.timing_metrics_s, 0);
end
end

function [state, sub] = advance_one_substep(state, V_sub, dt_sub, params, ...
    t_abs)
timing_on = timing_enabled(params);
sub.timing = zero_timing();
if timing_on
    sub_tic = tic;
    segment_tic = tic;
end

d_before = state.ccl.d;
theta_before = state.ccl.theta;
active_before = state.ccl.active;
cPt_before = state.ccl.cPt;
before_mol_matrix = particle_moles_matrix(d_before, state.ccl.Num, ...
    active_before, params);
pt_before = sum(before_mol_matrix, 2);
if timing_on
    sub.timing.moles_s = toc(segment_tic);
    segment_tic = tic;
end

state = ccl_life_integrate_microstructure(state, V_sub, dt_sub, params);
if timing_on
    sub.timing.rk4_s = toc(segment_tic);
    segment_tic = tic;
end

[state, limiter, after_mol_matrix] = limit_deposition_fallback( ...
    before_mol_matrix, state, cPt_before, params);
if timing_on
    sub.timing.limiter_s = toc(segment_tic);
    segment_tic = tic;
end

d_before_remove = state.ccl.d;
theta_before_remove = state.ccl.theta;
active_before_remove = state.ccl.active;
[state, release] = ccl_life_remove_particles(state, params);
if timing_on
    sub.timing.remove_s = toc(segment_tic);
    segment_tic = tic;
end

pt_after = sum(after_mol_matrix, 2) - release.mol_by_layer;
source = (pt_before - pt_after) ./ (params.geometry.volume_layer * dt_sub);
if timing_on
    sub.timing.source_s = toc(segment_tic);
    segment_tic = tic;
end

state.ccl.cPt = ccl_life_update_cpt(state.ccl.cPt, source, dt_sub, params);
sub.remove_events = build_remove_event_table(release, d_before, ...
    theta_before, d_before_remove, theta_before_remove, ...
    active_before_remove, cPt_before, state.ccl.cPt, V_sub, dt_sub, ...
    t_abs, params, state);
if timing_on
    sub.timing.diffusion_s = toc(segment_tic);
    sub.timing.total_s = toc(sub_tic);
    sub.timing.overhead_s = max(sub.timing.total_s ...
        - sub.timing.moles_s - sub.timing.rk4_s - sub.timing.limiter_s ...
        - sub.timing.remove_s - sub.timing.source_s ...
        - sub.timing.diffusion_s, 0);
end

sub.release = release;
sub.limiter = limiter;
end

function info = initialize_step_info(params)
info.release_mol_Pt = zeros(params.geometry.N, 1);
info.removed_Num = zeros(params.geometry.N, 1);
info.limiter_mol_Pt = zeros(params.geometry.N, 1);
info.limiter_hits = 0;
info.limiter_hit_steps = 0;
info.limiter_requested_mol = 0;
info.limiter_available_mol = 0;
info.limiter_limited_fraction_max = 0;
info.remove_events = initialize_remove_event_table();
info.step_count = 0;
info.dt_sub_min = Inf;
info.dt_sub_max = 0;
info.dt_sub_sum = 0;
info.dt_sub_mean = NaN;
info.V_min = Inf; info.V_max = -Inf; info.V_start = NaN; info.V_end = NaN;
info.U_min_layers_V = inf(params.geometry.N,1);
info.U_max_layers_V = -inf(params.geometry.N,1);
info.U_used_start_layers_V = nan(params.geometry.N,1);
info.U_used_last_layers_V = nan(params.geometry.N,1);
info.timing_total_s = 0;
info.timing_limit_s = 0;
info.timing_substep_s = 0;
info.timing_moles_s = 0;
info.timing_rk4_s = 0;
info.timing_limiter_s = 0;
info.timing_remove_s = 0;
info.timing_source_s = 0;
info.timing_diffusion_s = 0;
info.timing_metrics_s = 0;
info.timing_substep_overhead_s = 0;
info.timing_step_overhead_s = 0;
end

function info = accumulate_step_info(info, dt_sub, V_sub, sub)
info.release_mol_Pt = info.release_mol_Pt + sub.release.mol_by_layer;
info.removed_Num = info.removed_Num + sub.release.Num_by_layer;
if ~isempty(sub.remove_events)
    info.remove_events = [info.remove_events; sub.remove_events];
end
info.limiter_mol_Pt = info.limiter_mol_Pt ...
    + sub.limiter.limited_mol_by_layer;
info.limiter_hits = info.limiter_hits + sub.limiter.hit_count;

requested = sum(sub.limiter.requested_mol_by_layer);
available = sum(sub.limiter.available_mol_by_layer);
limited = sum(sub.limiter.limited_mol_by_layer);
info.limiter_requested_mol = info.limiter_requested_mol + requested;
info.limiter_available_mol = info.limiter_available_mol + available;
if requested > 0
    info.limiter_limited_fraction_max = max( ...
        info.limiter_limited_fraction_max, limited / requested);
end
if sub.limiter.hit_count > 0
    info.limiter_hit_steps = info.limiter_hit_steps + 1;
end

if info.step_count == 0
    info.V_start = mean(V_sub);
    info.U_used_start_layers_V = V_sub;
end
info.V_min = min(info.V_min, min(V_sub));
info.V_max = max(info.V_max, max(V_sub));
info.V_end = mean(V_sub); % representative last USED substep, not input endpoint
info.U_min_layers_V = min(info.U_min_layers_V,V_sub);
info.U_max_layers_V = max(info.U_max_layers_V,V_sub);
info.U_used_last_layers_V = V_sub;
info.step_count = info.step_count + 1;
info.dt_sub_min = min(info.dt_sub_min, dt_sub);
info.dt_sub_max = max(info.dt_sub_max, dt_sub);
info.dt_sub_sum = info.dt_sub_sum + dt_sub;
info.timing_substep_s = info.timing_substep_s + sub.timing.total_s;
info.timing_moles_s = info.timing_moles_s + sub.timing.moles_s;
info.timing_rk4_s = info.timing_rk4_s + sub.timing.rk4_s;
info.timing_limiter_s = info.timing_limiter_s + sub.timing.limiter_s;
info.timing_remove_s = info.timing_remove_s + sub.timing.remove_s;
info.timing_source_s = info.timing_source_s + sub.timing.source_s;
info.timing_diffusion_s = info.timing_diffusion_s + sub.timing.diffusion_s;
info.timing_substep_overhead_s = info.timing_substep_overhead_s ...
    + sub.timing.overhead_s;
end

function event_table = initialize_remove_event_table()
event_table = table('Size', [0, 22], 'VariableTypes', ...
    repmat({'double'}, 1, 22), 'VariableNames', ...
    {'t_s', 'cycle', 'cycle_phase_s', 'V', 'layer_index', 'x_um', ...
    'bin_index', 'initial_d_center_nm', 'd_start_substep_nm', ...
    'd_before_remove_nm', 'd_remove_nm', 'theta_start_substep', ...
    'theta_before_remove', 'Num_removed', 'release_mol_Pt', ...
    'removed_ECSA', 'removed_ECSA_fraction_of_initial', ...
    'removed_Pt_mol', 'cPt_layer_before', 'cPt_layer_after_diffusion', ...
    'active_groups_before_layer', 'active_groups_after_layer'});
end

function event_table = build_remove_event_table(release, d_start, ...
    theta_start, d_before_remove, theta_before_remove, ...
    active_before_remove, cPt_before, cPt_after, V_sub, dt_sub, t_abs, ...
    params, state_after_remove)
event_table = initialize_remove_event_table();
if ~isfield(release, 'mask') || ~any(release.mask(:))
    return;
end

[layer_idx, bin_idx] = find(release.mask);
n_events = numel(layer_idx);
lin = sub2ind(size(release.mask), layer_idx, bin_idx);

if isempty(t_abs)
    t_event = NaN;
else
    t_event = t_abs + dt_sub;
end
[cycle, cycle_phase_s] = event_cycle_coordinates(t_event, params);
x_um = ((layer_idx - 0.5) .* params.geometry.dx) .* 1e6;

if isfield(state_after_remove, 'initial') ...
        && isfield(state_after_remove.initial, 'd0')
    initial_d_center_nm = state_after_remove.initial.d0(lin) .* 1e9;
else
    initial_d_center_nm = params.psd.d_centers(bin_idx(:)) .* 1e9;
end

active_groups_before = sum(active_before_remove, 2);
active_groups_after = sum(state_after_remove.ccl.active, 2);
num_removed = release.Num_matrix(lin);
removed_ecsa = 2 * pi .* (max(d_start(lin), 0) ./ 2).^2 ...
    .* num_removed;
removed_pt_mol = ccl_life_particle_volume(max(d_start(lin), 0)) ...
    .* num_removed ./ params.pt.Omega;
if isfield(state_after_remove, 'initial') ...
        && isfield(state_after_remove.initial, 'gsa0') ...
        && state_after_remove.initial.gsa0 > 0
    removed_ecsa_fraction = removed_ecsa ...
        ./ state_after_remove.initial.gsa0;
else
    removed_ecsa_fraction = nan(n_events, 1);
end

event_table = table( ...
    repmat(t_event, n_events, 1), ...
    repmat(cycle, n_events, 1), ...
    repmat(cycle_phase_s, n_events, 1), ...
    V_sub(layer_idx), ...
    layer_idx, ...
    x_um, ...
    bin_idx, ...
    initial_d_center_nm(:), ...
    d_start(lin) .* 1e9, ...
    d_before_remove(lin) .* 1e9, ...
    repmat(params.psd.d_remove .* 1e9, n_events, 1), ...
    theta_start(lin), ...
    theta_before_remove(lin), ...
    num_removed, ...
    release.mol_matrix(lin), ...
    removed_ecsa, ...
    removed_ecsa_fraction(:), ...
    removed_pt_mol, ...
    cPt_before(layer_idx), ...
    cPt_after(layer_idx), ...
    active_groups_before(layer_idx), ...
    active_groups_after(layer_idx), ...
    'VariableNames', event_table.Properties.VariableNames);
end

function t_abs = absolute_time(t_start, t_offset)
if isempty(t_start)
    t_abs = [];
else
    t_abs = t_start + t_offset;
end
end

function params = synchronize_rate_constants(params, T, RH)
if ~(isnumeric(T) && isscalar(T) && isfinite(T) && T > 0)
    error('ccl_life_step:invalidTemperature', ...
        'T must be a finite positive scalar.');
end
if ~(isnumeric(RH) && isscalar(RH) && isfinite(RH) ...
        && RH >= 0 && RH <= 1)
    error('ccl_life_step:invalidHumidity', ...
        'RH must be a finite scalar in [0, 1].');
end

needs_update = ~isfield(params, 'derived') ...
    || ~isfield(params.derived, 'rate_constants') ...
    || ~isfield(params.derived.rate_constants, 'T') ...
    || ~isfield(params.derived.rate_constants, 'RH') ...
    || params.derived.rate_constants.T ~= T ...
    || params.derived.rate_constants.RH ~= RH;
if needs_update
    params.derived.rate_constants = ccl_life_prepare_rate_constants( ...
        params, T, RH);
end
end

function mode = resolve_voltage_mode(step_options, t_start)
if isfield(step_options, 'voltage_mode') ...
        && ~isempty(step_options.voltage_mode)
    mode = lower(char(step_options.voltage_mode));
elseif isempty(t_start)
    mode = 'external_constant';
else
    mode = 'ast';
end

valid_modes = {'ast', 'external_constant', 'external_linear', ...
    'external_layer_constant','external_layer_linear'};
if ~ismember(mode, valid_modes)
    error('ccl_life_step:invalidVoltageMode', ...
        'Unsupported voltage mode: %s.', mode);
end
end

function V_sub = substep_voltage(V, t_abs, params, k, n_substeps, mode)
switch mode
    case 'external_layer_constant'
        V_sub = V;
    case 'external_layer_linear'
        alpha=(k-1)/n_substeps;
        V_sub=V(:,1)+alpha*(V(:,2)-V(:,1));
    case 'ast'
        if isempty(t_abs)
            error('ccl_life_step:missingAbsoluteTime', ...
                'AST voltage mode requires t_start.');
        end
        V_sub = ccl_life_triangle_voltage(t_abs, params.ast.V_low, ...
            params.ast.V_high, params.ast.scan_rate);
    case 'external_constant'
        if ~(isnumeric(V) && isscalar(V) && isfinite(V))
            error('ccl_life_step:invalidConstantVoltage', ...
                'External constant voltage must be a finite scalar.');
        end
        V_sub = V;
    case 'external_linear'
        if ~(isnumeric(V) && numel(V) == 2 && all(isfinite(V(:))))
            error('ccl_life_step:invalidLinearVoltage', ...
                'External linear voltage must contain two finite values.');
        end
        alpha = (k - 1) / n_substeps;
        V_sub = V(1) + alpha * (V(2) - V(1));
end
if isscalar(V_sub), V_sub=repmat(V_sub,params.geometry.N,1); end
end

function [cycle, cycle_phase_s] = event_cycle_coordinates(t_event, params)
if isfield(params, 'aviation') && isfield(params.aviation, 'active') ...
        && params.aviation.active
    period = params.aviation.mission_duration_s;
else
    period = params.ast.t_period;
end

cycle = t_event ./ period;
cycle_phase_s = mod(t_event, period);
end

function [state, limiter, after_mol] = limit_deposition_fallback( ...
    before_mol, state, cPt_before, params)
N = params.geometry.N;
limiter.limited_mol_by_layer = zeros(N, 1);
limiter.requested_mol_by_layer = zeros(N, 1);
limiter.available_mol_by_layer = max(cPt_before(:), 0) ...
    * params.transport.epsilon * params.geometry.volume_layer;
limiter.hit_count = 0;

after_mol = particle_moles_matrix(state.ccl.d, state.ccl.Num, ...
    state.ccl.active, params);
gain_mol = max(after_mol - before_mol, 0);
gain_by_layer = sum(gain_mol, 2);
limiter.requested_mol_by_layer = gain_by_layer;

for i = 1:N
    requested = gain_by_layer(i);
    available = limiter.available_mol_by_layer(i);
    if requested <= available || requested <= 0
        continue;
    end

    scale = min(max(max(available, 0) / requested, 0), 1);
    grow_mask = gain_mol(i, :) > 0;
    target_mol = before_mol(i, grow_mask) ...
        + scale .* (after_mol(i, grow_mask) - before_mol(i, grow_mask));
    state.ccl.d(i, grow_mask) = particle_diameter_from_moles( ...
        target_mol, state.ccl.Num(i, grow_mask), params);
    after_mol(i, grow_mask) = target_mol;

    limiter.limited_mol_by_layer(i) = requested - max(available, 0);
    limiter.hit_count = limiter.hit_count + 1;
end

state.ccl.theta = min(max(state.ccl.theta, 0), 2);
end

function mol_matrix = particle_moles_matrix(d, Num, active, params)
active_num = Num;
active_num(~active) = 0;
volume_particle = ccl_life_particle_volume(max(d, 0));
mol_matrix = volume_particle .* active_num ./ params.pt.Omega;
end

function d = particle_diameter_from_moles(mol_particle_group, Num, params)
volume_particle = zeros(size(mol_particle_group));
mask = Num > 0;
volume_particle(mask) = mol_particle_group(mask) .* params.pt.Omega ./ Num(mask);
d = zeros(size(mol_particle_group));
d(mask) = 2 .* ((3 .* volume_particle(mask)) ./ (2 * pi)).^(1 / 3);
end

function timing = zero_timing()
timing.total_s = 0;
timing.moles_s = 0;
timing.rk4_s = 0;
timing.limiter_s = 0;
timing.remove_s = 0;
timing.source_s = 0;
timing.diffusion_s = 0;
timing.overhead_s = 0;
end

function tf = timing_enabled(params)
tf = isfield(params, 'debug') && isfield(params.debug, 'enable_timing') ...
    && params.debug.enable_timing;
end

function service_ui_events(k, params)
if ~isfield(params, 'output') ...
        || ~isfield(params.output, 'ui_update_every_substeps')
    return;
end
interval = params.output.ui_update_every_substeps;
if ~(isnumeric(interval) && isscalar(interval) && isfinite(interval) ...
        && interval > 0)
    return;
end
if mod(k, max(1, round(interval))) == 0
    drawnow;
end
end
