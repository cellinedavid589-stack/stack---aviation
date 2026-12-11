function [params, numerics, options] = pemfc_stage1_parameters(options)
%PEMFC_STAGE1_PARAMETERS Resolve module geometry and numerical configuration.
% Input: scalar legacy options struct (optional). Outputs: small module
% parameter structs, solver numerics, and resolved legacy output options.
% Geometry is m/m2; N is cell count. No solver, global access or file I/O.
% Defaults/validation are extracted from initialize_pemfc_transient_v1.
% options.flow_topology: 'legacy_shared' (old callers) or 'single_stack'.
% The latter selects the three approved half-height manifolds and is used
% by default in run_pemfc_coupled_short_ramp; pump_efficiency is dimensionless.
% potential_field accepts options.health (N x Nl layer retention and grid,
% see pemfc_stage1_health). A numeric ECSA input explicitly means uniform
% layers for standalone calls. Layer health is rejected on legacy mode.
% options.potential_parameter_profile selects development (default) or
% ansys_v018_provisional for the potential-field material/kinetic parameters.
if nargin < 1, options = struct(); end
options = set_default_options(options);
p.n = get_option(options,'n',350);
p.A_act = get_option(options,'A_act',0.034925);
[water_geometry,water_material]=pemfc_water_parameters(p.A_act);
p.n_coolant = p.n + 1;
p.single_stack = strcmp(options.flow_topology,'single_stack');
p.pump_efficiency = 0.7;
p.Lx_gas = water_geometry.channel_length_m; p.Lx_co = 0.1375;
p.nch_gas = water_geometry.channel_count; p.nch_co = 50;
p.width_co = [0.8,254,254]*1e-3;
p.height_co = [0.3,35,20]*1e-3;
p.width_ca = [water_geometry.channel_width_m,95e-3,95e-3];
p.height_ca = [water_geometry.channel_height_m,40e-3,25e-3];
p.width_an = [water_geometry.channel_width_m,45e-3,45e-3];
p.height_an = [water_geometry.channel_height_m,25e-3,40e-3];
if p.single_stack
    p.height_ca(2)=p.height_ca(2)/2;
    p.height_an(3)=p.height_an(3)/2;
    p.height_co(2)=p.height_co(2)/2;
end
if isfield(options,'health') && ~isempty(options.health) && ~strcmp(options.performance_model,'potential_field')
    error('PEMFCHealth:Model','Layer health requires potential_field.');
end
options.ECSA_factor_cell = normalize_ecsa_factor(options.ECSA_factor_cell,p.n);
options.ccl_history_cell_ids = normalize_ccl_history_cell_ids(options.ccl_history_cell_ids,p.n);
p.inlet_mode = options.inlet_mode;
params.shared = p;
params.flow = p;
params.thermal = p;
params.thermal.mode = options.thermal_model;
if strcmp(options.thermal_model,'shared_mean3')
    params.thermal = thermal_shared_parameters(p.n,p.A_act);
    params.thermal.mode = 'shared_mean3';
end
params.performance = struct('n',p.n,'A_act',p.A_act);
params.performance.water_geometry=water_geometry;
params.performance.water_material=water_material;
params.performance.water_channel_model='well_mixed_equilibrium';
params.performance.model=options.performance_model;
if strcmp(options.performance_model,'potential_field')
    [c,g,k,tr,fieldnum,area]=pemfc_potential_parameters(options.potential_parameter_profile);
    if isempty(fieldnum.x_c_m), edges=linspace(0,g.L_c_m,fieldnum.N_c+1).'; else, edges=fieldnum.x_c_m(:); end
    input_health=options.ECSA_factor_cell;
    if isfield(options,'health') && ~isempty(options.health), input_health=options.health; end
    options.health=pemfc_stage1_health(input_health,p.n,edges);
    options.ECSA_factor_cell=options.health.ECSA_factor_cell;
    params.performance.potential=struct('constants',c,'geometry',g, ...
        'kinetics',k,'transport',tr,'area',area);
end
numerics.flow = struct('init',options.init_options,'air',options.air_solver, ...
    'hyd',options.hyd_solver,'air_boundary_mode',options.air_boundary_mode, ...
    'hyd_boundary_mode',options.hyd_boundary_mode, ...
    'reuse_coolant_solution',options.reuse_coolant_solution);
if p.single_stack && (~strcmp(options.inlet_mode,'unified_composition') || ...
        ~strcmp(options.thermal_model,'shared_mean3'))
    error('PemfcSingleStack:Mode','single_stack requires unified_composition and shared_mean3.');
end
numerics.coupling = options.coupling;
if strcmp(numerics.coupling.mode,'voltage_fixed_point') && ...
        (~strcmp(options.thermal_model,'shared_mean3') || ~strcmp(options.inlet_mode,'unified_composition'))
    error('PemfcCoupling:Mode','Voltage coupling requires shared_mean3 and unified_composition.');
end
numerics.performance = options.output_v_options;
numerics.performance.mode = options.output_v_mode;
numerics.performance.verbose_timing = options.verbose_output_v_timing;
if strcmp(options.performance_model,'potential_field'), numerics.performance.potential=fieldnum; end
end

function options = set_default_options(options)
options.performance_model=get_option(options,'performance_model','legacy');
assert(ismember(options.performance_model,{'legacy','potential_field'}),'Invalid performance_model.');
options.potential_parameter_profile=get_option(options,'potential_parameter_profile','development');
assert(ismember(options.potential_parameter_profile,{'development','ansys_v018_provisional'}), ...
    'PEMFCPotential:ParameterProfile','Invalid potential_parameter_profile.');
assert(strcmp(options.potential_parameter_profile,'development')||strcmp(options.performance_model,'potential_field'), ...
    'PEMFCPotential:ParameterProfile','A fitted potential profile requires potential_field.');
% Mixed inlet-pressure/inlet-flow boundaries are the default. The legacy
% pressure-pressure mode remains selectable globally or per gas side.
options.flow_topology = get_option(options,'flow_topology','legacy_shared');
assert(ismember(options.flow_topology,{'legacy_shared','single_stack'}),'Invalid flow_topology.');
options.inlet_mode = get_option(options,'inlet_mode','legacy_rh');
assert(ismember(options.inlet_mode,{'legacy_rh','unified_composition'}),'Invalid inlet_mode.');
options.coupling = get_option(options,'coupling',struct('mode','vtv'));
c=options.coupling;
assert(ismember(c.mode,{'vtv','voltage_fixed_point'}),'Invalid coupling mode.');
if strcmp(c.mode,'voltage_fixed_point')
    % Explicit experiment configuration; no implicit relaxation/iteration cap.
    validateattributes(c.voltage_tol_V,{'numeric'},{'scalar','real','finite','positive'});
    validateattributes(c.relaxation,{'numeric'},{'scalar','real','finite','>',0,'<=',1});
    validateattributes(c.max_outer_iter,{'numeric'},{'scalar','integer','positive'});
end
options.init_options = get_option(options, 'init_options', struct());
options.air_solver = get_option(options, 'air_solver', default_air_solver_options());
options.hyd_solver = get_option(options, 'hyd_solver', default_hyd_solver_options());
options.gas_boundary_mode = normalize_boundary_mode( ...
    get_option(options, 'gas_boundary_mode', ...
    get_option(options, 'boundary_mode', 'mixed')));
options.air_boundary_mode = normalize_boundary_mode( ...
    get_option(options, 'air_boundary_mode', options.gas_boundary_mode));
options.hyd_boundary_mode = normalize_boundary_mode( ...
    get_option(options, 'hyd_boundary_mode', options.gas_boundary_mode));
options.air_solver.boundary_mode = options.air_boundary_mode;
options.hyd_solver.boundary_mode = options.hyd_boundary_mode;
options.enable_electrochem = get_option(options, 'enable_electrochem', true);
options.enable_compressor = get_option(options, 'enable_compressor', true);
options.enable_post_output = get_option(options, 'enable_post_output', true);
options.save_full_state = get_option(options, 'save_full_state', true);
options.altitude = get_option(options, 'altitude', 0);
options.verbose_timing = get_option(options, 'verbose_timing', false);
options.verbose_output_v_timing = get_option(options, 'verbose_output_v_timing', options.verbose_timing);
options.progress_interval_s = get_option(options,'progress_interval_s',0);
validateattributes(options.progress_interval_s,{'numeric'}, ...
    {'scalar','real','finite','nonnegative'},mfilename, ...
    'options.progress_interval_s');
options.output_v_mode = normalize_output_v_mode( ...
    get_option(options, 'output_v_mode', 'legacy'));
options.output_v_options = get_option(options, 'output_v_options', struct());
options.reuse_coolant_solution = logical(get_option( ...
    options, 'reuse_coolant_solution', true));
options.ECSA_factor_cell = get_option(options, 'ECSA_factor_cell', 1);
options.ccl_history_cell_ids = get_option(options, ...
    'ccl_history_cell_ids', []);
options.thermal_model = normalize_thermal_model( ...
    get_option(options, 'thermal_model', 'steady_output_t'));
end

function opts = default_air_solver_options()
opts.max_iter = 80;
opts.tol_P = 1e-4;
opts.tol_Q = 1e-10;
opts.relaxation = 0.75;
opts.verbose = false;
end

function opts = default_hyd_solver_options()
opts.max_iter = 80;
opts.tol_P = 1e-2;
opts.tol_Q = 1e-9;
opts.relaxation = 1.0;
opts.verbose = false;
end

function value = get_option(options, name, default_value)
if isfield(options, name) && ~isempty(options.(name))
    value = options.(name);
else
    value = default_value;
end
end

function thermal_model = normalize_thermal_model(value)
thermal_model = lower(char(value));
if ~ismember(thermal_model, {'steady_output_t', 'fixed', 'shared_mean3'})
    error('PemfcTransientV1:InvalidThermalModel', ...
        'options.thermal_model must be steady_output_t, fixed or shared_mean3.');
end
end

function output_v_mode = normalize_output_v_mode(value)
output_v_mode = lower(char(value));
if ~ismember(output_v_mode, {'legacy', 'cached_fast'})
    error('PemfcTransientV1:InvalidOutputVMode', ...
        'options.output_v_mode must be ''legacy'' or ''cached_fast''.');
end
end

function factor = normalize_ecsa_factor(value,n_cell)
if isscalar(value)
    factor = repmat(value,n_cell,1);
elseif isnumeric(value) && numel(value) == n_cell
    factor = value(:);
else
    error('PemfcTransientV1:InvalidECSAFactor', ...
        'options.ECSA_factor_cell must be scalar or contain one value per cell.');
end
if ~isreal(factor) || any(~isfinite(factor)) || any(factor <= 0)
    error('PemfcTransientV1:InvalidECSAFactor', ...
        'ECSA factors must be real, finite, and positive.');
end
end

function cell_ids = normalize_ccl_history_cell_ids(value,n_cell)
if ischar(value) || (isstring(value) && isscalar(value))
    if strcmpi(char(value),'all')
        cell_ids = 1:n_cell;
    else
        error('PemfcTransientV1:InvalidCCLHistoryCells', ...
            'ccl_history_cell_ids text value must be ''all''.');
    end
elseif isempty(value)
    cell_ids = zeros(1,0);
else
    validateattributes(value,{'numeric'}, ...
        {'vector','real','finite','integer','>=',1,'<=',n_cell}, ...
        mfilename,'options.ccl_history_cell_ids');
    cell_ids = unique(value(:).','stable');
end
end

function mode = normalize_boundary_mode(value)
mode = lower(strrep(char(value), '-', '_'));
if ismember(mode, {'pressure', 'fixed_pressure', 'legacy', 'pressure_pressure'})
    mode = 'pressure_pressure';
elseif ismember(mode, {'mixed', 'pressure_flow', 'inlet_pressure_flow'})
    mode = 'mixed';
else
    error('PemfcTransientV1:InvalidBoundaryMode', ...
        ['Gas boundary mode must be ''mixed'' or ', ...
        '''pressure_pressure''.']);
end
end

