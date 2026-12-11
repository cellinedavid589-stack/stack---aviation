function [CV_V,T_max,Outpower_net,Lamda_min,S_max,Q_cathode_in,eff_ac,state,hist] = Pemfc_process_stage1_v1( ...
    I_test,P_cathode,P_anode,Q_coolant,RH_c,RH_a,ST_air,ST_hyd,t_end,dt,options)
%PEMFC_PROCESS_STAGE1_V1 Explicit new shell with the original positional ports.
% Inputs: current density A/m2; P Pa(abs); coolant L/min at this compatibility
% boundary only; RH/ST dimensionless; end/dt seconds; scalar options.
% Outputs retain the old seven scalar metrics and state/hist views. The
% supported branch is electrochem on, steady_output_t/shared_mean3,
% compressor/post off. potential_field uses fixed options.health with
% N x Nl layer retention throughout the performance trajectory.
% Optional stage1_observer and stage1_accept_observer callbacks are peripheral
% and removed from saved options. Errors propagate without numerical recovery.
if nargin < 11 || isempty(options), options = struct(); end
if nargin < 10 || isempty(dt), dt = 1e-3; end
if nargin < 9 || isempty(t_end), t_end = dt; end
observer = []; accept = [];
if isfield(options,'stage1_observer')
    observer = options.stage1_observer; options = rmfield(options,'stage1_observer');
end
if isfield(options,'stage1_accept_observer')
    accept = options.stage1_accept_observer; options = rmfield(options,'stage1_accept_observer');
end
[params,numerics,options] = pemfc_stage1_parameters(options);
if isempty(accept), accept = @pemfc_stage1_report_accepted; end
inputs = pemfc_stage1_legacy_inputs(I_test,P_cathode,P_anode,Q_coolant,RH_c,RH_a, ...
    ST_air,ST_hyd,t_end,dt,options);
task = pemfc_stage1_task(inputs);
T0 = 353.15;
if isfield(options,'T_initial') && ~isempty(options.T_initial), T0 = options.T_initial; end
% Before the first bridge, the old flow initialization uses the scalar T0
% directly. Averaging its repeated vector here changes floating-point input.
initial = struct('T_rep_K',ones(params.shared.n,1)*T0,'T_mean_K',T0);
health = options.ECSA_factor_cell;
if strcmp(options.performance_model,'potential_field'), health=options.health; end
[state,hist] = pemfc_stage1_run(task,initial,health,params,numerics,inputs,options,observer,accept);
m = state.metrics;
CV_V = m.CV_V; T_max = m.T_max; Outpower_net = m.Outpower_net;
Lamda_min = m.Lamda_min; S_max = m.S_max; Q_cathode_in = m.Q_cathode_in; eff_ac = m.eff_ac;
validate_compatibility_outputs([CV_V,T_max,Outpower_net,Q_cathode_in], ...
    [Lamda_min,S_max],eff_ac,options);
end

function validate_compatibility_outputs(required_values, post_values, eff_ac, options)
values = required_values(:);
if options.enable_post_output && options.enable_electrochem
    values = [values;post_values(:)];
end
if options.enable_compressor
    values = [values;eff_ac];
end
if ~isreal(values) || any(~isfinite(values))
    error('PemfcTransientV1:InvalidCompatibilityOutputs', ...
        'The enabled transient outputs must be real and finite.');
end
end

