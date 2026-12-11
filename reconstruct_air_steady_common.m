function steady = reconstruct_air_steady_common(P_inlet_ca, options)
%RECONSTRUCT_AIR_STEADY_COMMON Shared steady-state reconstruction.
%
% This helper deliberately stops at quantities common to step-1 and later
% transient layouts. Layout-specific node pressures are still assigned by
% initialize_air_step*.m.

global n P_inlet_air i_current

if nargin < 2 || isempty(options)
    options = struct();
end
if ~isfield(options, 'show_steady_output')
    options.show_steady_output = false;
end

if options.show_steady_output
    [Q_x, Q_in, delt_P_stack, flow_info] = flow_u_air_in(P_inlet_ca, options);
    steady_output = '';
else
    steady_output = evalc( ...
        '[Q_x, Q_in, delt_P_stack, flow_info] = flow_u_air_in(P_inlet_ca, options);');
end
flow_state_valid = isstruct(flow_info) && isfield(flow_info, 'converged') ...
    && flow_info.converged && isreal([Q_x(:);Q_in(:);delt_P_stack]) ...
    && all(isfinite([Q_x(:);Q_in(:);delt_P_stack]));
if ~flow_state_valid
    error('PemfcTransientV1:AirSteadyInitializationFailed', ...
        'The steady air flow used for transient initialization is invalid or nonconverged.');
end

[q_o2, q_h2o, rates] = compute_air_reaction_rates(i_current);

Q_out = zeros(n, 1);
Q_out(n) = Q_x(n) - q_o2;
for i = n-1:-1:1
    Q_out(i) = Q_out(i+1) + Q_x(i) - q_o2;
end

steady.Q_x = Q_x(:);
steady.Q_in = Q_in(:);
steady.Q_out = Q_out(:);
steady.P_inlet_T = P_inlet_air(:);
steady.P_inlet_boundary = P_inlet_ca;
steady.delt_P_stack = delt_P_stack;
steady.q_o2 = q_o2;
steady.q_h2o = q_h2o;
steady.rates = rates;
steady.output = steady_output;
steady.flow_info = flow_info;
end
