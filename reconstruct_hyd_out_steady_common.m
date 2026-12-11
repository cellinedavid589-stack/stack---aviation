function steady = reconstruct_hyd_out_steady_common(P_inlet_an, options)
%RECONSTRUCT_HYD_OUT_STEADY_COMMON Rebuild common-exhaust steady references.
%
% The legacy steady model solves the common exhaust anode distribution. This
% helper keeps that result as the initialization reference, but reconstructs
% outlet manifold flow explicitly from the physical common-exhaust relation:
% Q_out(i) = sum_{k=i:n} 2 * (Q_x(k) - q_h2).

global n P_inlet_hyd

if nargin < 2 || isempty(options)
    options = struct();
end

show_steady_output = isfield(options, 'show_steady_output') ...
    && options.show_steady_output;

if show_steady_output
    [Q_x, Q_in, delt_P_stack, flow_info] = flow_u_hyd_out(P_inlet_an, options);
    captured_output = '';
else
    captured_output = evalc( ...
        '[Q_x, Q_in, delt_P_stack, flow_info] = flow_u_hyd_out(P_inlet_an, options);');
end
flow_state_valid = isstruct(flow_info) && isfield(flow_info, 'converged') ...
    && flow_info.converged && isreal([Q_x(:);Q_in(:);delt_P_stack]) ...
    && all(isfinite([Q_x(:);Q_in(:);delt_P_stack]));
if ~flow_state_valid
    error('PemfcTransientV1:HydrogenSteadyInitializationFailed', ...
        'The steady hydrogen flow used for transient initialization is invalid or nonconverged.');
end

[q_h2, q_h2o, rates] = compute_hyd_reaction_rates(current_density_from_global());
Q_exit = Q_x - q_h2;
Q_out = zeros(n, 1);
share=2;
if isfield(options,'single_stack') && options.single_stack, share=1; end
Q_out(n) = share * Q_exit(n);
for i = n-1:-1:1
    Q_out(i) = Q_out(i+1) + share * Q_exit(i);
end

steady.Q_x = Q_x(:);
steady.Q_in = Q_in(:);
steady.Q_exit = Q_exit(:);
steady.Q_out = Q_out;
steady.P_inlet_T = P_inlet_hyd(:);
steady.P_inlet_boundary = P_inlet_an;
steady.delt_P_stack = delt_P_stack;
steady.q_h2 = q_h2;
steady.q_h2o = q_h2o;
steady.rates = rates;
steady.output = captured_output;
steady.flow_info = flow_info;
end

function i_value = current_density_from_global()
global i_current
i_value = i_current;
end
