function [residual,J,dp_channel,dp_in,dp_out] = single_stack_flow_loop( ...
    u_in,rho,area_in_channel,area_in_out,reaction_velocity, ...
    K_in,K_out,K_entry,K_exit,channel_quadratic,channel_linear)
%SINGLE_STACK_FLOW_LOOP Independent U-network loop residual and frozen Jacobian.
% u_in: N-by-1 inlet-manifold velocities (m/s), last downstream velocity zero.
% rho: scalar kg/m3; area ratios: scalar dimensionless; reaction_velocity:
% scalar q/(rho*A_channel) in m/s, zero for coolant. K_*: N-by-1 dimensionless
% coefficients at the current iterate, frozen when differentiating. Channel
% quadratic/linear coefficients: scalar or N-by-1 Pa/(m/s)^2 and Pa/(m/s).
% Outputs: N-1 residuals Pa; sparse (N-1)-by-N Jacobian Pa/(m/s); N-by-1
% channel/inlet/outlet pressure drops Pa. Pure algebra, no state or globals.
% Caller owns input-domain checks, coefficient updates and solver failure.
u=u_in(:); n=numel(u);
entry=area_in_channel*(u-[u(2:end);0]);
exit=entry-reaction_velocity;
average=(entry+exit)/2;
out=area_in_out*u-(n:-1:1)'*reaction_velocity*area_in_out/area_in_channel;
dp_channel=channel_quadratic.*average.^2+channel_linear.*average ...
    +0.5*rho*(K_entry.*entry.^2+K_exit.*exit.^2+exit.^2-entry.^2);
dp_in=0.5*rho*K_in.*u.^2;
dp_out=0.5*rho*K_out.*out.^2;
residual=dp_in(2:end)+dp_out(2:end)+dp_channel(2:end)-dp_channel(1:end-1);

% Differentiate the same residual with friction/local coefficients frozen.
dch=area_in_channel*(2*channel_quadratic.*average+channel_linear ...
    +rho*(K_entry.*entry+K_exit.*exit+exit-entry));
dman=rho*(K_in.*u+K_out.*out*area_in_out);
i=(1:n-1)';
J=sparse([i;i;i(1:end-1)],[i;i+1;i(1:end-1)+2], ...
    [-dch(1:end-1);dman(2:end)+dch(2:end)+dch(1:end-1);-dch(2:end-1)],n-1,n);
end
