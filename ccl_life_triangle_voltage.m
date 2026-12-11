function V = ccl_life_triangle_voltage(t, V_low, V_high, scan_rate)
%CCL_LIFE_TRIANGLE_VOLTAGE Triangular AST voltage in V vs. RHE.

t_half = (V_high - V_low) / scan_rate;
t_period = 2 * t_half;
t_mod = mod(t, t_period);

V = zeros(size(t_mod));
rising = t_mod <= t_half;
V(rising) = V_low + scan_rate .* t_mod(rising);
V(~rising) = V_high - scan_rate .* (t_mod(~rising) - t_half);
V = min(max(V, V_low), V_high);
end
