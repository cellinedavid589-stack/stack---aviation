function [q_h2, q_h2o, rates] = compute_hyd_reaction_rates(i_current_value)
%COMPUTE_HYD_REACTION_RATES Return single-cell anode reaction mass rates.
%
% q_h2 is the hydrogen consumption rate. q_h2o is returned only for solver
% interface compatibility; this anode flow model does not add water as a
% continuity source term.

global A_act

F = 96485.3383;
MOL_h2 = 2;

q_h2 = i_current_value * A_act * MOL_h2 / 2000 / F;
q_h2o = 0;

rates.q_h2 = q_h2;
rates.q_h2o = q_h2o;
rates.F = F;
rates.MOL_h2 = MOL_h2;
end
