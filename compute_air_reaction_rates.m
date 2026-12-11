function [q_o2, q_h2o, rates] = compute_air_reaction_rates(i_current_value)
%COMPUTE_AIR_REACTION_RATES Return single-cell cathode reaction mass rates.
%
% q_o2 is the oxygen consumption rate. q_h2o is kept for pressure-drop
% correlations; current step-1 continuity equations do not add it as a
% mass source.

global A_act

F = 96485.3383;
MOL_o2 = 32;
MOL_h2o = 18.02;

q_o2 = i_current_value * A_act * MOL_o2 / 4000 / F;
q_h2o = i_current_value * A_act * MOL_h2o / 2000 / F;

rates.q_o2 = q_o2;
rates.q_h2o = q_h2o;
rates.F = F;
rates.MOL_o2 = MOL_o2;
rates.MOL_h2o = MOL_h2o;
end
