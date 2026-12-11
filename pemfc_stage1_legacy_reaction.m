function rates = pemfc_stage1_legacy_reaction(j_A_m2,area_m2)
%PEMFC_STAGE1_LEGACY_REACTION Explicit adapter to unchanged reaction functions.
% Inputs scalar A/m2, m2. Output scalar single-cell consumption rates kg/s.
% Writes only the old A_act global; preserves the flow Faraday constant.
global A_act
A_act = area_m2;
[rates.q_o2,~] = compute_air_reaction_rates(j_A_m2);
[rates.q_h2,~] = compute_hyd_reaction_rates(j_A_m2);
end
