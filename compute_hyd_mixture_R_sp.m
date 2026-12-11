function [R_sp, props] = compute_hyd_mixture_R_sp(P_ref)
%COMPUTE_HYD_MIXTURE_R_SP Specific gas constant for inlet humid hydrogen.

global RH_anode P_sat_in

Rg = 8314;
MOL_h2 = 2;
MOL_h2o = 18.02;

P_vap = RH_anode * P_sat_in;
P_g = max(P_ref - P_vap, eps);
P_mix = max(P_ref, eps);
MOL_mix = (MOL_h2 * P_g + MOL_h2o * P_vap) / P_mix;
R_sp = Rg / MOL_mix;

props.Rg = Rg;
props.MOL_h2 = MOL_h2;
props.MOL_h2o = MOL_h2o;
props.MOL_mix = MOL_mix;
props.P_g = P_g;
props.P_vap = P_vap;
props.P_ref = P_ref;
end
