function [R_sp, props] = compute_air_mixture_R_sp(P_ref)
%COMPUTE_AIR_MIXTURE_R_SP Specific gas constant for inlet humid air.

global RH_cathode P_sat_in

Rg = 8314;
MOL_air = 28.97;
MOL_h2o = 18.02;

P_g = P_ref - RH_cathode * P_sat_in;
MOL_mix = (MOL_air * P_g + MOL_h2o * RH_cathode * P_sat_in) / P_ref;
R_sp = Rg / MOL_mix;

props.Rg = Rg;
props.MOL_air = MOL_air;
props.MOL_h2o = MOL_h2o;
props.MOL_mix = MOL_mix;
props.P_g = P_g;
props.P_ref = P_ref;
end
