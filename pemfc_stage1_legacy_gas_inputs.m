function pemfc_stage1_legacy_gas_inputs(b,reference,p)
%PEMFC_STAGE1_LEGACY_GAS_INPUTS Inject the named old gas dependencies.
% b is the new SI boundary; reference is the preceding accepted T_mean_K
% and P_sat_Pa (initial values during initialization). p is flow geometry.
% Writes only geometry, current/RH/target stoichiometry and old thermal
% reference globals. Never derives the thermal reference from a global.
pemfc_stage1_legacy_geometry(p);
global i_current RH_cathode RH_anode Stoich_air_in Stoich_hyd_in T_cell P_sat_in
i_current = b.j_A_m2;
RH_cathode = b.air.RH_in; RH_anode = b.hyd.RH_in;
Stoich_air_in = b.air.stoich_target; Stoich_hyd_in = b.hyd.stoich_target;
T_cell = reference.T_mean_K; P_sat_in = reference.P_sat_Pa;
end
