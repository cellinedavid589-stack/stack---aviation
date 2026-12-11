function [V_matrix,S_matrix,lamda,C_matrix,C_vap,T_all,diagnostics]=Post_Output_V(T_mea,inlet,water_parameters)
%POST_OUTPUT_V Diagnostic view of the same production water/electrical path.
% T_mea: Nx1 K. Optional inlet and water_parameters: same as Output_V.
% Existing legacy globals supply current/pressure/ST/area; no time advancement.
% V_matrix Nx6: V, ohmic loss, cathode/anode activation (V), electronic and
% ionic area resistances (ohm*m2). S_matrix Nx8: cathode then anode saturation.
% lamda Nx3: CCL/PEM/ACL water content. C_matrix Nx10: four cathode O2 nodes,
% CCL O2 mean, four anode H2 nodes, ACL H2 mean (mol/m3). C_vap Nx8 mol/m3;
% T_all Nx6 K. diagnostics: exact Output_V legacy electrical diagnostics.
% Uses the shared simultaneous water solver by default; failures propagate.
% Potential-field voltage diagnostics use pemfc_stage1_performance instead.
% This adapter intentionally owns no duplicate diffusion/boundary equations.
if nargin<2, inlet=[]; end
if nargin<3, water_parameters=[]; end
[~,state,diagnostics]=Output_V(T_mea,inlet,[],water_parameters);
V_matrix=diagnostics.V_matrix; C_matrix=diagnostics.C_matrix;
S_matrix=[state.s_c state.s_a];
lamda=state.lamda; C_vap=state.C_vap; T_all=state.T_all;
end
