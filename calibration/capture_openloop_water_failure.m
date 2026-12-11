function point=capture_openloop_water_failure(cell_id,output_dir,T_K)
%CAPTURE_OPENLOOP_WATER_FAILURE Preserve an existing failed Output_V cell.
% Diagnostic peripheral: reads existing legacy globals immediately after a
% water failure, before another model call. No parameter/global mutations.
% cell_id global stack index; output_dir optional MAT output directory.
% Returns explicit SI boundary, geometry, material, initial guess and an
% independent rerun with the same numerical options. Not a recovery path.
global P_sat C_sat i_current P_inlet_air P_inlet_hyd C_vap_in_c C_vap_in_a
global thick por A_in A_gdl dh Farad R_gas P0 Rho_l MW_w rho_m EW
global K_MEM K0 theta Kvl Klv Kvd Sh Pl_all C_vap lamda_all Output_V_options
assert(~isempty(C_sat)&&cell_id<=numel(C_sat),'WaterProbe:Session','No matching failed model globals.');
% T_all can be restored from an earlier cache; saturation globals are from
% the current water boundary. Prefer exact observer T_K when available.
if nargin<3, T_K=P_sat(cell_id)/R_gas/C_sat(cell_id); end
b=struct('T_K',T_K,'j_A_m2',i_current, ...
    'P_c_Pa',P_inlet_air(cell_id),'P_a_Pa',P_inlet_hyd(cell_id), ...
    'C_in_c_mol_m3',C_vap_in_c(cell_id),'C_in_a_mol_m3',C_vap_in_a(cell_id));
g=struct('L_m',thick,'porosity',por,'A_in_m2',A_in,'A_act_m2',A_gdl,'dh_m',dh);
m=struct('F_C_mol',Farad,'R_J_mol_K',R_gas,'P_ref_Pa',P0, ...
    'rho_l_kg_m3',Rho_l,'M_water_kg_mol',MW_w,'rho_ionomer_kg_m3',rho_m,'EW_kg_mol',EW, ...
    'K_mem_m2',K_MEM,'K_porous_m2',K0,'contact_angle_deg',theta, ...
    'k_cond_s',Kvl,'k_evap_s',Klv,'k_sorption_s',Kvd,'Sh',Sh);
initial=struct('Pl_all',Pl_all(cell_id,:),'C_vap',C_vap(cell_id,:),'lamda_all',lamda_all(cell_id,:));
num=struct(); if isfield(Output_V_options,'water_numerics'), num=Output_V_options.water_numerics; end
[state,diagnostics]=pemfc_water_steady(b,g,m,num,initial);
point=struct('cell_id',cell_id,'boundary',b,'geometry',g,'material',m, ...
    'numerics',num,'initial',initial,'state',state,'diagnostics',diagnostics);
if nargin>1
    if ~isfolder(output_dir), mkdir(output_dir); end
    save(fullfile(output_dir,'water_failure_point.mat'),'point');
end
fprintf('WATER_POINT cell=%d j=%.12g T=%.12g residual=%.12g reason=%s\n', ...
    cell_id,b.j_A_m2,b.T_K,diagnostics.scaled_residual_inf,diagnostics.optimizer_output.reason);
end
