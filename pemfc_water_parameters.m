function [g,m]=pemfc_water_parameters(A_act_m2)
%PEMFC_WATER_PARAMETERS Nominal geometry/materials for the local water model.
% A_act_m2: positive scalar active area, m2. g: explicit SI water geometry;
% m: material constants/rates. c/a means cathode/anode. Exchange area is the
% channel-facing GDL projection; land/distributor transport is not resolved.
% These inherited material values and Sh are not a new calibration (doc 59).
% No globals, state, output or I/O. Invalid active area throws.
validateattributes(A_act_m2,{'double'},{'scalar','real','finite','positive'});
g=struct('A_act_m2',A_act_m2,'L_m',[195e-6 20e-6 10e-6 50.8e-6], ...
    'porosity',[.6 .4 .3],'channel_count',115,'channel_length_m',.254, ...
    'channel_width_m',.5e-3,'channel_height_m',.4e-3,'dh_m',4.45e-4);
g.A_flow_c_m2=g.channel_count*g.channel_width_m*g.channel_height_m;
g.A_flow_a_m2=g.A_flow_c_m2;
g.A_exchange_c_m2=g.channel_count*g.channel_width_m*g.channel_length_m;
g.A_exchange_a_m2=g.A_exchange_c_m2;
m=struct('F_C_mol',96487,'R_J_mol_K',8.314,'P_ref_Pa',101325, ...
    'rho_l_kg_m3',971.8,'M_water_kg_mol',.018,'rho_ionomer_kg_m3',1980, ...
    'EW_kg_mol',1.1,'K_mem_m2',2e-20,'K_porous_m2',[2e-12 1e-12 1e-13], ...
    'contact_angle_deg',[120 115 100],'k_cond_s',100,'k_evap_s',100, ...
    'k_sorption_s',1.3,'Sh',4.86,'h_fg_J_mol',40650);
end
