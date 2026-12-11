function [state,diagnostics]=example_water_channel()
%EXAMPLE_WATER_CHANNEL Standalone human-check case, no saved input files.
% 80 degC, 250 kPa each side, j=1 A/cm2; inlet RH=.5, air/H2 ST=2/1.5.
% Returns MEA states and phase/channel audits; prints only in this example.
% SI inputs below are explicit. No flight, calibration or state advancement.
root=fileparts(fileparts(mfilename('fullpath'))); addpath(root);
[g,m]=pemfc_water_parameters(.034925);
b=struct('T_K',353.15,'j_A_m2',10000,'P_c_Pa',250000,'P_a_Pa',250000);
air=struct('P_pre_abs_Pa',b.P_c_Pa,'stoich_cell',2,'RH_in',.5);
hyd=struct('P_pre_abs_Pa',b.P_a_Pa,'stoich_cell',1.5,'RH_in',.5);
channel=[pemfc_channel_inlet_from_port('air',air,1,b.T_K,b.j_A_m2*g.A_act_m2,m), ...
    pemfc_channel_inlet_from_port('hyd',hyd,1,b.T_K,b.j_A_m2*g.A_act_m2,m)];
[state,diagnostics]=pemfc_water_channel_steady(b,g,m,channel);
assert(diagnostics.valid,'ExampleWater:Invalid','Water/channel state did not converge.');
fprintf('lambda CCL/PEM/ACL = %.7g %.7g %.7g; residual=%.3g\n',state.lamda,diagnostics.scaled_residual_inf);
for side=1:2
    q=diagnostics.audit.channel{side};
    fprintf('side %d (1 cathode, 2 anode): RH=%.7g, vapor=%.7g mol/s, liquid=%.7g mol/s, phase heat=%.7g W\n', ...
        side,q.RH,q.n_vapor_out_mol_s,q.n_liquid_out_mol_s,q.Q_phase_W);
end
fprintf('Whole-cell water balance = %.3g mol/s\n',diagnostics.audit.full_cell_water_balance_mol_s);
end
