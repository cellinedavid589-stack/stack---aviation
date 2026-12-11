function [res,s,a]=pemfc_water_channel_residual(x,b,g,m,channel)
%PEMFC_WATER_CHANNEL_RESIDUAL 18 simultaneous MEA/well-mixed channel equations.
% x(1:16): local water coordinates; x(17:18): c/a channel C/Csat.
% b/g/m: SI local water inputs; channel: 1x2 structs using the equilibrium
% outlet interface (c/a). Each channel T/P must equal the prescribed MEA T
% and side pressure (checked by the steady entry). All flux rows are scaled
% by max(j/(2F),1e-3); channel mol/s rows also divide by active area.
% Trial total water may be negative: min(W,capacity) is continued algebraically
% for Newton only. Final channel supply/domain must be valid for acceptance.
% No globals, physical-time advance, state substitution or I/O. Doc 59.
cs=pemfc_stage1_saturation_pressure(b.T_K)/(m.R_J_mol_K*b.T_K);
b.C_channel_c_mol_m3=cs*x(17); b.C_channel_a_mol_m3=cs*x(18);
[rw,s,a]=pemfc_water_flux_residual(x(1:16),b,g,m,nargout>=3);
rc=zeros(2,1); concentration=cs*x(17:18);
for side=1:2
    c=channel(side); dry=sum(c.n_dry_in_mol_s-c.n_dry_consumed_mol_s);
    water=c.n_vapor_in_mol_s+c.n_liquid_in_mol_s+g.A_act_m2* ...
        (a.vapor_out_mol_m2_s(side)+a.liquid_out_mol_m2_s(side));
    ps=cs*m.R_J_mol_K*b.T_K;
    if c.P_Pa>ps, capacity=dry*ps/(c.P_Pa-ps); else, capacity=Inf; end
    vapor_eq=min(water,capacity);
    y=concentration(side)*m.R_J_mol_K*c.T_K/c.P_Pa;
    vapor_guess=dry*y/(1-y);
    rc(side)=(vapor_guess-vapor_eq)/(g.A_act_m2*a.flux_scale_mol_m2_s);
end
res=[rw;rc];
if nargout<3, return; end
p=struct('A_act_m2',g.A_act_m2,'R_J_mol_K',m.R_J_mol_K,'h_fg_J_mol',m.h_fg_J_mol);
a.channel=cell(1,2); a.channel_diagnostics=cell(1,2); a.channel_inputs=channel;
net_out=NaN(1,2);
for side=1:2
    flux=struct('N_vapor_mol_m2_s',a.vapor_out_mol_m2_s(side), ...
        'N_liquid_mol_m2_s',a.liquid_out_mol_m2_s(side));
    [o,d]=pemfc_channel_water_equilibrium(channel(side),flux,p);
    a.channel{side}=o; a.channel_diagnostics{side}=d;
    if d.valid
        net_out(side)=o.n_vapor_out_mol_s+o.n_liquid_out_mol_s ...
            -channel(side).n_vapor_in_mol_s-channel(side).n_liquid_in_mol_s;
    end
end
a.channel_residual_mol_s=rc.'*g.A_act_m2*a.flux_scale_mol_m2_s;
a.full_cell_water_balance_mol_s=sum(net_out)-g.A_act_m2*a.generation_mol_m2_s;
a.boundary_model='well_mixed_equilibrium_20261211';
end
