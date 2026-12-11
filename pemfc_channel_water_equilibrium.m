function [out,d]=pemfc_channel_water_equilibrium(in,flux,p)
%PEMFC_CHANNEL_WATER_EQUILIBRIUM One-side steady gas/liquid outlet balance.
% in: scalar struct, T_K/P_Pa (positive), n_dry_in_mol_s (1xK nonnegative,
% non-water species), n_vapor_in_mol_s/n_liquid_in_mol_s (scalar >=0),
% n_dry_consumed_mol_s (1xK >=0). Reaction consumption is explicit.
% flux: N_vapor_mol_m2_s/N_liquid_mol_m2_s, signed MEA -> channel.
% p: A_act_m2, R_J_mol_K, h_fg_J_mol, all positive scalars.
% out: dry/vapor/liquid outlet mol/s, gas mole fractions, p_water Pa,
% C_vapor mol/m3, RH, net condensation mol/s, phase heat W (positive release).
% d.valid checks supply; invalid supply gives out=[] and a reason, never
% clips negative water or reaction-starved species into an accepted state.
% Equilibrium at prescribed T/P; all liquid leaves the chosen outlet, no
% storage/contact/pressure feedback. Outlet is NOT a representative MEA
% boundary unless a separate mixing/along-channel model declares it so.
% No globals, state, files, plotting or printing. Doc 59.
validateattributes([in.T_K in.P_Pa p.A_act_m2 p.R_J_mol_K p.h_fg_J_mol], ...
    {'double'},{'real','finite','positive'});
validateattributes(in.n_dry_in_mol_s,{'double'},{'row','real','finite','nonnegative'});
validateattributes(in.n_dry_consumed_mol_s,{'double'}, ...
    {'size',size(in.n_dry_in_mol_s),'real','finite','nonnegative'});
validateattributes([in.n_vapor_in_mol_s in.n_liquid_in_mol_s], ...
    {'double'},{'real','finite','nonnegative'});
validateattributes([flux.N_vapor_mol_m2_s flux.N_liquid_mol_m2_s], ...
    {'double'},{'real','finite'});
dry=in.n_dry_in_mol_s-in.n_dry_consumed_mol_s;
v_available=in.n_vapor_in_mol_s+p.A_act_m2*flux.N_vapor_mol_m2_s;
l_available=in.n_liquid_in_mol_s+p.A_act_m2*flux.N_liquid_mol_m2_s;
water=v_available+l_available;
out=[]; d=struct('valid',false,'reason','unresolved','dry_out_mol_s',dry, ...
    'water_available_mol_s',water);
if any(dry<0), d.reason='reactant_supply'; return; end
if sum(dry)<=0, d.reason='no_forward_dry_gas'; return; end
if water<0, d.reason='water_supply'; return; end
ps=pemfc_stage1_saturation_pressure(in.T_K);
if in.P_Pa>ps, capacity=sum(dry)*ps/(in.P_Pa-ps); else, capacity=Inf; end
vapor=min(water,capacity); liquid=water-vapor;
condensation=v_available-vapor;
gas=[dry vapor]; y=gas/sum(gas); pw=y(end)*in.P_Pa;
out=struct('n_dry_out_mol_s',dry,'n_vapor_out_mol_s',vapor, ...
    'n_liquid_out_mol_s',liquid,'gas_y_mol',y,'p_water_Pa',pw, ...
    'C_vapor_mol_m3',pw/(p.R_J_mol_K*in.T_K),'RH',pw/ps, ...
    'R_condensation_mol_s',condensation,'Q_phase_W',p.h_fg_J_mol*condensation, ...
    'T_K',in.T_K,'P_Pa',in.P_Pa,'saturation_capacity_mol_s',capacity);
d.valid=true; d.reason='equilibrium_outlet';
d.vapor_balance_mol_s=v_available-condensation-vapor;
d.liquid_balance_mol_s=l_available+condensation-liquid;
d.total_water_balance_mol_s=water-vapor-liquid;
d.dry_balance_mol_s=in.n_dry_in_mol_s-in.n_dry_consumed_mol_s-dry;
d.phase_heat_balance_W=out.Q_phase_W-p.h_fg_J_mol*condensation;
end
