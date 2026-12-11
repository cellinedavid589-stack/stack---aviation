function c=pemfc_channel_inlet_from_port(side,port,index,T_K,I_A,m)
%PEMFC_CHANNEL_INLET_FROM_PORT Convert a performance port to molar gas input.
% side: 'air' or 'hyd'; port: P_pre_abs_Pa, stoich_cell, RH_in and optional
% composition + m_dot_entry_kg_s. index selects a cell; T_K is the explicit
% isothermal channel temperature, I_A is cell current. m: F and R constants.
% c: equilibrium-channel input with dry species [O2 N2] or H2, water vapor,
% optional n_liquid_entry_mol_s (otherwise prescribed vapor-only inlet), and
% reaction consumption in mol/s. Real mass flow/composition takes precedence;
% without it, positive-current stoichiometry defines inlet reactant flow.
% No hidden topology multiplier, global state, clipping, thermal update or I/O.
if strcmp(side,'air')
    electrons=4; dry_fraction=[.21 .79]; masses=[.032 .02802 .01802];
elseif strcmp(side,'hyd')
    electrons=2; dry_fraction=1; masses=[.002 .01802];
else
    error('PEMFCWater:Side','Expected air or hyd.');
end
P=port.P_pre_abs_Pa(index); consumption=I_A/(electrons*m.F_C_mol);
if isfield(port,'composition')
    y=port.composition.y_mol; masses=port.composition.M_kg_mol;
else
    yw=port.RH_in*pemfc_stage1_saturation_pressure(T_K)/P;
    assert(yw>=0 && yw<1,'PEMFCWater:InletComposition','Invalid water mole fraction.');
    y=[(1-yw)*dry_fraction yw];
end
validateattributes(y,{'double'},{'row','numel',numel(dry_fraction)+1,'real','finite','nonnegative'});
validateattributes(masses,{'double'},{'size',size(y),'real','finite','positive'});
assert(abs(sum(y)-1)<1e-12,'PEMFCWater:InletComposition','Gas mole fractions must sum to one.');
if isfield(port,'m_dot_entry_kg_s')
    total=port.m_dot_entry_kg_s(index)/sum(y.*masses);
    origin='mass_flow_and_composition';
else
    assert(I_A>0 && isfinite(port.stoich_cell(index)) && y(1)>0, ...
        'PEMFCWater:InletFlow','Explicit inlet mass flow is required at zero current.');
    total=port.stoich_cell(index)*consumption/y(1);
    origin='stoichiometry_and_composition';
end
gas=total*y; liquid=0;
if isfield(port,'n_liquid_entry_mol_s'), liquid=port.n_liquid_entry_mol_s(index); end
used=zeros(size(gas(1:end-1))); used(1)=consumption;
c=struct('T_K',T_K,'P_Pa',P,'n_dry_in_mol_s',gas(1:end-1), ...
    'n_dry_consumed_mol_s',used,'n_vapor_in_mol_s',gas(end), ...
    'n_liquid_in_mol_s',liquid,'inlet_flow_source',origin);
end
