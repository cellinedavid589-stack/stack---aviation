function c = wet_inlet_composition(side,P_Pa,T_K,RH)
%WET_INLET_COMPOSITION Single source for prescribed single-phase wet inlet.
% side 'air'/'hyd'; scalar absolute P (Pa), T (K), RH (fraction).
% c: scalar struct; species-ordered row vectors y_mol/Y_mass (dimensionless),
% molar masses kg/mol, source P/T/RH and water partial pressure Pa.
% No solid temperature, state/cache/global or I/O. Invalid domain throws;
% no clipping, condensation or new gas-property feedback is introduced.
validateattributes(P_Pa,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(T_K,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(RH,{'numeric'},{'scalar','real','finite','>=',0,'<=',1});
pw=RH*pemfc_stage1_saturation_pressure(T_K); yw=pw/P_Pa;
if ~isreal(yw) || ~isfinite(yw) || yw<0 || yw>=1
    error('WetInlet:InvalidComposition','Water mole fraction must lie in [0,1).');
end
switch side
    case 'air'
        species={'O2','N2','H2O'}; M=[0.032 0.02802 0.01802];
        y=[0.21*(1-yw) 0.79*(1-yw) yw]; electrons=4; multiplier=2;
    case {'hyd','hydrogen'}
        species={'H2','H2O'}; M=[0.002 0.01802];
        y=[1-yw yw]; electrons=2; multiplier=1;
    otherwise
        error('WetInlet:Side','side must be air or hyd/hydrogen.');
end
mass=y.*M; Y=mass/sum(mass);
c=struct('mode','unified_composition','species',{species}, ...
    'y_mol',y,'Y_mass',Y,'M_kg_mol',M,'p_water_in_Pa',pw, ...
    'P_in_abs_Pa',P_Pa,'T_in_K',T_K,'RH_in',RH, ...
    'y_reactant',y(1),'y_water',yw,'Y_reactant',Y(1), ...
    'electrons_per_reactant',electrons,'network_cell_multiplier',multiplier, ...
    'F_flow_C_mol',96485.3383,'M_mixture_kg_mol',sum(mass));
end
