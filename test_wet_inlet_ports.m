function report = test_wet_inlet_ports()
%TEST_WET_INLET_PORTS Independent inlet arithmetic and port consistency.
% No gas network or physical validation; returns actual numerical errors.
a=wet_inlet_composition('air',250e3,348.15,1);
h=wet_inlet_composition('hyd',270e3,348.15,1);
a80=wet_inlet_composition('air',250e3,353.15,1);
h80=wet_inlet_composition('hyd',270e3,353.15,1);
report.example=[a.p_water_in_Pa a.y_water h.y_water a.Y_reactant h.Y_reactant; ...
    a80.p_water_in_Pa a80.y_water h80.y_water a80.Y_reactant h80.Y_reactant];
report.reinterpreted_stoich=1.6*[a80.Y_reactant/a.Y_reactant h80.Y_reactant/h.Y_reactant];
[ma,da]=wet_inlet_target(a,1e4,1.6,350,.034925);
[mh,dh]=wet_inlet_target(h,1e4,1.6,350,.034925);
[oldma,~]=compute_target_inlet_mass_flow('air',1e4,250e3,348.15,1,1.6,350,.034925);
report.air_molar_mass_only_delta_kg_s=ma-oldma;
report.air_molar_mass_only_relative=ma/oldma-1;
report.dry_air_molar_mass_kg_mol=.21*.032+.79*.02802;
report.network_multipliers=[da.network_cell_multiplier dh.network_cell_multiplier];
assert(isequal(report.network_multipliers,[2 1]));
in.air=wet_performance_port(a,[250e3;240e3],repmat(ma/700,2,1),da.reactant_consumption_per_cell_kg_s,[348.15;353.15]);
in.hyd=wet_performance_port(h,[270e3;260e3],repmat(mh/350,2,1),dh.reactant_consumption_per_cell_kg_s,[348.15;353.15]);
alt=wet_performance_port(a,[250e3;240e3],repmat(ma/700,2,1),da.reactant_consumption_per_cell_kg_s,[360;365]);
assert(isequal(in.air.stoich_cell,alt.stoich_cell));
report.temperature_only_stoich_difference=max(abs(in.air.stoich_cell-alt.stoich_cell));
report.local_RH=in.air.RH_local;
[~,nd]=compute_nernst_partial_pressures([],[],[],[],[],101325,in);
report.nernst_port_difference_Pa=max(abs([nd.p_H2_inlet-in.hyd.p_reactant_Pa;nd.p_O2_inlet-in.air.p_reactant_Pa]));
report.concentration_port_difference_Pa=max(abs(in.air.C_water_mol_m3.*8.314.*[348.15;353.15]-in.air.p_water_Pa));
assert(nd.valid);
in.hyd.p_reactant_Pa(1)=0;
[~,nd]=compute_nernst_partial_pressures([],[],[],[],[],101325,in);
assert(~nd.valid);
caught=false;
try
    wet_inlet_composition('air',1e3,348.15,1);
catch ex
    caught=strcmp(ex.identifier,'WetInlet:InvalidComposition');
end
assert(caught); report.invalid_composition_rejected=caught;
end
