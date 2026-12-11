function port = wet_performance_port(c,P_pre_Pa,m_entry_kg_s,q_kg_s,T_K)
%WET_PERFORMANCE_PORT Map preserved composition to N performance inlets.
% c scalar composition; N-by-1 absolute P Pa, forward entry kg/s, T K;
% q scalar reaction consumption kg/s. Output N-by-1 p Pa, C mol/m3, RH,
% stoichiometry and entry flow. R=8.314 is the existing performance constant.
% No clipping or physical-time update. Supersaturation is recorded, not fixed.
validateattributes(P_pre_Pa,{'numeric'},{'vector','real','finite','positive'});
validateattributes(T_K,{'numeric'},{'vector','numel',numel(P_pre_Pa),'real','finite','positive'});
validateattributes(m_entry_kg_s,{'numeric'},{'vector','numel',numel(P_pre_Pa),'real','finite','nonnegative'});
P=P_pre_Pa(:); T=T_K(:); m=m_entry_kg_s(:);
if q_kg_s==0, st=inf(size(m)); else, st=c.Y_reactant*m/q_kg_s; end
pw=c.y_water*P; pr=c.y_reactant*P; rh=pw./pemfc_stage1_saturation_pressure(T);
port=struct('P_pre_abs_Pa',P,'stoich_cell',st,'m_dot_entry_kg_s',m, ...
    'RH_in',c.RH_in,'composition',c,'p_water_Pa',pw,'p_reactant_Pa',pr, ...
    'C_water_mol_m3',pw./(8.314*T),'C_reactant_mol_m3',pr./(8.314*T), ...
    'RH_local',rh,'supersaturated',rh>1);
end
