function b = pemfc_stage1_inlet_boundary(b,p)
%PEMFC_STAGE1_INLET_BOUNDARY Attach once-per-step inlet composition (SI).
% b scalar boundary, p shared/flow parameters with optional inlet_mode.
% Returned b adds two small composition structs; legacy path unchanged.
if isfield(p,'inlet_mode') && strcmp(p.inlet_mode,'unified_composition')
    for side={'air','hyd'}
        s=side{1}; v=b.(s);
        b.(s).composition=wet_inlet_composition(s,v.P_in_abs_Pa,v.T_in_K,v.RH_in);
        if p.single_stack
            % Topology is supplied by flow parameters, not by wet chemistry.
            b.(s).composition.network_cell_multiplier=1;
        end
    end
end
end
