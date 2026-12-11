function b = thermal_shared_coolant(T_in_K,m_dot_kg_s,enabled)
%THERMAL_SHARED_COOLANT WEG properties frozen at the explicit system inlet.
% T_in_K: positive scalar K; m_dot_kg_s: N+1 positive branch mass flows kg/s;
% enabled: scalar logical, false explicitly closes heat exchange, not flow.
% Returns b with scalar SI properties and column flows, no hydraulic call,
% state update, globals or I/O. Nonfinite properties/zero/reverse flow fail.
validateattributes(T_in_K,{'double'},{'scalar','real','finite','positive'});
validateattributes(m_dot_kg_s,{'double'},{'vector','real','finite','positive'});
validateattributes(enabled,{'logical'},{'scalar'});
b.T_in_K = T_in_K; b.m_dot_kg_s = m_dot_kg_s(:); b.enabled = enabled;
b.rho_kg_m3 = physical_par_weg(T_in_K,1);
b.cp_J_kgK = physical_par_weg(T_in_K,2);
b.k_W_mK = physical_par_weg(T_in_K,3);
b.mu_Pa_s = physical_par_weg(T_in_K,4);
validateattributes([b.rho_kg_m3 b.cp_J_kgK b.k_W_mK b.mu_Pa_s], ...
    {'double'},{'real','finite','positive'});
b.property_source = 'physical_par_weg at system inlet; unchanged table';
end
