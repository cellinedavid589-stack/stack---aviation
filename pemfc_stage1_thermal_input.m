function in = pemfc_stage1_thermal_input(flow,b,x,V_predict_V)
%PEMFC_STAGE1_THERMAL_INPUT Select original whole-stack thermal inputs in SI.
% flow: current gas mapping/coolant outputs; b: system inlet boundary;
% x: predictor exchange (old temperature Psat); V_predict_V: N-by-1 V.
% Output is independent of performance cache and gas network storage.
in = struct('j_A_m2',b.j_A_m2,'V_for_heat_V',V_predict_V(:), ...
    'P_sat_legacy_Pa',x.P_sat_Pa,'T_air_in_K',b.air.T_in_K, ...
    'T_hyd_in_K',b.hyd.T_in_K,'T_coolant_in_K',b.coolant.T_in_K);
for side = {'air','hyd'}
    s = side{1}; m = flow.(s).mapping;
    in.(s) = struct('P_pre_abs_Pa',m.P_pre(:), ...
        'm_dot_entry_kg_s',m.Q_entry(:),'m_dot_in_manifold_kg_s',m.Q_inlet(:));
end
in.coolant = flow.coolant;
end
