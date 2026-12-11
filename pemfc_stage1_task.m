function task = pemfc_stage1_task(inputs)
%PEMFC_STAGE1_TASK Convert the legacy experiment inputs to SI task profiles.
% Input: scalar legacy inputs; only the coolant handle is in L/min.
% Output: scalar task with callable time(s) profiles, Pa(abs), K, A/m2,
% coolant m3/s, dimensionless RH/stoichiometry. Does not solve or update state.
task.j_A_m2_fn = inputs.i_current_fn;
task.air.P_in_abs_Pa_fn = inputs.P_cathode_in_fn;
task.air.RH_in_fn = inputs.RH_cathode_fn;
task.air.stoich_target_fn = inputs.Stoich_air_in_fn;
task.air.T_in_K = inputs.T_air_in;
task.hyd.P_in_abs_Pa_fn = inputs.P_anode_in_fn;
task.hyd.RH_in_fn = inputs.RH_anode_fn;
task.hyd.stoich_target_fn = inputs.Stoich_hyd_in_fn;
task.hyd.T_in_K = inputs.T_hyd_in;
q_legacy = inputs.Q_coolant_in_fn;
task.coolant.volume_flow_m3_s_fn = @(t) q_legacy(t)/60000;
task.coolant.T_in_K = inputs.T_coolant_in;
task.dt_s = inputs.dt_global;
task.t_end_s = inputs.t_end;
end
