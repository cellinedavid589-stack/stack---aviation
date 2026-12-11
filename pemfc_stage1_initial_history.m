function hist = pemfc_stage1_initial_history(state)
%PEMFC_STAGE1_INITIAL_HISTORY Peripheral t=0 legacy history view.
% Input explicit accepted state. Output row-by-space P(Pa), Q(kg/s), V(V),
% T(K), CCL and diagnostic arrays. No solver calls or global reads.
% 历史数组只保存时间序列诊断；完整可恢复状态仍在 state 中。
hist.t = state.t;
hist.V = state.elec.V(:).';
hist.T_mea = state.thermal.T_mea(:).';
hist.T_cell = state.thermal.T_cell;
hist.ccl = initialize_transient_ccl_history(state);
hist.metrics = struct([]);
if state.options.save_full_state
    hist.air.P_nodes = state.air.P_nodes(:).';
    hist.air.Q_edges = state.air.Q_edges(:).';
    hist.hyd.P_nodes = state.hyd.P_nodes(:).';
    hist.hyd.Q_edges = state.hyd.Q_edges(:).';
end
hist.air.P_cell = state.mapping.air.P_cell(:).';
hist.air.Q_entry = state.mapping.air.Q_entry(:).';
hist.air.Q_exit = state.mapping.air.Q_exit(:).';
hist.hyd.P_cell = state.mapping.hyd.P_cell(:).';
hist.hyd.Q_entry = state.mapping.hyd.Q_entry(:).';
hist.hyd.Q_exit = state.mapping.hyd.Q_exit(:).';
hist.coolant.m_cell = state.coolant.m_cell(:).';
hist.boundary.air = state.boundary.air;
hist.boundary.hyd = state.boundary.hyd;
hist.solver = struct([]);
hist.timing_init = state.timing.init;
hist.timing_step = {};
hist.diagnostics_init = state.diagnostics.initial;
hist.diagnostics_step = {};
end

