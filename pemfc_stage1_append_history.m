function hist = pemfc_stage1_append_history(hist, state, metrics, row)
%PEMFC_STAGE1_APPEND_HISTORY Append one accepted legacy-compatible observation.
% hist: time-by-space arrays; state/metrics: explicit accepted observation;
% row: positive integer. P Pa, Q kg/s, V V, T K; old metrics retain their
% named legacy units. Only the returned history is updated; no I/O/solver.
% hist 保存时间序列；state 保存当前步完整状态。两者分开便于后处理和调试。
hist.t(row, 1) = state.t;
hist.V(row, :) = state.elec.V(:).';
hist.T_mea(row, :) = state.thermal.T_mea(:).';
hist.T_cell(row, 1) = state.thermal.T_cell;
hist.ccl = append_transient_ccl_history(hist.ccl,state,row);
hist.metrics(row) = metrics;
if state.options.save_full_state
    hist.air.P_nodes(row, :) = state.air.P_nodes(:).';
    hist.air.Q_edges(row, :) = state.air.Q_edges(:).';
    hist.hyd.P_nodes(row, :) = state.hyd.P_nodes(:).';
    hist.hyd.Q_edges(row, :) = state.hyd.Q_edges(:).';
end
hist.air.P_cell(row, :) = state.mapping.air.P_cell(:).';
hist.air.Q_entry(row, :) = state.mapping.air.Q_entry(:).';
hist.air.Q_exit(row, :) = state.mapping.air.Q_exit(:).';
hist.hyd.P_cell(row, :) = state.mapping.hyd.P_cell(:).';
hist.hyd.Q_entry(row, :) = state.mapping.hyd.Q_entry(:).';
hist.hyd.Q_exit(row, :) = state.mapping.hyd.Q_exit(:).';
hist.coolant.m_cell(row, :) = state.coolant.m_cell(:).';
hist.boundary.air(row) = state.boundary.air;
hist.boundary.hyd(row) = state.boundary.hyd;
hist.solver(row).air = state.solver.air;
hist.solver(row).hyd = state.solver.hyd;
hist.solver(row).coolant = state.solver.coolant;
if isfield(state, 'timing') && isfield(state.timing, 'last_step')
    hist.timing_step{row - 1, 1} = state.timing.last_step;
end
if isfield(state, 'diagnostics') && isfield(state.diagnostics, 'last_step')
    hist.diagnostics_step{row - 1, 1} = state.diagnostics.last_step;
end
end

