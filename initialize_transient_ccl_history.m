function history = initialize_transient_ccl_history(state)
%INITIALIZE_TRANSIENT_CCL_HISTORY 建立所选单体的CCL时间历史。

cell_ids = state.options.ccl_history_cell_ids(:).';
history = struct('cell_ids',cell_ids);
names = fieldnames(state.elec.ccl);
for i = 1:numel(names)
    name = names{i};
    value = state.elec.ccl.(name);
    history.(name) = reshape(value(cell_ids,:),1,numel(cell_ids),size(value,2));
end
end
