function history = append_transient_ccl_history(history,state,row)
%APPEND_TRANSIENT_CCL_HISTORY 追加所选单体的CCL最终校正状态。

cell_ids = history.cell_ids;
if isempty(cell_ids)
    return;
end
names = fieldnames(state.elec.ccl);
for i = 1:numel(names)
    name = names{i};
    value = state.elec.ccl.(name);
    history.(name)(row,:,:) = reshape(value(cell_ids,:),1,numel(cell_ids),size(value,2));
end
end
