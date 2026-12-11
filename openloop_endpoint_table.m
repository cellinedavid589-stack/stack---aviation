function rows=openloop_endpoint_table(identity,endpoints)
%OPENLOOP_ENDPOINT_TABLE Long-form per-cell committed mission metrics (SI).
% Each row has case/group/global cell, mission and lifetime; no averaging.
nc=numel(identity.cell_ids); nr=nc*numel(endpoints);
rows=table(repmat(string(identity.case_alias),nr,1), ...
    repmat(identity.group_index,nr,1),repmat(identity.cell_ids(:),numel(endpoints),1), ...
    repelem([endpoints.mission_index].',nc),repelem([endpoints.life_time_s].',nc), ...
    'VariableNames',{'case_alias','group_index','cell_id','mission','life_time_s'});
for name={'ECSA_retention','GSA','GSA0','Pt_mass_retention','Pt_mol_solid','Pt_mol_solution', ...
        'mean_diameter','mass_balance_error','max_theta'}
    values=zeros(nr,1);
    for k=1:numel(endpoints), values((k-1)*nc+(1:nc))=endpoints(k).(name{1}); end
    rows.(name{1})=values;
end
end
