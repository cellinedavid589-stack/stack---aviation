function snapshot=ccl_life_make_snapshot(states,p,e,ctx,o)
%CCL_LIFE_MAKE_SNAPSHOT Extract a common-time stack view; no I/O/state changes.
% Complete states Nc cells, p life params; e full-profile metadata.
% ctx includes run/batch/attempt, mission_index/time_s, sample_index.
% Outputs SI metrics; layer views membrane-to-gas. Selected microstate
% arrays retain native gas-to-membrane order, explicitly marked.
nc=numel(states); expected=(ctx.mission_index-1)*e.t_s(end)+ctx.mission_time_s;
assert(all(cellfun(@(s) abs(s.t-expected)<=100*eps(max(1,expected)),states)), ...
    'CCLObservation:Time','All cells must have reached the snapshot time.');
h=ccl_life_health(states,p,e.cell_ids,ctx.mission_index-1);
snapshot=ctx;
snapshot.schema_version='ccl_observation_v2'; snapshot.complete=true;
snapshot.life_time_s=expected; snapshot.forcing_hash=e.meta.forcing_hash;
snapshot.health_version_used=e.health_in.health_version;
snapshot.source_completed_mission=e.health_in.source_completed_mission;
snapshot.next_feedback_mission=ctx.end_mission;
snapshot.cell_ids=e.cell_ids; snapshot.ccl_layer_edges_m=e.ccl_layer_edges_m;
snapshot.area_retention_layers=h.cathode_area_retention;
snapshot.ECSA_factor_cell=h.ECSA_factor_cell;
snapshot.geometry_area_m2=p.geometry.A;
snapshot.mass_balance_note='Existing domain-inventory diagnostic; not a closed loss balance.';
fields={'Pt_mol_solid','Pt_mol_solution','Pt_mass_retention','mean_diameter','mass_balance_error','max_theta'};
for j=1:numel(fields), snapshot.(fields{j})=zeros(nc,1); end
snapshot.cPt_layers_mol_m3=zeros(nc,p.geometry.N);
for i=1:nc
    m=ccl_life_metrics(states{i},p);
    for j=1:numel(fields), snapshot.(fields{j})(i)=m.(fields{j}); end
    snapshot.cPt_layers_mol_m3(i,:)=flipud(states{i}.ccl.cPt).';
end
snapshot.microstate_cell_ids=[]; snapshot.microstates={};
snapshot.microstate_layer_order='gas_to_membrane';
if any(abs(o.microstate_times_s-ctx.mission_time_s)<=100*eps(max(1,e.t_s(end))))
    snapshot.microstate_cell_ids=o.microstate_cell_ids(:).';
    [~,pos]=ismember(snapshot.microstate_cell_ids,e.cell_ids);
    snapshot.microstates=cellfun(@(s) s.ccl,states(pos),'UniformOutput',false);
end
end
