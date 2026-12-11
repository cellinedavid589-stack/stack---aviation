function view=read_ccl_openloop_observation_v1(run_dir,case_id,mission_index,mission_time_s)
%READ_CCL_OPENLOOP_OBSERVATION_V1 Query one exact saved flight time (SI).
% Uses completed per-mission observations, or an exact matching latest live
% snapshot. No interpolation and no mixing latest times from different jobs.
% Returns 350 rows with NaN for unavailable cells, coverage/committed masks,
% and membrane-to-gas layer fields. Current-cycle older points become
% queryable after that mission commits; only its latest snapshot is live.
openloop_setup(); m=openloop_manifest(run_dir); [~,c]=openloop_case_catalog(case_id);
assert(isscalar(c),'OpenLoop:Case','Select one case.');
validateattributes(mission_index,{'numeric'},{'scalar','integer','>=',1,'<=',m.n_missions});
[bundle,im]=openloop_load_input(run_dir,c,m);
[~,indices]=ccl_life_observation_options(struct('sample_dt_s',m.observation_dt_s),(0:m.duration_s).',1:350);
assert(isscalar(mission_time_s)&&ismember(mission_time_s,indices-1), ...
    'OpenLoop:ObservationTime','Select an actual saved observation time.');
view=struct('case_alias',m.cases(c).alias,'mission_index',mission_index,'mission_time_s',mission_time_s, ...
    'life_time_s',(mission_index-1)*m.duration_s+mission_time_s,'mode',m.mode, ...
    'feedback_enabled',false,'cell_ids',(1:350).','available',false(350,1),'committed',false(350,1), ...
    'ECSA_retention',nan(350,1),'Pt_mass_retention',nan(350,1),'mean_diameter',nan(350,1), ...
    'area_retention_layers',nan(350,10),'cPt_layers_mol_m3',nan(350,10), ...
    'layer_order','membrane_to_gas');
for g=1:7
    [identity,folder]=openloop_shard_identity(run_dir,(g-1)*4+c-1,m,im);
    cp=openloop_read_checkpoint(folder,identity,bundle.life_parameters,bundle.initial_state);
    snapshot=[]; committed=false;
    if ~isempty(cp)&&cp.completed_mission>=mission_index
        data=load(fullfile(folder,sprintf('observations_mission_%04d.mat',mission_index)),'observation');
        o=data.observation;
        assert(isequaln(o.identity,identity)&&o.mission_index==mission_index,'OpenLoop:ObservationIdentity','Wrong observation file.');
        hit=find([o.snapshots.mission_time_s]==mission_time_s);
        assert(numel(hit)==1,'OpenLoop:ObservationCoverage','Missing/duplicate observation.');
        snapshot=o.snapshots(hit); committed=true;
    elseif isfile(fullfile(folder,'progress.mat'))
        data=load(fullfile(folder,'progress.mat'),'progress'); q=data.progress;
        assert(isequaln(q.identity,identity),'OpenLoop:ProgressIdentity','Wrong progress identity.');
        if q.snapshot.mission_index==mission_index&&q.snapshot.mission_time_s==mission_time_s
            snapshot=q.snapshot;
        end
    end
    if isempty(snapshot), continue; end
    ids=identity.cell_ids;
    assert(isequal(snapshot.cell_ids(:).',ids)&&snapshot.life_time_s==view.life_time_s, ...
        'OpenLoop:ObservationIdentity','Snapshot has wrong global IDs/time.');
    for name={'ECSA_retention','Pt_mass_retention','mean_diameter','area_retention_layers','cPt_layers_mol_m3'}
        view.(name{1})(ids,:)=snapshot.(name{1});
    end
    view.available(ids)=true; view.committed(ids)=committed;
end
view.n_available=nnz(view.available); view.full_stack=all(view.available);
fprintf('OPENLOOP_VIEW %s mission=%d time=%g s available=%d/350 committed=%d\n', ...
    view.case_alias,mission_index,mission_time_s,view.n_available,nnz(view.committed));
end
