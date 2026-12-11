function checkpoint=openloop_read_checkpoint(folder,identity,p,initial_state)
%OPENLOOP_READ_CHECKPOINT Recover highest readable committed mission file.
% Verifies source/input/global IDs, complete microstates, initial baselines
% and history coverage. Ignores temporary files and the convenience latest
% copy. Unreadable files may fall back with warning; identity/state errors
% throw, never silently reset or mix histories. Empty if none committed.
checkpoint=[]; files=dir(fullfile(folder,'checkpoint_mission_*.mat'));
if isempty(files), return; end
numbers=zeros(numel(files),1);
for k=1:numel(files)
    token=regexp(files(k).name,'^checkpoint_mission_(\d{4})\.mat$','tokens','once');
    assert(~isempty(token),'OpenLoop:CheckpointName','Unexpected checkpoint file.');
    numbers(k)=str2double(token{1});
end
[~,order]=sort(numbers,'descend');
for k=order(:).'
    path=fullfile(folder,files(k).name);
    try
        loaded=load(path,'checkpoint');
    catch ME
        warning('OpenLoop:CheckpointUnreadable','Skipping unreadable %s: %s',path,ME.message);
        continue;
    end
    assert(isfield(loaded,'checkpoint'),'OpenLoop:Checkpoint','Missing checkpoint variable.');
    c=loaded.checkpoint;
    assert(strcmp(c.schema_version,'ccl_openloop_checkpoint_v1') && isequaln(c.identity,identity), ...
        'OpenLoop:CheckpointIdentity','Checkpoint belongs to different input/settings/source/group.');
    m=c.completed_mission;
    assert(m==numbers(k) && m>=0 && m<=identity.target_missions && ...
        numel(c.states)==numel(identity.cell_ids) && numel(c.endpoints)==m+1, ...
        'OpenLoop:CheckpointCoverage','Incomplete checkpoint state/history coverage.');
    for i=1:numel(c.states)
        assert(isequaln(c.states{i}.initial,initial_state.initial),'OpenLoop:Baseline','Initial Pt baseline changed.');
    end
    for j=1:numel(c.endpoints)
        s=c.endpoints(j);
        assert(s.mission_index==j-1 && s.life_time_s==(j-1)*identity.duration_s && ...
            isequal(s.cell_ids(:).',identity.cell_ids), ...
            'OpenLoop:EndpointCoverage','Wrong endpoint identity/time.');
    end
    openloop_snapshot(c.states,p,identity.cell_ids,m,double(m>0)*identity.duration_s,identity.duration_s);
    checkpoint=c; return;
end
error('OpenLoop:CheckpointUnreadable','Checkpoint files exist but none could be read; no state reset performed.');
end
