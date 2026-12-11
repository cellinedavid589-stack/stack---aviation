function ccl_life_write_observation(directory,snapshot)
%CCL_LIFE_WRITE_OBSERVATION Publish immutable snapshots, then index/progress.
% Single outer-process writer. snapshot SI struct from make_snapshot.
% attempt_id separates retries; latest index selects one attempt per mission.
% Save errors propagate. Snapshots are observations, not restart checkpoints.
if ~exist(directory,'dir'), mkdir(directory); end
sub=sprintf('mission_%06d_%s',snapshot.mission_index,snapshot.attempt_id);
folder=fullfile(directory,sub); if ~exist(folder,'dir'), mkdir(folder); end
relative=fullfile(sub,sprintf('sample_%06d.mat',snapshot.sample_index));
path=fullfile(directory,relative);
assert(~isfile(path),'CCLObservation:Duplicate','Snapshot key already published.');
publish(path,'snapshot',snapshot);
index_path=fullfile(directory,'index.mat');
if isfile(index_path)
    data=load(index_path,'index'); index=data.index;
    assert(strcmp(index.run_id,snapshot.run_id),'CCLObservation:Run','Wrong observation run.');
else
    index=struct('schema_version','ccl_observation_index_v2','run_id',snapshot.run_id,'entries',struct([]));
end
entry=struct('mission_index',snapshot.mission_index,'mission_time_s',snapshot.mission_time_s, ...
    'sample_index',snapshot.sample_index,'attempt_id',snapshot.attempt_id,'relative_path',relative);
if ~isempty(index.entries)
    same=[index.entries.mission_index]==entry.mission_index;
    old=same & ~strcmp({index.entries.attempt_id},entry.attempt_id);
    index.entries(old)=[]; % old files remain; only current attempt is queryable
end
if isempty(index.entries), index.entries=entry;
else, index.entries(end+1)=entry; end
publish(index_path,'index',index);
progress=rmfield(snapshot,{'microstates','cPt_layers_mol_m3'});
progress.status='degradation_running'; progress.snapshot_file=relative;
publish(fullfile(directory,'progress_latest.mat'),'progress',progress);
end

function publish(path,name,value)
tmp=[tempname(fileparts(path)),'.mat']; payload=struct(); payload.(name)=value;
clean=onCleanup(@() remove_tmp(tmp));
save(tmp,'-struct','payload','-v7.3');
check=load(tmp,name); assert(isfield(check,name),'CCLObservation:Write','Incomplete saved payload.');
[ok,msg]=movefile(tmp,path,'f'); assert(ok,'CCLObservation:Publish','%s',msg);
end
function remove_tmp(path)
if isfile(path), delete(path); end
end
