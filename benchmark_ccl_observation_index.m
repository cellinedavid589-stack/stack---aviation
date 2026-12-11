function timing=benchmark_ccl_observation_index(output_dir)
%BENCHMARK_CCL_OBSERVATION_INDEX Measure growing-index serialization costs.
% output_dir: runtime benchmark root with observation_prepare/index.mat.
% Uses synthetic metadata in index_timing_fixtures only, never publishes it
% as physical observations. Measures read + append + save + verify + rename.
% Returns measured wall seconds/bytes at five sizes and interpolated sum
% for 4840 snapshots. This is output-cost extrapolation, not solver timing.
path=fullfile(output_dir,'observation_prepare','index.mat');
loaded=load(path,'index'); base=loaded.index;
base.run_id='synthetic_index_serialization_timing';
prototype=base.entries(1);
entries=repmat(prototype,1,4840);
for k=1:4840
    mission=floor((k-1)/121)+1; t=mod(k-1,121)*10;
    attempt=sprintf('00000000-0000-0000-0000-%012d',mission);
    entries(k)=struct('mission_index',mission,'mission_time_s',t, ...
        'sample_index',t+1,'attempt_id',attempt, ...
        'relative_path',fullfile(sprintf('mission_%06d_%s',mission,attempt), ...
        sprintf('sample_%06d.mat',t+1)));
end
counts=[1;121;1210;2420;4840]; wall=zeros(size(counts)); bytes=wall;
folder=fullfile(output_dir,'index_timing_fixtures');
if ~isfolder(folder), mkdir(folder); end
for k=1:numel(counts)
    n=counts(k); target=fullfile(folder,sprintf('synthetic_index_%05d.mat',n));
    tmp=fullfile(folder,sprintf('synthetic_index_%05d_pending.mat',n));
    if n>1
        index_fixture=base; index_fixture.entries=entries(1:n-1);
        save(target,'index_fixture','-v7.3');
    end
    watch=tic;
    if n>1
        previous=load(target,'index_fixture'); index_fixture=previous.index_fixture;
    else
        index_fixture=base; index_fixture.entries=entries(1);
    end
    index_fixture.entries(n)=entries(n);
    save(tmp,'index_fixture','-v7.3');
    check=load(tmp,'index_fixture');
    assert(numel(check.index_fixture.entries)==n);
    [ok,msg]=movefile(tmp,target,'f'); assert(ok,'%s',msg);
    wall(k)=toc(watch); info=dir(target); bytes(k)=info.bytes;
    fprintf('INDEX_TIMING rows=%d wall_s=%.6f bytes=%d\n',n,wall(k),bytes(k));
end
timing=struct('sample_counts',counts,'rewrite_wall_s',wall,'file_bytes',bytes, ...
    'snapshot_count',4840,'interpolation','linear_between_measured_sizes');
timing.estimated_index_total_s=sum(interp1(counts,wall,(1:4840).','linear'));
timing.additional_over_first_index_s=max(0,timing.estimated_index_total_s-4840*wall(1));
save(fullfile(output_dir,'index_timing.mat'),'timing');
writetable(table(counts,wall,bytes),fullfile(output_dir,'index_timings.csv'));
end

