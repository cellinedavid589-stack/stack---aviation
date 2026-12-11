function [o,indices]=ccl_life_observation_options(o,t_s,cell_ids)
%CCL_LIFE_OBSERVATION_OPTIONS Validate output-only selections on original grid.
% o partial struct; times seconds, IDs from cell_ids, mission_selection counts.
% indices: sample indices of common segment boundaries, includes 1/end.
defaults=struct('enabled',true,'sample_dt_s',10,'sample_times_s',[], ...
    'mission_selection',[],'microstate_cell_ids',[],'microstate_times_s',[]);
if nargin<1||isempty(o), o=struct(); end
assert(isstruct(o)&&isscalar(o),'CCLObservation:Options','Expected scalar struct.');
if isfield(o,'sample_times_s') && ~isempty(o.sample_times_s)
    assert(~isfield(o,'sample_dt_s')||isempty(o.sample_dt_s), ...
        'CCLObservation:Sampling','Choose sample_dt_s or sample_times_s, not both.');
    defaults.sample_dt_s=[];
end
names=fieldnames(o);
for k=1:numel(names)
    assert(isfield(defaults,names{k}),'CCLObservation:Option','Unknown observation option.');
    defaults.(names{k})=o.(names{k});
end
o=defaults; validateattributes(o.enabled,{'logical','numeric'},{'scalar','binary'});
o.enabled=logical(o.enabled);
if isempty(o.sample_times_s)
    validateattributes(o.sample_dt_s,{'numeric'},{'scalar','real','finite','positive'});
end
for name={'sample_times_s','microstate_times_s'}
    v=o.(name{1});
    assert(isnumeric(v)&&isreal(v)&&(isempty(v)||isvector(v))&&all(isfinite(v))&&all(v>=0&v<=t_s(end)), ...
        'CCLObservation:Times','Observation times must lie inside the flight.');
end
for name={'microstate_cell_ids','mission_selection'}
    v=o.(name{1});
    assert(isnumeric(v)&&isreal(v)&&(isempty(v)||isvector(v))&&all(isfinite(v))&&all(v>=1&v==round(v)), ...
        'CCLObservation:Selection','IDs/missions must be positive integers.');
end
assert(all(ismember(o.microstate_cell_ids,cell_ids)),'CCLObservation:Cells','Unknown microstate cell ID.');
if ~o.enabled, indices=[1;numel(t_s)]; return; end
if isempty(o.sample_times_s), times=(0:o.sample_dt_s:t_s(end)).';
else, times=o.sample_times_s(:); end
times=unique([0;times;o.microstate_times_s(:);t_s(end)]);
indices=zeros(numel(times),1);
for k=1:numel(times)
    [delta,indices(k)]=min(abs(t_s-times(k)));
    assert(delta<=100*eps(max(t_s(end),1)), ...
        'CCLObservation:Grid','Requested observation time is not on the original grid.');
end
indices=unique(indices);
end
