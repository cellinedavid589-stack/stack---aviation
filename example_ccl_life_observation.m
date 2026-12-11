function snapshot=example_ccl_life_observation(run_dir,mission_index,mission_time_s,cell_id)
%EXAMPLE_CCL_LIFE_OBSERVATION Manually inspect an existing/new running result.
% run_dir: absolute coupled run directory containing observations/index.mat.
% With only run_dir, opens a live figure until closed or the run completes.
% With all inputs, plots the saved mission/time (s) and chosen cell ID.
% Returns the snapshot including selected microstates, if they were saved.
% A missing exact time throws; this example never reruns a physical model.
if nargin==1
    selection=struct('follow',true);
elseif nargin==4
    selection=struct('mission_index',mission_index,'mission_time_s',mission_time_s,'cell_id',cell_id);
else
    error('CCLExample:Inputs','Supply run_dir alone or run_dir, mission, time_s, cell_id.');
end
snapshot=view_ccl_life_progress(run_dir,selection);
end
