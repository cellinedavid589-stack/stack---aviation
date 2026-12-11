function report=test_aviation_ccl_layer_coupling()
%TEST_AVIATION_CCL_LAYER_COUPLING 350-cell, 2-s, three-mission software probe.
% Uses normal catalog gas/temperature boundaries and explicit 450 L/min
% single-stack coolant. Real unscaled Pt rates; not a lifetime calibration.
% Runs performance at mission 0, 2, 3 with interval=2; saves all evidence.
root=fileparts(mfilename('fullpath'));
id=['layer_probe_',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))];
cfg=struct('run_id',id,'n_cell',350,'total_degradation_missions',3, ...
    'coupling_interval_missions',2,'aviation_t_end_s',2,'aviation_dt_s',1, ...
    'n_workers',2,'aviation_progress_interval_s',1, ...
    'observation',struct('enabled',true,'sample_dt_s',1, ...
        'microstate_cell_ids',175,'microstate_times_s',1), ...
    'output_root',fullfile(root,'coupled_runs'));
r=run_aviation_ccl_coupled_v1(cfg);
assert(strcmp(r.checkpoint.status,'complete')&&r.checkpoint.completed_degradation_missions==3);
assert(isequal(r.run_manifest.coupling_points,[0 2 3]));
points=[0 2 3]; differences=zeros(2,1);
for k=1:numel(points)
    folder=fullfile(r.run_dir,'coupling_points',sprintf('mission_%04d',points(k)));
    data=load(fullfile(folder,sprintf('aviation_exchange_at_mission_%04d.mat',points(k))),'aviation_exchange');
    e=data.aviation_exchange; ccl_coupling_validate_exchange(e);
    assert(strcmp(e.meta.execution_path,'stage1')&&strcmp(e.meta.thermal_model,'shared_mean3'));
    assert(isequal(size(e.U_c_layers_RHE_V),[3 350 10]));
    assert(e.health_in.source_completed_mission==points(k));
    if k>1
        f=load(fullfile(folder,sprintf('ccl_feedback_after_mission_%04d.mat',points(k))),'ccl_feedback');
        assert(isequal(e.health_in.cathode_area_retention,f.ccl_feedback.health_after.cathode_area_retention));
        differences(k-1)=max(abs(f.ccl_feedback.area_retention_layers_after- ...
            f.ccl_feedback.area_retention_layers_before),[],'all');
    end
end
snap=view_ccl_life_progress(r.run_dir,struct('mission_index',2,'mission_time_s',1, ...
    'cell_id',175,'make_plot',false));
assert(snap.source_completed_mission==0 && snap.next_feedback_mission==2);
assert(snap.life_time_s==3 && isequal(snap.microstate_cell_ids,175));
resumed=run_aviation_ccl_coupled_v1(struct('resume_run_dir',r.run_dir,'n_workers',2));
assert(isequal(resumed.checkpoint,r.checkpoint),'Completed resume changed final checkpoint.');
report=struct('run_dir',r.run_dir,'coupling_points',points, ...
    'max_layer_retention_change_per_batch',differences,'snapshot_query_life_time_s',snap.life_time_s, ...
    'completed',true);
save(fullfile(r.run_dir,'interface_check_report.mat'),'report'); disp(report);
end
