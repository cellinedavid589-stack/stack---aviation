function result = run_pemfc_shared_mean3_short_ramp()
%RUN_PEMFC_SHARED_MEAN3_SHORT_RAMP Independent confirmed 350-cell/60-s entry.
% No inputs. Reuses stage1 short-case conditions and ONLY changes thermal
% mode/output root. Returns config, state/hist, actual runtime, exports.
% Peripheral files only in a new timestamp directory; original baselines
% and aviation defaults are untouched. Hard errors save last accepted
% state/history/caches, attempted inputs/stage and exception, then rethrow.
root=fileparts(mfilename('fullpath'));
addpath(root,fullfile(root,'thermal_shared_mean3'),fullfile(root,'thermal_reference_stage3'), ...
    fullfile(root,'thermal_reduction_stage4'));
[cfg,options,j_A_m2_fn]=pemfc_stage1_short_case();
cfg.output_root=fullfile(root,'thermal_shared_results');
cfg.Q_two_stack_shared_L_min=cfg.Q_coolant_L_min;
cfg.Q_current_stack_nominal_L_min=450;
cfg.thermal_source='j*A_act*(1.23-V_predict), W; CCL once';
cfg.initial_condition='All internal and board states 353.15 K; specified, not pre-equilibrated';
cfg.thermal_parameter_source='thermal_ref_parameters; thermal4 mean3 512-CV reconstruction';
options.thermal_model='shared_mean3';
stamp=char(datetime('now','TimeZone','Asia/Shanghai','Format','yyyyMMdd_HHmmss_SSS'));
output_dir=fullfile(cfg.output_root,['short_ramp_shared_mean3_' stamp]);
assert(~exist(output_dir,'dir')); mkdir(output_dir);
diary(fullfile(output_dir,'run.log')); cleanup=onCleanup(@() diary('off'));
runtime=struct('started_at',char(datetime('now','TimeZone','Asia/Shanghai')), ...
    'matlab_version',version,'release',version('-release'),'computer',computer, ...
    'matlab_root',matlabroot,'products',ver,'warning_settings',warning, ...
    'processor',getenv('PROCESSOR_IDENTIFIER'),'logical_processors',getenv('NUMBER_OF_PROCESSORS'), ...
    'status','started','solver_elapsed_s',NaN);
[params,numerics,resolved_options]=pemfc_stage1_parameters(options);
result=struct('config',cfg,'options',options,'runtime',runtime,'output_dir',output_dir, ...
    'params',params,'numerics',numerics);
result.provenance=shared_mean3_source_manifest(root);
writetable(result.provenance,fullfile(output_dir,'source_manifest.csv'));
save(fullfile(output_dir,'configuration.mat'),'cfg','options','resolved_options', ...
    'j_A_m2_fn','params','numerics','runtime');
last_accepted=[]; module_fixture=[];
last_event=struct('t_s',0,'phase','configuration','diagnostics',struct());
next_progress=options.progress_interval_s; watch=tic; lastwarn('');
fprintf('Shared mean3: 350 cells, 351 boards, 701 temperature states; 60 s\nOutput: %s\n',output_dir);
try
    call_options=options; call_options.stage1_observer=@observe;
    call_options.stage1_accept_observer=@accept;
    [~,~,~,~,~,~,~,state,hist]=Pemfc_process_stage1_v1(j_A_m2_fn, ...
        cfg.P_cathode_Pa,cfg.P_anode_Pa,cfg.Q_coolant_L_min, ...
        cfg.RH_cathode,cfg.RH_anode,cfg.stoich_air,cfg.stoich_hyd, ...
        cfg.t_end_s,cfg.dt_s,call_options);
    state.execution_path='stage1_shared_mean3';
    result.runtime.solver_elapsed_s=toc(watch); result.runtime.status='solver_completed';
    [result.runtime.last_warning_message,result.runtime.last_warning_id]=lastwarn;
    result.state=state; result.hist=hist; result.j_A_m2=j_A_m2_fn(hist.t(:));
    last_event.phase='raw_save'; fixture=module_fixture;
    save(fullfile(output_dir,'module_fixture.mat'),'fixture','-v7.3');
    save(fullfile(output_dir,'result_raw.mat'),'result','-v7.3');
    last_event.phase='export';
    result.exports=export_pemfc_short_ramp_baseline_v1(result);
    result.thermal_exports=export_shared_mean3(result);
    result.runtime.status='completed';
    result.runtime.finished_at=char(datetime('now','TimeZone','Asia/Shanghai'));
    result.runtime.elapsed_through_export_s=toc(watch);
    result.final_provenance=shared_mean3_source_manifest(root);
    result.sources_unchanged_during_run=isequal(result.provenance,result.final_provenance);
    save(fullfile(output_dir,'result.mat'),'result','-v7.3');
    fprintf('Completed: solver %.3f s; through export %.3f s.\n', ...
        result.runtime.solver_elapsed_s,result.runtime.elapsed_through_export_s);
catch exception
    failure=struct('attempted_t_s',last_event.t_s,'phase',last_event.phase, ...
        'attempted_inputs_and_diagnostics',last_event.diagnostics,'identifier',exception.identifier, ...
        'message',exception.message,'stack',exception.stack, ...
        'report',getReport(exception,'extended','hyperlinks','off'), ...
        'elapsed_s',toc(watch),'completed',false,'last_accepted',last_accepted);
    result.runtime.status='failed';
    save(fullfile(output_dir,'failure.mat'),'result','failure','-v7.3');
    fid=fopen(fullfile(output_dir,'failure.txt'),'w','n','UTF-8');
    if fid>=0
        fprintf(fid,'Attempted t=%g s; phase=%s\n%s\n',failure.attempted_t_s,failure.phase,failure.report);
        fclose(fid);
    end
    fprintf(2,'Failure saved: %s\n',output_dir); rethrow(exception);
end

    function observe(event)
        last_event=event;
    end
    function accept(sim,view,history,sample)
        last_accepted=struct('t_s',sim.t_s,'sim',sim,'state',view,'hist',history);
        if sim.t_s==0
            module_fixture=struct('sim',sim,'sample',sample,'options',options, ...
                'inputs',view.inputs,'config',cfg,'params',params,'numerics',numerics);
        end
        if sim.t_s>=next_progress
            fprintf('[shared mean3] t=%.0f/60 s, mean TM=%.6f K, mean TB=%.6f K\n', ...
                sim.t_s,mean(sample.thermal.T_rep_K),mean(sample.thermal.shared.T_B_K));
            next_progress=next_progress+options.progress_interval_s;
        end
    end
end
