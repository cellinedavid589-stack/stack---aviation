function result = run_pemfc_stage1_short_ramp_v1(cfg,options,j_A_m2_fn)
%RUN_PEMFC_STAGE1_SHORT_RAMP_V1 Peripheral log/save/export and failure record.
% cfg/options/j: confirmed experiment (named units), no model changes here.
% Returns baseline-compatible result plus new stage1 diagnostics in state/hist.
% Saves raw MAT before CSV/PNG; hard failure retains last accepted sim/cache,
% attempted time/phase and available diagnostics, then rethrows original error.
% No retry/fallback. Does not run the 1200 s aviation task.
if ~exist(cfg.output_root,'dir'), mkdir(cfg.output_root); end
stamp = char(datetime('now','TimeZone','Asia/Shanghai','Format','yyyyMMdd_HHmmss_SSS'));
output_dir = fullfile(cfg.output_root,['short_ramp_stage1_' stamp]);
assert(~exist(output_dir,'dir'),'Output directory already exists.'); mkdir(output_dir);
diary(fullfile(output_dir,'run.log')); cleanup = onCleanup(@() diary('off'));
runtime = struct('started_at',char(datetime('now','TimeZone','Asia/Shanghai')), ...
    'matlab_version',version,'release',version('-release'),'computer',computer, ...
    'matlab_root',matlabroot,'products',ver,'warning_settings',warning, ...
    'processor',getenv('PROCESSOR_IDENTIFIER'),'logical_processors',getenv('NUMBER_OF_PROCESSORS'), ...
    'status','started','solver_elapsed_s',NaN);
result = struct('config',cfg,'options',options,'runtime',runtime,'output_dir',output_dir);
result.provenance = pemfc_stage1_source_manifest(fileparts(mfilename('fullpath')));
writetable(result.provenance,fullfile(output_dir,'source_manifest.csv'));
last_accepted = []; module_fixture = [];
last_event = struct('t_s',0,'phase','configuration','diagnostics',struct());
save(fullfile(output_dir,'configuration.mat'),'cfg','options','j_A_m2_fn','runtime');
next_progress = options.progress_interval_s;
fprintf('Stage1 short ramp: %d cells, dt=%g s, end=%g s\nOutput: %s\n', ...
    cfg.n_cell,cfg.dt_s,cfg.t_end_s,output_dir);
watch = tic; lastwarn('');
try
    call_options = options;
    call_options.stage1_observer = @observe;
    call_options.stage1_accept_observer = @accept;
    [~,~,~,~,~,~,~,state,hist] = Pemfc_process_transient_v1(j_A_m2_fn, ...
        cfg.P_cathode_Pa,cfg.P_anode_Pa,cfg.Q_coolant_L_min, ...
        cfg.RH_cathode,cfg.RH_anode,cfg.stoich_air,cfg.stoich_hyd, ...
        cfg.t_end_s,cfg.dt_s,call_options);
    result.runtime.solver_elapsed_s = toc(watch);
    result.runtime.status = 'solver_completed';
    [result.runtime.last_warning_message,result.runtime.last_warning_id] = lastwarn;
    result.state = state; result.hist = hist; result.j_A_m2 = j_A_m2_fn(hist.t(:));
    last_event.phase = 'raw_save';
    fixture = module_fixture;
    save(fullfile(output_dir,'module_fixture.mat'),'fixture','-v7.3');
    save(fullfile(output_dir,'baseline_raw.mat'),'result','-v7.3');
    last_event.phase = 'export';
    result.exports = export_pemfc_short_ramp_baseline_v1(result);
    result.runtime.status = 'completed';
    result.runtime.finished_at = char(datetime('now','TimeZone','Asia/Shanghai'));
    result.runtime.elapsed_through_export_s = toc(watch);
    save(fullfile(output_dir,'baseline.mat'),'result','-v7.3');
    fprintf('Stage1 completed: solver %.3f s; through export %.3f s.\n', ...
        result.runtime.solver_elapsed_s,result.runtime.elapsed_through_export_s);
catch exception
    failure = struct('attempted_t_s',last_event.t_s,'phase',last_event.phase, ...
        'available_diagnostics',last_event.diagnostics,'identifier',exception.identifier, ...
        'message',exception.message,'stack',exception.stack, ...
        'report',getReport(exception,'extended','hyperlinks','off'),'elapsed_s',toc(watch), ...
        'completed',false,'last_accepted',last_accepted);
    result.runtime.status = 'failed';
    save(fullfile(output_dir,'failure.mat'),'result','failure','-v7.3');
    fid = fopen(fullfile(output_dir,'failure.txt'),'w','n','UTF-8');
    if fid >= 0
        fprintf(fid,'Attempted t=%g s; phase=%s\n%s\n',failure.attempted_t_s,failure.phase,failure.report);
        fclose(fid);
    end
    fprintf(2,'Failure saved: %s\n',output_dir);
    rethrow(exception);
end

    function observe(event)
        last_event = event;
    end

    function accept(sim,view,history,sample)
        last_accepted = struct('t_s',sim.t_s,'sim',sim,'state',view,'hist',history);
        % A single t=0 fixture supports independent module replay. Full
        % internal caches are not appended at every time point.
        if sim.t_s == 0
            module_fixture = struct('sim',sim,'sample',sample,'options',options, ...
                'inputs',view.inputs,'config',cfg);
        end
        if next_progress > 0 && sim.t_s+100*eps(max(sim.t_s,1)) >= next_progress
            fprintf('[stage1 progress] t=%.0f/%.0f s, V_stack=%.3f V, P_net=%.3f kW\n', ...
                sim.t_s,cfg.t_end_s,view.metrics.V_stack_V,view.metrics.Outpower_net/1000);
            while next_progress <= sim.t_s+100*eps(max(sim.t_s,1))
                next_progress = next_progress+options.progress_interval_s;
            end
        end
    end
end
