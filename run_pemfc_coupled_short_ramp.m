function result = run_pemfc_coupled_short_ramp(mode,probe_end_s,flow_topology,performance_model)
%RUN_PEMFC_COUPLED_SHORT_RAMP B (unified V-T-V) or C (voltage coupling).
% mode defaults C. Optional probe_end_s explicitly requests a shorter trial;
% default is fixed 350 cells, dt=1 s, 60 s. No automatic retries/retuning.
% Returns actual config, all accepted histories, final caches, diagnostics.
% Exceptions save the last accepted snapshot and full last trial, then stop.
% flow_topology defaults 'single_stack': approved half-height shared ports,
% coolant follows the NT catalog (550 L/min, 65 C as of 2026-12-11).
% 'legacy_shared' explicitly selects the original shared experiment.
% performance_model: 'legacy' (default), or 'potential_field'.
if nargin<1, mode='C'; end
if nargin<2, probe_end_s=60; end
if nargin<3, flow_topology='single_stack'; end
if nargin<4, performance_model='legacy'; end
assert(ismember(performance_model,{'legacy','potential_field'}),'Invalid performance_model.');
assert(ismember(flow_topology,{'single_stack','legacy_shared'}),'Invalid topology.');
assert(ismember(mode,{'B','C'}),'mode must be B or C.');
validateattributes(probe_end_s,{'numeric'},{'scalar','integer','>=',1,'<=',60});
root=fileparts(mfilename('fullpath'));
addpath(root,fullfile(root,'thermal_shared_mean3'),fullfile(root,'thermal_reference_stage3'), ...
    fullfile(root,'thermal_reduction_stage4'),fullfile(root,'pemfc_potential'));
[cfg,options,j_A_m2_fn]=pemfc_stage1_short_case();
cfg.performance_model=performance_model; options.performance_model=performance_model;
cfg.flow_topology=flow_topology; options.flow_topology=flow_topology;
if strcmp(flow_topology,'single_stack')
    condition=aviation_ccl_operating_condition_v1('normal_temp_normal_pressure');
    cfg.Q_coolant_L_min=condition.Q_coolant_L_min;
    cfg.T_coolant_in_K=condition.T_coolant_in_K;
    options.T_coolant_in=cfg.T_coolant_in_K;
    cfg.output_root=fullfile(root,'single_stack_results');
else
    cfg.output_root=fullfile(root,'coupling_results');
end
cfg.path_mode=mode; cfg.t_end_s=probe_end_s;
if strcmp(flow_topology,'legacy_shared')
    cfg.Q_two_stack_shared_L_min=cfg.Q_coolant_L_min;
end
cfg.Q_network_inlet_L_min=cfg.Q_coolant_L_min;
cfg.Q_current_stack_nominal_L_min=cfg.Q_coolant_L_min/(1+strcmp(flow_topology,'legacy_shared'));
cfg.thermal_source='j*A_act*(1.23-V_heat_input), W; CCL once';
cfg.initial_condition='All internal and board states 353.15 K; specified, not pre-equilibrated';
cfg.thermal_parameter_source='thermal_ref_parameters; thermal4 mean3 512-CV reconstruction';
options.thermal_model='shared_mean3';
options.inlet_mode='unified_composition';
options.coupling=struct('mode','vtv');
if strcmp(mode,'C')
    options.coupling=struct('mode','voltage_fixed_point','voltage_tol_V',.001, ...
        'relaxation',1,'max_outer_iter',20);
end
cfg.numerical_configuration_note='Fixed omega=1, limit=20; probe before formal runs; no adaptive changes';
stamp=char(datetime('now','TimeZone','Asia/Shanghai','Format','yyyyMMdd_HHmmss_SSS'));
output_dir=fullfile(cfg.output_root,['short_ramp_' mode '_' performance_model '_' stamp]);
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
for source_index=1:height(result.provenance)
    relative=result.provenance.Name{source_index};
    destination=fullfile(output_dir,'source_used',relative);
    if ~exist(fileparts(destination),'dir'), mkdir(fileparts(destination)); end
    copyfile(fullfile(root,relative),destination);
end
save(fullfile(output_dir,'configuration.mat'),'cfg','options','resolved_options', ...
    'j_A_m2_fn','params','numerics','runtime');
last_accepted=[]; module_fixture=[];
last_event=struct('t_s',0,'phase','configuration','diagnostics',struct());
next_progress=options.progress_interval_s; watch=tic; lastwarn('');
fprintf('Unified inlet path %s / %s: 350 cells; %g s. Output: %s\n',mode,flow_topology,cfg.t_end_s,output_dir);
try
    call_options=options; call_options.stage1_observer=@observe;
    call_options.stage1_accept_observer=@accept;
    [~,~,~,~,~,~,~,state,hist]=Pemfc_process_stage1_v1(j_A_m2_fn, ...
        cfg.P_cathode_Pa,cfg.P_anode_Pa,cfg.Q_coolant_L_min, ...
        cfg.RH_cathode,cfg.RH_anode,cfg.stoich_air,cfg.stoich_hyd, ...
        cfg.t_end_s,cfg.dt_s,call_options);
    state.execution_path=['stage1_unified_' mode '_' flow_topology];
    result.runtime.solver_elapsed_s=toc(watch); result.runtime.status='solver_completed';
    [result.runtime.last_warning_message,result.runtime.last_warning_id]=lastwarn;
    result.state=state; result.hist=hist; result.j_A_m2=j_A_m2_fn(hist.t(:));
    last_event.phase='raw_save'; fixture=module_fixture;
    save(fullfile(output_dir,'module_fixture.mat'),'fixture','-v7.3');
    save(fullfile(output_dir,'result_raw.mat'),'result','-v7.3');
    last_event.phase='export';
    result.coupling_exports=export_pemfc_coupling(result);
    if cfg.t_end_s==60
        result.exports=export_pemfc_short_ramp_baseline_v1(result);
        result.thermal_exports=export_shared_mean3(result);
    end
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
            fprintf('[unified inlet] t=%.0f s, mean TM=%.6f K, mean TB=%.6f K\n', ...
                sim.t_s,mean(sample.thermal.T_rep_K),mean(sample.thermal.shared.T_B_K));
            next_progress=next_progress+options.progress_interval_s;
        end
    end
end
