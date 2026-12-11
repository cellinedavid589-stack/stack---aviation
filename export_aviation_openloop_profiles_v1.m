function outputs=export_aviation_openloop_profiles_v1(cfg)
%EXPORT_AVIATION_OPENLOOP_PROFILES_V1 Export fixed BOL full-flight drivers.
% cfg scalar experiment struct; optional run_dir (shared four-case root),
% case_ids (aliases or canonical IDs, default all four), save_history=true,
% progress_interval_s=10. Production: 350 cells, duration_s=1200,
% n_missions=40, observation_dt_s=10. test_mode=true permits shorter probes.
% Returns run_dir and per-case input manifests. Publishes forcing.mat plus
% SHA256 only after full-grid/solver checks. Completed cases are verified
% and reused; failed/unpublished cases can be retried. No Pt life advance.
% Each input contains numeric/struct ports and frozen life parameters/state;
% local history is separate. No local function handles in transferred data.
if nargin<1, cfg=struct(); end
root=openloop_setup(); cases=openloop_case_catalog();
d=struct('run_dir','','duration_s',1200,'n_missions',40,'observation_dt_s',10, ...
    'test_mode',false,'save_history',true,'progress_interval_s',10);
d.case_ids={cases.alias};
assert(isstruct(cfg)&&isscalar(cfg),'OpenLoop:Config','Expected scalar cfg.');
for name=fieldnames(cfg).'
    assert(isfield(d,name{1}),'OpenLoop:Option','Unknown option %s',name{1});
    d.(name{1})=cfg.(name{1});
end
cfg=d;
for name={'duration_s','n_missions','observation_dt_s'}
    validateattributes(cfg.(name{1}),{'numeric'},{'scalar','integer','positive','finite'});
end
validateattributes(cfg.test_mode,{'numeric','logical'},{'scalar','binary'});
validateattributes(cfg.save_history,{'numeric','logical'},{'scalar','binary'});
assert(cfg.test_mode || (cfg.duration_s==1200 && cfg.n_missions==40), ...
    'OpenLoop:Production','Short runs require explicit test_mode=true.');
assert(cfg.duration_s<=1200,'OpenLoop:Duration','Profile ends at 1200 s.');
assert(cfg.n_missions<=40,'OpenLoop:Missions','This experiment supports up to 40 missions.');
[~,selected]=openloop_case_catalog(cfg.case_ids);
if isempty(cfg.run_dir)
    id=char(java.util.UUID.randomUUID());
    cfg.run_dir=fullfile(root,'openloop_runs', ...
        ['openloop_',char(datetime('now','Format','yyyyMMdd_HHmmss')),'_',id(1:8)]);
end
if ~isfolder(cfg.run_dir), mkdir(cfg.run_dir); end
[ok,info]=fileattrib(cfg.run_dir); assert(ok); run_dir=info.Name;
manifest=openloop_manifest(run_dir,cfg);
inputs=cell(numel(selected),1);
for k=1:numel(selected)
    index=selected(k); folder=fullfile(run_dir,'inputs',cases(index).alias);
    if ~isfolder(folder), mkdir(folder); end
    case_lock=openloop_lock(fullfile(folder,'.writer.lock'));
    if isfile(fullfile(folder,'input_manifest.mat'))
        [~,inputs{k}]=openloop_load_input(run_dir,index,manifest);
        fprintf('OPENLOOP_INPUT_VERIFIED %s\n',folder);
        clear case_lock; continue;
    end
    p=ccl_life_default_params(struct('boundary',struct('mode','H2Air'), ...
        'aviation',struct('active',true,'n_missions',manifest.n_missions, ...
        'expected_duration_s',manifest.duration_s), ...
        'output',struct('print_progress',false,'print_run_messages',false, ...
        'ui_update_every_steps',0,'ui_update_every_substeps',0)));
    initial=ccl_life_initialize(p);
    health=ccl_life_health(repmat({initial},350,1),p,1:350,0);
    condition=aviation_ccl_operating_condition_v1(cases(index).id);
    pcfg=struct('t_end_s',manifest.duration_s,'dt_s',1,'n_cell',350,'ccl_cell_ids',1:350, ...
        'health',health,'performance_model','potential_field','thermal_model','shared_mean3', ...
        'flow_topology','single_stack','inlet_mode','unified_composition', ...
        'coupling',struct('mode','voltage_fixed_point','voltage_tol_V',.001,'relaxation',1,'max_outer_iter',20), ...
        'save_results',false,'save_full_history',true, ...
        'save_full_network_state',false,'progress_interval_s',cfg.progress_interval_s, ...
        'mission_id',['openloop_',cases(index).alias]);
    for name={'Q_coolant_L_min','T_air_in_K','T_hyd_in_K','T_coolant_in_K','T_initial_K','RH_cathode','RH_anode', ...
            'stoich_air','stoich_hyd','P_anode_initial_Pa','P_cathode_initial_Pa', ...
            'P_anode_cruise_Pa','P_cathode_cruise_Pa'}
        pcfg.(name{1})=condition.(name{1});
    end
    fprintf('OPENLOOP_EXPORT %s -> %s\n',cases(index).alias,folder);
    r=run_pemfc_transient_aviation_profile_v1(pcfg);
    assert(r.state.diagnostics.valid && strcmp(r.state.execution_path,'stage1'), ...
        'OpenLoop:Performance','Performance diagnostics failed; input not published.');
    e=struct('meta',struct('schema_version','aviation_ccl_exchange_v2', ...
        'performance_model','potential_field','potential_reference','RHE_pH0', ...
        'interpolation','voltage_substep_left_linear_environment_outer_right', ...
        'layer_order','membrane_to_gas','mode',manifest.mode,'feedback_enabled',false, ...
        'operating_condition_id',cases(index).id,'test_mode',manifest.test_mode, ...
        'created_utc',char(datetime('now','TimeZone','UTC'))), ...
        't_s',r.hist.t(:),'cell_ids',r.hist.ccl.cell_ids(:).', ...
        'ccl_layer_edges_m',health.ccl_layer_edges_m,'health_in',health, ...
        'ECSA_factor_cell_in',health.ECSA_factor_cell, ...
        'model_parameters',r.state.stage1.params,'numerics',r.state.stage1.numerics, ...
        'source_manifest',manifest.source_manifest,'operating_condition',condition, ...
        'actual_single_stack_coolant_L_min',r.config.Q_coolant_L_min,'V_cell_V',r.hist.V, ...
        'j_A_m2',r.stack_table.i_current_A_cm2*1e4);
    for name={'U_c_layers_RHE_V','T_ccl_K','RH_ccl_frac','pO2_ccl_Pa','pH2_acl_Pa'}
        e.(name{1})=r.hist.ccl.(name{1});
    end
    ccl_coupling_validate_exchange(e);
    assert(isequal(e.t_s,(0:manifest.duration_s).') && isequal(e.cell_ids,1:350));
    data=struct('aviation_exchange',e,'life_parameters',p,'initial_state',initial);
    assert_portable(data);
    if cfg.save_history
        local=fullfile(run_dir,'local_history',cases(index).alias);
        history=struct('hist',r.hist,'stack_table',r.stack_table,'ccl_table',r.ccl_table, ...
            'summary',r.summary,'configuration',pcfg);
        openloop_atomic_save(fullfile(local,'performance_history.mat'),struct('history',history),'-v7.3');
    end
    assert(strcmp(openloop_source_identity(),manifest.source_sha256), ...
        'OpenLoop:SourceChanged','Source files changed during performance calculation.');
    openloop_atomic_save(fullfile(folder,'forcing.mat'),data);
    input_manifest=struct('schema_version','aviation_openloop_input_v1', ...
        'run_id',manifest.run_id,'case_id',cases(index).id,'case_alias',cases(index).alias, ...
        'complete',true,'source_sha256',manifest.source_sha256, ...
        'forcing_sha256',openloop_sha256(fullfile(folder,'forcing.mat')), ...
        'solver_wall_s',r.summary.elapsed_s,'matlab_release',version('-release'));
    openloop_atomic_save(fullfile(folder,'input_manifest.mat'),struct('input_manifest',input_manifest));
    [~,inputs{k}]=openloop_load_input(run_dir,index,manifest);
    fprintf('OPENLOOP_INPUT_READY %s\n',folder);
    clear case_lock r;
end
outputs=struct('run_dir',run_dir,'inputs',{inputs});
end
function assert_portable(value)
assert(~isa(value,'function_handle') && (~isobject(value)||isstring(value)), ...
    'OpenLoop:Portable','Unexpected object/function handle.');
if isstruct(value)
    for j=1:numel(value)
        for name=fieldnames(value).', assert_portable(value(j).(name{1})); end
    end
elseif iscell(value)
    for j=1:numel(value), assert_portable(value{j}); end
end
end
