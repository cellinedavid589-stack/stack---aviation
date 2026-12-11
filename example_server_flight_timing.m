function report=example_server_flight_timing(cfg)
%EXAMPLE_SERVER_FLIGHT_TIMING Short 350-cell performance windows, no pool.
% cfg optional scalar struct: duration_s integer >=2 (default 3),
% start_times_s vector starting with 0 (default [0 600 1050]), output_dir
% fresh path. dt=1 s; boundaries use the unchanged full-flight functions.
% Returns timing, validity and outer iterations. Writes CSV/MAT plus a
% numeric forcing fixture usable by example_server_ccl_timing.
% Every window initializes independently at 353.15 K; health stays BOL.
% Timings are measured afresh on this machine. No cached timing reuse.
% Failed final diagnostics are saved and then throw; no physics fallback.
if nargin<1, cfg=struct(); end
d=struct('duration_s',3,'start_times_s',[0 600 1050],'output_dir','');
assert(isstruct(cfg)&&isscalar(cfg),'ServerTiming:Config','Expected scalar cfg.');
names=fieldnames(cfg);
for k=1:numel(names)
    assert(isfield(d,names{k}),'ServerTiming:Option','Unknown cfg field: %s',names{k});
    d.(names{k})=cfg.(names{k});
end
cfg=d;
validateattributes(cfg.duration_s,{'numeric'},{'scalar','integer','>=',2});
validateattributes(cfg.start_times_s,{'numeric'},{'vector','real','finite','nonnegative','nonempty'});
starts=cfg.start_times_s(:).';
assert(starts(1)==0 && numel(unique(starts))==numel(starts) && all(starts+cfg.duration_s<=1200), ...
    'ServerTiming:Windows','Start with 0; select unique windows within 0..1200 s.');
[out,environment]=server_timing_context('flight',cfg.output_dir);
assert(isempty(gcp_if_available()),'ServerTiming:Pool','Run flight timing in a MATLAB session without an active parallel pool.');
c=aviation_ccl_operating_condition_v1('normal_temp_normal_pressure');
pcfg=struct('t_end_s',cfg.duration_s,'dt_s',1,'n_cell',350,'ccl_cell_ids',1:350, ...
    'performance_model','potential_field','thermal_model','shared_mean3', ...
    'flow_topology','single_stack','inlet_mode','unified_composition', ...
    'coupling',struct('mode','voltage_fixed_point','voltage_tol_V',.001,'relaxation',1,'max_outer_iter',20), ...
    'Q_coolant_L_min',c.Q_coolant_L_min,'save_results',false,'save_full_history',true, ...
    'save_full_network_state',false,'progress_interval_s',1);
fields={'T_air_in_K','T_hyd_in_K','T_coolant_in_K','T_initial_K','RH_cathode','RH_anode', ...
    'stoich_air','stoich_hyd','P_anode_initial_Pa','P_cathode_initial_Pa','P_anode_cruise_Pa','P_cathode_cruise_Pa'};
for k=1:numel(fields), pcfg.(fields{k})=c.(fields{k}); end
report=struct('schema_version','server_flight_timing_v1','environment',environment, ...
    'configuration',cfg,'performance_configuration',pcfg,'output_dir',out,'cases',struct([]));
fixture=struct('schema_version','server_ccl_forcing_v1','n_cell',350, ...
    'layer_order','membrane_to_gas','potential_reference','RHE_pH0', ...
    'origin','Fresh independent BOL performance windows; not a continuous flight.', ...
    'cases',struct([]));
for k=1:numel(starts)
    offset=starts(k); watch=tic;
    if k==1
        seed=run_pemfc_transient_aviation_profile_v1(pcfg);
        wall=toc(watch);
        profile=seed.profile; options=seed.state.options;
        state=seed.state; hist=seed.hist;
    else
        opt=options;
        opt.P_cathode_in_fn=@(t) profile.P_cathode_Pa_fn(offset+t);
        opt.P_anode_in_fn=@(t) profile.P_anode_Pa_fn(offset+t);
        current=@(t) profile.i_current_A_m2_fn(offset+t);
        fprintf('FLIGHT_WINDOW original %.0f..%.0f s\n',offset,offset+cfg.duration_s);
        watch=tic;
        [~,~,~,~,~,~,~,state,hist]=Pemfc_process_transient_v1(current, ...
            profile.P_cathode_Pa_fn(offset),profile.P_anode_Pa_fn(offset), ...
            pcfg.Q_coolant_L_min,pcfg.RH_cathode,pcfg.RH_anode,pcfg.stoich_air,pcfg.stoich_hyd, ...
            cfg.duration_s,1,opt);
        wall=toc(watch);
    end
    step=cellfun(@(x) x.total,hist.timing_step);
    row=struct('start_s',offset,'duration_s',cfg.duration_s,'wall_s',wall, ...
        'initialization_s',hist.timing_init.total,'step_wall_s',step, ...
        'outer_iterations',cellfun(@(x)x.outer_iterations,hist.coupling(2:end)), ...
        'step_detail',{hist.timing_step},'all_valid',state.diagnostics.valid, ...
        'post_first_step_mean_s',mean(step(2:end)), ...
        'post_first_step_min_s',min(step(2:end)),'post_first_step_max_s',max(step(2:end)), ...
        'bookkeeping_s',max(0,wall-hist.timing_init.total-sum(step)));
    if k==1, report.cases=row; else, report.cases(k)=row; end
    f=struct('name',sprintf('flight_%04d',offset),'original_start_s',offset, ...
        't_s',hist.t(:),'cell_ids',hist.ccl.cell_ids(:).', ...
        'ccl_layer_edges_m',state.elec.health.ccl_layer_edges_m);
    for name={'U_c_layers_RHE_V','T_ccl_K','RH_ccl_frac','pO2_ccl_Pa','pH2_acl_Pa'}
        f.(name{1})=hist.ccl.(name{1});
    end
    if k==1, fixture.cases=f; else, fixture.cases(k)=f; end
    rows=report.cases;
    summary=table([rows.start_s].',[rows.duration_s].',[rows.initialization_s].', ...
        [rows.wall_s].',[rows.post_first_step_mean_s].',[rows.all_valid].', ...
        'VariableNames',{'profile_start_s','physical_duration_s','initialization_s', ...
        'solver_wall_s','post_first_step_s_per_physical_s','valid'});
    watch=tic;
    save(fullfile(out,'flight_report.mat'),'report','-v7');
    writetable(summary,fullfile(out,'flight_timings.csv'));
    report.last_report_save_s=toc(watch); % excluded from solver_wall_s
    fprintf('FLIGHT_DONE start=%.0f init=%.3f s post_first_step=%.3f s/s valid=%d\n', ...
        offset,row.initialization_s,row.post_first_step_mean_s,row.all_valid);
    assert(row.all_valid,'ServerTiming:InvalidFlight','Final diagnostics failed; inspect saved report.');
    clear state hist;
end
report.source_manifest=ccl_coupling_source_manifest(fileparts(mfilename('fullpath')));
fixture.source_manifest=report.source_manifest;
watch=tic; save(fullfile(out,'ccl_forcing.mat'),'fixture','-v7');
report.forcing_save_s=toc(watch);
report.summary=summary;
save(fullfile(out,'flight_report.mat'),'report','-v7');
disp(summary);
end

function pool=gcp_if_available()
pool=[]; if exist('gcp','file')==2, pool=gcp('nocreate'); end
end
