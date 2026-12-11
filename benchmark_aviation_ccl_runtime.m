function report=benchmark_aviation_ccl_runtime(output_dir)
%BENCHMARK_AVIATION_CCL_RUNTIME Time representative full-profile windows.
% output_dir: fresh benchmark directory, or same directory to reuse completed
% phase records. SI internally; windows use production j/P profile functions.
% Defaults: 350 cells, dt=1 s, unchanged 100 Pt substeps; 4 life workers,
% with one 2-worker comparison. Performance windows restart at 353.15 K;
% these are cost probes, not a continuous flight or predicted aged states.
% Returns measured per-phase timing and a 5-profile/40-replay extrapolation.
% All I/O stays here. No production model/solver configuration is modified.
root=fileparts(mfilename('fullpath'));
addpath(root,fullfile(root,'pemfc_potential'),fullfile(root,'thermal_shared_mean3'), ...
    fullfile(root,'thermal_reference_stage3'),fullfile(root,'thermal_reduction_stage4'));
if nargin<1
    output_dir=fullfile(root,'coupled_runs',['runtime_estimate_',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))]);
end
if ~isfolder(output_dir), mkdir(output_dir); end
seed_path=fullfile(output_dir,'seed.mat');
if isfile(seed_path)
    loaded=load(seed_path,'seed','seed_wall_s'); seed=loaded.seed; seed_wall_s=loaded.seed_wall_s;
else
    cfg=seed_config(); watch=tic;
    seed=run_pemfc_transient_aviation_profile_v1(cfg); seed_wall_s=toc(watch);
    save(seed_path,'seed','seed_wall_s','-v7.3');
end
assert(seed.config.n_cell==350 && seed.config.dt_s==1 && seed.config.t_end_s==6);
assert(strcmp(seed.config.performance_model,'potential_field') && strcmp(seed.config.thermal_model,'shared_mean3'));
names={'prepare','takeoff_ramp','takeoff_hold','climb_early','climb_middle','climb_late','cruise'};
starts=[0 190 220 300 600 930 1050]; weights=[180 30 30 240 240 240 240];
durations=[6 10 10 10 10 10 10];
profile=seed.profile; options=seed.state.options; cfg=seed.config;
records=cell(numel(starts),1);
for phase=1:numel(starts)
    path=fullfile(output_dir,['performance_',names{phase},'.mat']);
    if isfile(path)
        data=load(path,'record'); record=data.record;
    elseif phase==1
        record=performance_record(seed.state,seed.hist,seed_wall_s,starts(phase),durations(phase),names{phase});
        save(path,'record','-v7.3');
    else
        offset=starts(phase); duration=durations(phase);
        opt=options;
        opt.P_cathode_in_fn=@(t) profile.P_cathode_Pa_fn(offset+t);
        opt.P_anode_in_fn=@(t) profile.P_anode_Pa_fn(offset+t);
        opt.progress_interval_s=1;
        current=@(t) profile.i_current_A_m2_fn(offset+t);
        fprintf('\nRUNTIME_PHASE %s original %.0f:%.0f s\n',names{phase},offset,offset+duration);
        watch=tic;
        [~,~,~,~,~,~,~,state,hist]=Pemfc_process_transient_v1(current, ...
            profile.P_cathode_Pa_fn(offset),profile.P_anode_Pa_fn(offset), ...
            cfg.Q_coolant_L_min,cfg.RH_cathode,cfg.RH_anode,cfg.stoich_air,cfg.stoich_hyd, ...
            duration,cfg.dt_s,opt);
        wall=toc(watch);
        record=performance_record(state,hist,wall,offset,duration,names{phase});
        save(path,'record','-v7.3');
    end
    assert(record.start_s==starts(phase) && record.duration_s==durations(phase));
    assert(record.all_valid,'RuntimeProbe:Invalid','A performance window did not converge.');
    records{phase}=record;
    fprintf('PERF_DONE %s init=%.4f mean_step=%.4f warm_mean=%.4f outer_max=%d\n', ...
        names{phase},record.init_s,mean(record.step_s),mean(record.step_s(2:end)),max(record.outer_iterations));
end
clear seed state hist;
% The production degradation runner uses H2/Air and disables UI in workers.
p=ccl_life_default_params(struct('boundary',struct('mode','H2Air'), ...
    'aviation',struct('active',true), ...
    'output',struct('print_progress',false,'print_run_messages',false, ...
    'ui_update_every_steps',0,'ui_update_every_substeps',0)));
source=ccl_coupling_source_manifest(root);
life=cell(numel(starts),1); pool=gcp('nocreate');
if ~isempty(pool), delete(pool); end
watch=tic; pool=parpool('local',4); pool_start_s=toc(watch);
% Warm worker code and result transfer with one original sample; the returned
% states are intentionally discarded. Do not include this in steady cost.
e=exchange_from_record(records{1},p,source);
forcing=life_forcing(e,p); states=repmat({ccl_life_initialize(p)},350,1);
warm=cell(350,1); ctx=struct('mission_index',1,'mission_start_life_time_s',0);
watch=tic;
parfor i=1:350
    warm{i}=ccl_life_run_segment(states{i},forcing{i},1,p,ctx); %#ok<NASGU,PFOUS>
end
worker_warmup_s=toc(watch); clear warm;
for phase=1:numel(starts)
    path=fullfile(output_dir,['life4_',names{phase},'.mat']);
    if isfile(path)
        data=load(path,'measurement'); measurement=data.measurement;
    else
        e=exchange_from_record(records{phase},p,source);
        measurement=measure_life(e,p,output_dir,names{phase},4);
        save(path,'measurement','-v7.3');
    end
    life{phase}=measurement;
    fprintf('LIFE_DONE %s workers=4 seconds=%.4f per_sim_s=%.4f obs=%.4f checkpoint=%.4f\n', ...
        names{phase},measurement.core_wall_s,measurement.core_wall_s/measurement.duration_s, ...
        measurement.observation_s,measurement.checkpoint_write_read_s);
end
delete(pool);
compare_path=fullfile(output_dir,'life2_climb_middle.mat');
if isfile(compare_path)
    data=load(compare_path,'comparison'); comparison=data.comparison; pool2_start_s=NaN;
else
    watch=tic; pool=parpool('local',2); pool2_start_s=toc(watch);
    e=exchange_from_record(records{5},p,source); forcing=life_forcing(e,p);
    warm=cell(350,1);
    parfor i=1:350
        warm{i}=ccl_life_run_segment(states{i},forcing{i},1,p,ctx); %#ok<NASGU,PFOUS>
    end
    clear warm;
    comparison=measure_life(e,p,output_dir,'climb_middle_compare2',2);
    save(compare_path,'comparison','-v7.3'); delete(pool);
end
report=estimate_report(records,life,comparison,weights,pool_start_s,worker_warmup_s);
report.index_timing=benchmark_ccl_observation_index(output_dir);
extra=report.index_timing.additional_over_first_index_s;
report.estimate.index_growth_additional_s=extra;
report.estimate.observation_total_s=report.estimate.observation_total_s+extra;
report.estimate.total_4workers_s=report.estimate.total_4workers_s+extra;
report.estimate.total_2workers_scaled_s=report.estimate.total_2workers_scaled_s+extra;
report.estimate.total_4workers_h=report.estimate.total_4workers_s/3600;
report.estimate.total_4workers_days=report.estimate.total_4workers_s/86400;
report.output_dir=output_dir; report.pool2_start_s=pool2_start_s;
report.source_manifest=source;
report.configuration=struct('n_cell',350,'n_workers',4,'dt_s',1,'pt_substeps',p.numerics.substeps, ...
    'flight_duration_s',1200,'missions',40,'coupling_interval',10,'observation_interval_s',10, ...
    'performance_model','potential_field','thermal_model','shared_mean3','coolant_L_min',cfg.Q_coolant_L_min);
save(fullfile(output_dir,'runtime_report.mat'),'report','records','life','comparison','-v7.3');
writetable(report.phase_table,fullfile(output_dir,'phase_timings.csv'));
fid=fopen(fullfile(output_dir,'estimate.json'),'w','n','UTF-8');
fprintf(fid,'%s',jsonencode(report.estimate)); fclose(fid);
disp(report.phase_table); disp(report.estimate);
end

function cfg=seed_config()
c=aviation_ccl_operating_condition_v1('normal_temp_normal_pressure');
cfg=struct('t_end_s',6,'dt_s',1,'n_cell',350,'ccl_cell_ids',1:350, ...
    'performance_model','potential_field','thermal_model','shared_mean3', ...
    'flow_topology','single_stack','inlet_mode','unified_composition', ...
    'coupling',struct('mode','voltage_fixed_point','voltage_tol_V',.001,'relaxation',1,'max_outer_iter',20), ...
    'Q_coolant_L_min',c.Q_coolant_L_min,'save_results',false,'save_full_history',true, ...
    'save_full_network_state',false,'progress_interval_s',1);
fields={'T_air_in_K','T_hyd_in_K','T_coolant_in_K','T_initial_K','RH_cathode','RH_anode', ...
    'stoich_air','stoich_hyd','P_anode_initial_Pa','P_cathode_initial_Pa', ...
    'P_anode_cruise_Pa','P_cathode_cruise_Pa'};
for k=1:numel(fields), cfg.(fields{k})=c.(fields{k}); end
end

function r=performance_record(state,hist,wall,start_s,duration_s,name)
r=struct('name',name,'start_s',start_s,'duration_s',duration_s, ...
    'wall_s',wall,'init_s',hist.timing_init.total, ...
    'step_s',cellfun(@(t) t.total,hist.timing_step), ...
    'outer_iterations',cellfun(@(c) c.outer_iterations,hist.coupling(2:end)), ...
    'all_valid',state.diagnostics.valid,'ccl',hist.ccl,'t_s',hist.t(:), ...
    'health',state.elec.health,'params',state.stage1.params,'numerics',state.stage1.numerics);
r.bookkeeping_s=max(0,wall-r.init_s-sum(r.step_s));
assert(size(r.ccl.U_c_layers_RHE_V,2)==350 && all(isfinite(r.ccl.U_c_layers_RHE_V),'all'));
end

function e=exchange_from_record(r,p,source)
initial=ccl_life_initialize(p);
h=ccl_life_health(repmat({initial},350,1),p,1:350,0);
e=struct('cell_ids',1:350,'t_s',r.t_s,'ccl_layer_edges_m',h.ccl_layer_edges_m, ...
    'health_in',h,'ECSA_factor_cell_in',h.ECSA_factor_cell, ...
    'model_parameters',r.params,'numerics',r.numerics,'source_manifest',source);
for f={'U_c_layers_RHE_V','T_ccl_K','RH_ccl_frac','pO2_ccl_Pa','pH2_acl_Pa','V_ccl_identity_residual_V'}
    e.(f{1})=r.ccl.(f{1});
end
e.meta=struct('schema_version','aviation_ccl_exchange_v2','performance_model','potential_field', ...
    'potential_reference','RHE_pH0','interpolation','voltage_substep_left_linear_environment_outer_right');
e=ccl_coupling_validate_exchange(e); e.meta.forcing_hash=ccl_coupling_hash_exchange(e);
end

function f=life_forcing(e,p)
map=ccl_coupling_layer_map(e.ccl_layer_edges_m,p.geometry); f=cell(350,1);
for i=1:350
    f{i}=struct('t_s',e.t_s,'U_RHE_V',reshape(e.U_c_layers_RHE_V(:,i,map.performance_to_life),numel(e.t_s),p.geometry.N), ...
        'T_K',e.T_ccl_K(:,i),'RH',e.RH_ccl_frac(:,i),'pO2_Pa',e.pO2_ccl_Pa(:,i),'pH2_Pa',e.pH2_acl_Pa(:,i));
end
end

function m=measure_life(e,p,out,name,workers)
f=life_forcing(e,p); before=repmat({ccl_life_initialize(p)},350,1);
after=cell(350,1); diagnostics=cell(350,1); steps=1:numel(e.t_s)-1;
ctx=struct('mission_index',1,'mission_start_life_time_s',0);
watch=tic;
parfor i=1:350
    [after{i},diagnostics{i}]=ccl_life_run_segment(before{i},f{i},steps,p,ctx);
end
m=struct('core_wall_s',toc(watch),'duration_s',e.t_s(end),'workers',workers);
assert(all(cellfun(@(s) abs(s.t-e.t_s(end))<1e-9&&all(isfinite(s.ccl.cPt)),after)));
m.worker_cell_compute_s=cellfun(@(d) d.elapsed_s,diagnostics);
m.worker_compute_sum_s=sum(m.worker_cell_compute_s);
ctx=struct('run_id',['runtime_',name],'batch_index',1,'attempt_id',char(java.util.UUID.randomUUID()), ...
    'mission_index',1,'mission_time_s',e.t_s(end),'sample_index',numel(e.t_s), ...
    'mission_start_life_time_s',0,'end_mission',10);
o=ccl_life_observation_options(struct('sample_dt_s',10),e.t_s,1:350);
watch=tic; snapshot=ccl_life_make_snapshot(after,p,e,ctx,o);
ccl_life_write_observation(fullfile(out,['observation_',name]),snapshot);
m.observation_s=toc(watch);
path=fullfile(out,['state_timing_',name,'.mat']); watch=tic;
save(path,'after','-v7.3'); loaded=load(path,'after');
assert(isequal(loaded.after,after));
m.checkpoint_write_read_s=toc(watch);
info=dir(path); m.checkpoint_bytes=info.bytes;
watch=tic; health=ccl_life_health(after,p,1:350,1); %#ok<NASGU>
m.health_extract_s=toc(watch);
path=fullfile(out,['diagnostics_timing_',name,'.mat']); watch=tic;
save(path,'diagnostics','-v7.3');
m.diagnostics_save_s=toc(watch);
m.minimum_retention=min(snapshot.area_retention_layers,[],'all');
end

function report=estimate_report(records,life,comparison,weights,pool_start,warmup)
n=numel(records); perf=zeros(n,1); low=perf; high=perf; decay=perf; obs=perf; checkpoint=perf; initial=perf; overhead=perf;
names=strings(n,1); starts=perf; durations=perf;
for k=1:n
    r=records{k}; m=life{k}; v=r.step_s(2:end); % exclude first-step caches
    names(k)=r.name; starts(k)=r.start_s; durations(k)=r.duration_s;
    perf(k)=mean(v); low(k)=min(v); high(k)=max(v);
    decay(k)=m.core_wall_s/m.duration_s; obs(k)=m.observation_s;
    checkpoint(k)=m.checkpoint_write_read_s; initial(k)=r.init_s;
    overhead(k)=r.bookkeeping_s/r.duration_s;
end
w=weights(:);
report.phase_table=table(names,starts,durations,w,initial,perf,low,high,decay,obs,checkpoint, ...
    'VariableNames',{'phase','start_s','sample_duration_s','represented_duration_s','init_s', ...
    'performance_wall_s_per_sim_s','performance_min','performance_max','life4_wall_s_per_sim_s', ...
    'snapshot_s','checkpoint_write_read_s'});
est=struct(); est.performance_profiles=5; est.life_replays=40;
% Formal flights all start at the ground condition. Other window cold starts
% are measurement overhead, not repeated initialization within a flight.
flight_initialization_s=records{1}.init_s;
est.performance_initialization_basis='measured ground-profile initialization';
est.performance_one_profile_s=flight_initialization_s+sum(w.*(perf+overhead));
est.performance_5_profiles_s=5*est.performance_one_profile_s;
est.life_one_replay_4workers_s=sum(w.*decay);
est.life_40_replays_4workers_s=40*est.life_one_replay_4workers_s;
est.observation_samples=40*(1200/10+1);
est.observation_total_s=est.observation_samples*median(obs);
% Each mission saves the full checkpoint and latest copy; four final copies
% and four batches of diagnostics are minor additional endpoint costs.
est.checkpoint_total_s=80*median(checkpoint);
est.endpoint_allowance_s=4*median(checkpoint)+40*median(cellfun(@(x)x.diagnostics_save_s,life));
est.startup_s=pool_start+warmup;
est.total_4workers_s=est.performance_5_profiles_s+est.life_40_replays_4workers_s+ ...
    est.observation_total_s+est.checkpoint_total_s+est.endpoint_allowance_s+est.startup_s;
est.measured_2_to_4_ratio=comparison.core_wall_s/life{5}.core_wall_s;
est.total_2workers_scaled_s=est.total_4workers_s+est.life_40_replays_4workers_s*(est.measured_2_to_4_ratio-1);
est.performance_5_profiles_observed_min_s=5*(flight_initialization_s+sum(w.*(low+overhead)));
est.performance_5_profiles_observed_max_s=5*(flight_initialization_s+sum(w.*(high+overhead)));
est.note='Extrapolation from independently initialized BOL windows, not a continuous flight or aged-state benchmark. Two-worker total scales degradation only from one matched window; observed min/max is not a confidence interval.';
report.estimate=est;
end

