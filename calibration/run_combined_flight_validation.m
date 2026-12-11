function result=run_combined_flight_validation(cfg)
%RUN_COMBINED_FLIGHT_VALIDATION Fresh/resumed flight with per-step evidence.
% Peripheral experiment, using the production stage1 initialization/step.
% cfg: optional scalar struct, case_id (catalog ID), t_end_s (integer s,
% 1..1200; default 240), stoich_air ([] uses catalog), output_dir (new dir),
% resume_from (optional accepted checkpoint MAT), water_parallel_workers
% ([] inherits the checkpoint, fresh default 0), resume_certificate (only
% for an explicitly reviewed source upgrade). Resume retains physical state,
% parameters and accepted history. Source identity must match, or a specific
% certificate must bind the checkpoint and both reviewed source versions.
% Case/stoichiometry overrides and retries of failed physical runs are forbidden.
% A STOP_REQUESTED file in output_dir stops before the next physical step;
% result.stopped=true, failed=false, completed=false. Callers must also break
% their outer case loop on stopped. Ctrl+C retains the last saved checkpoint.
% The full mission profile is unchanged: j in A/m2, P in Pa absolute,
% temperatures K, coolant catalog L/min converted by the existing gateway.
% BOL health is fixed for all 350 cells. No degradation or feedback change.
% Saves every accepted full sample, water state, latest restart state,
% source snapshot/hashes, CSV and a failure event. Invalid candidates are
% never committed. Returns completed/failed status; physical solver errors
% are recorded without retry, clipping, tolerance changes or extrapolation.
% Samples/checkpoints use MAT v7 (roundtrip checked); these are storage
% choices only. The latest checkpoint is replaced after its save completes.
global Output_V_internal_diagnostics
if nargin<1, cfg=struct(); end
root=fileparts(fileparts(mfilename('fullpath'))); addpath(root); openloop_setup();
defaults=struct('case_id','normal_temp_normal_pressure','t_end_s',240, ...
    'stoich_air',[],'output_dir','','resume_from','', ...
    'water_parallel_workers',[],'resume_certificate','');
requested=fieldnames(cfg);
for name=fieldnames(cfg).'
    assert(isfield(defaults,name{1}),'CombinedFlight:Option','Unknown option %s.',name{1});
    defaults.(name{1})=cfg.(name{1});
end
cfg=defaults;
validateattributes(cfg.t_end_s,{'numeric'},{'scalar','integer','>=',1,'<=',1200});
condition=aviation_ccl_operating_condition_v1(cfg.case_id);
if ~isempty(cfg.stoich_air)
    validateattributes(cfg.stoich_air,{'numeric'},{'scalar','finite','>',1});
    condition.stoich_air=cfg.stoich_air;
end
restart=[]; upgrade=[];
if ~isempty(cfg.resume_from)
    assert(~any(ismember(requested,{'case_id','stoich_air'})), ...
        'CombinedFlight:ResumeBoundary','Resume cannot change operating conditions.');
    restart=load(cfg.resume_from,'sim','task','health','params','numerics','o','cfg','result','rows');
    assert(~restart.result.failed && ~isempty(restart.sim) && restart.sim.diagnostics_cumulative_valid, ...
        'CombinedFlight:ResumeState','Resume requires an accepted nonfailed state.');
    assert(restart.sim.t_s==restart.result.last_accepted_t_s && restart.sim.t_s==restart.rows.t_s(end) ...
        && restart.sim.t_s<cfg.t_end_s,'CombinedFlight:ResumeTime','Invalid restart/end time.');
    current_digest=openloop_source_identity();
    if ~strcmp(current_digest,restart.result.source_digest)
        upgrade=validate_combined_resume_certificate(cfg.resume_certificate,cfg.resume_from, ...
            restart.result.source_digest,current_digest,restart.sim.t_s);
    end
    condition=restart.result.condition; cfg.case_id=restart.cfg.case_id;
    cfg.stoich_air=restart.cfg.stoich_air;
end
if isempty(cfg.water_parallel_workers)
    cfg.water_parallel_workers=0;
    if ~isempty(restart) && isfield(restart.numerics.performance,'water_parallel_workers')
        cfg.water_parallel_workers=restart.numerics.performance.water_parallel_workers;
    end
end
validateattributes(cfg.water_parallel_workers,{'numeric'},{'scalar','finite','integer','nonnegative'});
if isempty(cfg.output_dir)
    stamp=char(datetime('now','TimeZone','Asia/Shanghai','Format','yyyyMMdd_HHmmss_SSS'));
    cfg.output_dir=fullfile(root,'calibration_results',['combined_flight_' stamp]);
end
out=cfg.output_dir;
assert(~isfolder(out),'CombinedFlight:ExistingOutput','Use a new output directory.');
mkdir(out); mkdir(fullfile(out,'steps'));
[source_digest,source]=openloop_source_identity();
for k=1:numel(source)
    dest=fullfile(out,'source_used',source(k).Name);
    if ~isfolder(fileparts(dest)), mkdir(fileparts(dest)); end
    copyfile(fullfile(root,source(k).Name),dest);
end
copyfile([mfilename('fullpath') '.m'],fullfile(out,'run_combined_flight_validation.m'));
writetable(struct2table(source),fullfile(out,'source_manifest.csv'));
source_segments=struct('source_digest',source_digest,'first_t_s',0,'last_t_s',[]);
if ~isempty(restart)
    parent_run=restart.result.output_dir;
    if isfield(restart.result,'source_segments')
        source_segments=restart.result.source_segments;
    else
        source_segments=struct('source_digest',restart.result.source_digest, ...
            'first_t_s',restart.rows.t_s(1),'last_t_s',restart.sim.t_s);
    end
    if ~isempty(upgrade)
        source_segments(end+1)=struct('source_digest',source_digest, ...
            'first_t_s',restart.sim.t_s+restart.task.dt_s,'last_t_s',[]);
        copyfile(cfg.resume_certificate,fullfile(out,'resume_certificate.json'));
        copyfile(fullfile(parent_run,'source_manifest.csv'),fullfile(out,'parent_source_manifest.csv'));
        copyfile(fullfile(parent_run,'source_used'),fullfile(out,'parent_source_used'));
    elseif isfolder(fullfile(parent_run,'parent_source_used'))
        % Preserve the earlier source segment when resuming a migrated run.
        copyfile(fullfile(parent_run,'parent_source_used'),fullfile(out,'parent_source_used'));
        copyfile(fullfile(parent_run,'parent_source_manifest.csv'),fullfile(out,'parent_source_manifest.csv'));
        if isfile(fullfile(parent_run,'resume_certificate.json'))
            copyfile(fullfile(parent_run,'resume_certificate.json'),fullfile(out,'parent_resume_certificate.json'));
        end
    end
end
if isempty(restart)
life=ccl_life_default_params(struct('boundary',struct('mode','H2Air'), ...
    'aviation',struct('active',true)));
seed=ccl_life_initialize(life);
health=ccl_life_health(repmat({seed},350,1),life,1:350,0);
o=struct('n',350,'health',health,'performance_model','potential_field', ...
    'thermal_model','shared_mean3','flow_topology','single_stack','inlet_mode','unified_composition', ...
    'coupling',struct('mode','voltage_fixed_point','voltage_tol_V',.001,'relaxation',1,'max_outer_iter',20), ...
    'gas_boundary_mode','mixed','enable_electrochem',true,'enable_post_output',false, ...
    'enable_compressor',false,'save_full_state',false,'output_v_mode','cached_fast', ...
    'verbose_timing',false,'verbose_output_v_timing',false,'reuse_coolant_solution',true, ...
    'T_air_in',condition.T_air_in_K,'T_hyd_in',condition.T_hyd_in_K, ...
    'T_coolant_in',condition.T_coolant_in_K,'T_initial',condition.T_initial_K, ...
    'ccl_history_cell_ids',1:350,'ECSA_factor_cell',health.ECSA_factor_cell);
[params,numerics,o]=pemfc_stage1_parameters(o);
% Same piecewise flight as run_pemfc_transient_aviation_profile_v1.
current=@(t) 1e4*(1+min(max((t-180)/60,0),.5)-.05*min(max((t-240)/60,0),12));
pc=@(t) condition.P_cathode_initial_Pa-5e3*min(max((t-240)/60,0),12);
pa=@(t) condition.P_anode_initial_Pa-5e3*min(max((t-240)/60,0),12);
inputs=pemfc_stage1_legacy_inputs(current,pc,pa,condition.Q_coolant_L_min, ...
    condition.RH_cathode,condition.RH_anode,condition.stoich_air,condition.stoich_hyd,cfg.t_end_s,1,o);
task=pemfc_stage1_task(inputs);
initial=struct('T_rep_K',condition.T_initial_K*ones(350,1),'T_mean_K',condition.T_initial_K);
sim=[]; rows=table(); elapsed_offset_s=0; initial_t_s=0;
else
    sim=restart.sim; task=restart.task; health=restart.health; params=restart.params;
    numerics=restart.numerics; o=restart.o; rows=restart.rows;
    task.t_end_s=cfg.t_end_s; initial_t_s=sim.t_s;
    elapsed_offset_s=restart.result.elapsed_s;
    for t=rows.t_s(:).'
        name=sprintf('step_%04d.mat',round(t));
        copyfile(fullfile(restart.result.output_dir,'steps',name),fullfile(out,'steps',name));
    end
    clear restart
end
numerics.performance.water_parallel_workers=cfg.water_parallel_workers;
pool_info=prepare_water_pool(cfg.water_parallel_workers);
failure_event=[]; last_event=[]; failed_candidate=[]; failed_water=[]; watch=tic;
result=struct('output_dir',out,'case_id',cfg.case_id,'t_end_s',cfg.t_end_s, ...
    'condition',condition,'source_digest',source_digest,'completed',false,'failed',false,'stopped',false, ...
    'last_accepted_t_s',[],'failed_t_s',[],'elapsed_s',0,'identifier','','message','', ...
    'matlab_compute_threads',maxNumCompThreads,'step_mat_format','v7', ...
    'resume_from',cfg.resume_from,'initial_state_t_s',initial_t_s,'prior_elapsed_s',elapsed_offset_s, ...
    'water_parallel_workers',cfg.water_parallel_workers,'pool',pool_info, ...
    'source_segments',source_segments,'runtime_upgrade',upgrade);
if ~isempty(sim), result.last_accepted_t_s=sim.t_s; end
save_checkpoint();
try
    if isempty(sim)
    [candidate,sample,task]=pemfc_stage1_initialize(task,initial,health,params,numerics,o,@observe);
    commit(candidate,sample);
    end
    while sim.t_s<cfg.t_end_s
        if isfile(fullfile(out,'STOP_REQUESTED'))
            result.stopped=true; result.stop_reason='stop_file'; break;
        end
        [candidate,sample]=pemfc_stage1_step(sim,task,health,params,numerics,@observe);
        commit(candidate,sample);
    end
    result.completed=sim.t_s>=cfg.t_end_s;
catch err
    result.failed=true; result.identifier=err.identifier; result.message=err.message;
    result.error_report=getReport(err,'extended','hyperlinks','off');
    if ~isempty(last_event), result.failed_t_s=last_event.t_s; end
    % Read the existing diagnostic bridge only after failure, before any
    % further performance call can replace the failed water/electrical data.
    failed_water=Output_V_internal_diagnostics;
    fprintf('COMBINED_FAILURE %s: %s\n',err.identifier,err.message);
end
result.source_unchanged=strcmp(source_digest,openloop_source_identity());
if ~result.source_unchanged
    result.completed=false; result.failed=true;
    result.identifier='CombinedFlight:SourceChanged';
    result.message='Source files changed during the run; see the starting snapshot.';
end
save_checkpoint(); disp(result);

    function commit(candidate,sample)
        if ~sample.accepted || ~sample.diagnostics.valid
            failed_candidate=struct('sim',candidate,'sample',sample);
            error('CombinedFlight:InvalidStep','Invalid candidate at %.9g s.',sample.t_s);
        end
        water=candidate.cache.performance.water;
        cells=sample.performance.internal_diagnostics.water.cells;
        residual=cellfun(@(d)d.scaled_residual_inf,cells);
        balance=cellfun(@(d)d.audit.total_balance_mol_m2_s,cells);
        T=sample.thermal.T_rep_K; V=sample.performance.V_cell_V;
        I=sample.boundary_input.j_A_m2*params.shared.A_act;
        Q=I*sum(1.23-V); Qapplied=NaN;
        if isfield(sample.thermal.shared,'Q_applied_W'), Qapplied=sum(sample.thermal.shared.Q_applied_W); end
        row=table(sample.t_s,sample.boundary_input.j_A_m2,I,I*sum(V),Q,Qapplied, ...
            mean(T),min(T),max(T),min(V),mean(V),min(water.lamda(:,3)), ...
            mean(water.lamda(:,3)),min(water.lamda(:,2)),mean(water.lamda(:,2)), ...
            min(sample.exchange_correct.air.stoich_cell),max(residual),max(abs(balance)), ...
            sample.timing.total,elapsed_offset_s+toc(watch),'VariableNames', ...
            {'t_s','j_A_m2','current_A','gross_power_W','heat_from_performance_W','heat_applied_W', ...
            'T_mean_K','T_min_K','T_max_K','V_min_V','V_mean_V','lambda_a_min','lambda_a_mean', ...
            'lambda_m_min','lambda_m_mean','air_stoich_min','max_water_residual_inf', ...
            'max_water_balance_mol_m2_s','solver_step_s','wall_elapsed_s'});
        save(fullfile(out,'steps',sprintf('step_%04d.mat',round(sample.t_s))), ...
            'sample','water','-v7');
        sim=candidate; rows=[rows;row];
        result.last_accepted_t_s=sim.t_s;
        result.source_segments(end).last_t_s=sim.t_s;
        save_checkpoint();
        fprintf('COMBINED_ACCEPT t=%g/%g j=%.5f P=%.3f kW Tmean=%.3f C Tmax=%.3f C lambda_a_min=%.4f wall=%.1f s\n', ...
            sim.t_s,cfg.t_end_s,row.j_A_m2/1e4,row.gross_power_W/1e3, ...
            row.T_mean_K-273.15,row.T_max_K-273.15,row.lambda_a_min,elapsed_offset_s+toc(watch));
    end
    function save_checkpoint()
        result.elapsed_s=elapsed_offset_s+toc(watch);
        save(fullfile(out,'checkpoint_next.mat'),'sim','task','health','params','numerics','o', ...
            'cfg','result','rows','failure_event','last_event','failed_candidate','failed_water','-v7');
        movefile(fullfile(out,'checkpoint_next.mat'),fullfile(out,'checkpoint.mat'),'f');
        if ~isempty(rows), writetable(rows,fullfile(out,'history.csv')); end
        fid=fopen(fullfile(out,'summary.json'),'w','n','UTF-8');
        assert(fid>=0); cleanup=onCleanup(@()fclose(fid));
        fprintf(fid,'%s',jsonencode(result,PrettyPrint=true));
    end
    function observe(event)
        last_event=event;
        if strcmp(event.phase,'coupling_hard_failure'), failure_event=event; end
        if event.t_s<=1
            fprintf('COMBINED_STAGE t=%g phase=%s wall=%.1f s\n',event.t_s,event.phase,toc(watch));
        end
    end
end

function info=prepare_water_pool(workers)
% Resource creation belongs to this experiment wrapper, not the water core.
info=struct('requested_workers',workers,'pool_workers',0,'worker_threads',[], ...
    'setup_s',0,'created',false);
if workers==0, return; end
watch=tic;
assert(license('test','Distrib_Computing_Toolbox'),'CombinedFlight:ParallelLicense', ...
    'Parallel Computing Toolbox is required for water workers.');
pool=gcp('nocreate');
if isempty(pool), pool=parpool('Processes',workers); info.created=true; end
assert(isa(pool,'parallel.ProcessPool') && pool.NumWorkers>=workers, ...
    'CombinedFlight:Pool','Use a process pool with at least %d workers.',workers);
fetchOutputs(parfevalOnAll(pool,@maxNumCompThreads,1,1));
info.worker_threads=fetchOutputs(parfevalOnAll(pool,@maxNumCompThreads,1));
info.pool_workers=pool.NumWorkers; info.setup_s=toc(watch);
end
