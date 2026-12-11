function result=reproduce_openloop_water_failure()
%REPRODUCE_OPENLOOP_WATER_FAILURE Same NTNP trajectory through 210 s.
% Diagnostic orchestration only; original gas/thermal/water/electrical
% modules, step size and tolerances. Saves last accepted full state and the
% failed water point for isolated numerical investigation. No production
% manifest or inputs are overwritten. Stops on the original failure.
root=fileparts(fileparts(mfilename('fullpath'))); addpath(root); openloop_setup();
out=fullfile(root,'calibration_results',['aviation_water_failure_',char(datetime('now','Format','yyyyMMdd_HHmmss'))]);
mkdir(out);
life=ccl_life_default_params(struct('boundary',struct('mode','H2Air'),'aviation',struct('active',true)));
seed=ccl_life_initialize(life); health=ccl_life_health(repmat({seed},350,1),life,1:350,0);
o=struct('n',350,'health',health,'performance_model','potential_field', ...
    'thermal_model','shared_mean3','flow_topology','single_stack','inlet_mode','unified_composition', ...
    'coupling',struct('mode','voltage_fixed_point','voltage_tol_V',.001,'relaxation',1,'max_outer_iter',20), ...
    'gas_boundary_mode','mixed','enable_electrochem',true,'enable_post_output',false, ...
    'enable_compressor',false,'save_full_state',false,'output_v_mode','cached_fast', ...
    'verbose_timing',false,'verbose_output_v_timing',false,'progress_interval_s',10, ...
    'reuse_coolant_solution',true,'T_air_in',348.15,'T_hyd_in',348.15, ...
    'T_coolant_in',348.15,'T_initial',353.15,'ccl_history_cell_ids',1:350, ...
    'ECSA_factor_cell',health.ECSA_factor_cell);
[params,numerics,o]=pemfc_stage1_parameters(o);
current=@(t) 1e4*(1+min(max((t-180)/60,0),.5)); % identical through 210 s
inputs=pemfc_stage1_legacy_inputs(current,250e3,270e3,450,.6,.6,1.4,1.4,210,1,o);
task=pemfc_stage1_task(inputs);
initial=struct('T_rep_K',353.15*ones(350,1),'T_mean_K',353.15);
failure_event=[]; watch=tic;
[sim,~,task]=pemfc_stage1_initialize(task,initial,health,params,numerics,o,@observe);
result=struct('output_dir',out,'failed',false);
try
    for k=1:210
        [sim,sample]=pemfc_stage1_step(sim,task,health,params,numerics,@observe);
        if mod(k,10)==0
            fprintf('WATER_REPRO t=%d V_stack=%.6f wall=%.1f s\n',k,sum(sample.performance.V_cell_V),toc(watch));
        end
    end
catch ME
    result.failed=true; result.identifier=ME.identifier; result.message=ME.message;
    result.last_accepted_t_s=sim.t_s; result.elapsed_s=toc(watch);
    save(fullfile(out,'trajectory_failure.mat'),'sim','task','health','params','numerics','o','failure_event','result','-v7.3');
    token=regexp(ME.message,'Cell (\d+) water solve failed','tokens','once');
    if ~isempty(token), capture_openloop_water_failure(str2double(token{1}),out); end
    fprintf('WATER_REPRO_FAILURE %s\n%s\n',out,ME.message);
end
save(fullfile(out,'reproduction_result.mat'),'result');
    function observe(event)
        if strcmp(event.phase,'coupling_hard_failure'), failure_event=event; end
    end
end
