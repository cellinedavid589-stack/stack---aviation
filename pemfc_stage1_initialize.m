function [sim,sample,task] = pemfc_stage1_initialize(task,initial,health,params,numerics,options,observer)
%PEMFC_STAGE1_INITIALIZE Explicit flow initialization and one cold performance call.
% task/initial/health: experiment inputs (SI; health N-by-1 ECSA). initial
% supplies T_rep_K(N-by-1) and the original scalar initial T_mean_K.
% params/numerics: separate module settings. options: legacy output/outlet
% selection only. observer: optional stage callback; no global access or I/O.
% sim: flow_state, frozen context, coupling memory and module caches;
% sample: initial observables/diagnostics/timing. No thermal scan at t=0.
% Hard errors propagate; the observer identifies the last attempted phase.
timer = tic;
pemfc_stage1_notify(observer,0,'initial_boundary',struct());
b = pemfc_stage1_boundary(task,0);
b = pemfc_stage1_inlet_boundary(b,params.shared);
ref = struct('T_mean_K',initial.T_mean_K, ...
    'P_sat_Pa',pemfc_stage1_saturation_pressure(initial.T_mean_K));
[anode,~] = pemfc_stage1_check_boundary(b,params.flow,numerics.flow,true);
available = struct('anode_boundary',anode);
if strcmp(params.thermal.mode,'shared_mean3')
    available.boundary_input = b; available.initial_thermal_input = initial;
end
for side = {'air','hyd'}
    s = side{1}; pemfc_stage1_notify(observer,0,['initial_' s],available);
    watch = tic;
    [sim.flow_state.(s),sim.context.flow.(s),sample.flow.(s)] = ...
        pemfc_stage1_legacy_gas_initialize(s,b,ref,params.flow,numerics.flow);
    timing.([s '_init']) = toc(watch);
    available.([s '_steady_flow']) = sim.context.flow.(s).init.steady_flow_info;
    available.([s '_mapped_edge_pressure']) = sim.context.flow.(s).init.edge_pressure_residual;
    available.([s '_boundary']) = sample.flow.(s).boundary;
    outlet_name = ['P_' s '_outlet_fn'];
    if isfield(options,outlet_name) && ~isempty(options.(outlet_name))
        task.(s).P_out_abs_Pa_fn = options.(outlet_name);
    else
        p_out = sim.context.flow.(s).init.P_out_boundary_ss;
        task.(s).P_out_abs_Pa_fn = @(t) p_out;
    end
end
pemfc_stage1_notify(observer,0,'initial_coolant',available);
watch = tic;
[sample.flow.coolant,sim.cache.coolant] = pemfc_stage1_legacy_coolant( ...
    b.coolant,params.flow,numerics.flow.reuse_coolant_solution,[],0,0);
timing.coolant_init = toc(watch);
available.coolant_flow = sample.flow.coolant.info;
watch = tic;
x = pemfc_stage1_exchange(sample.flow,b,initial.T_rep_K,params.shared,'initial',0);
timing.mapping_global = toc(watch);
in = pemfc_stage1_performance_input(x,health,'initial Output_V');
if strcmp(params.thermal.mode,'shared_mean3'), available.performance_input = in; end
pemfc_stage1_notify(observer,0,'initial_performance',available);
watch = tic;
[sample.performance,sim.cache.performance,check,detail] = ...
    pemfc_stage1_performance(in,params.performance,numerics.performance,[]);
timing.initial_output_v = toc(watch);
timing.initial_output_v_detail = detail;
timing.initial_output_v_diagnostics = check;
sample.thermal = struct('T_rep_K',initial.T_rep_K(:),'T_mean_K',x.T_mean_K, ...
    'T_inlet_manifold_air_K',ones(params.shared.n+1,1)*b.air.T_in_K, ...
    'T_inlet_manifold_hyd_K',ones(params.shared.n+1,1)*b.hyd.T_in_K, ...
    'T_inlet_manifold_coolant_K',ones(params.shared.n+1,1)*b.coolant.T_in_K);
if strcmp(params.thermal.mode,'shared_mean3')
    sim.thermal_state = thermal_shared_initial(params.thermal,initial.T_mean_K);
    sim.cache.thermal = [];
    coolant = thermal_shared_coolant(b.coolant.T_in_K,sample.flow.coolant.m_dot_branch_kg_s,true);
    model = thermal_shared_build(params.thermal,coolant);
    sample.thermal.shared = thermal_shared_observe(params.thermal,model,sim.thermal_state, ...
        nan(params.shared.n,1),coolant);
    sample.thermal.shared.source_status = 'not_applied_initial';
end
ai = sim.context.flow.air.init; hi = sim.context.flow.hyd.init;
d = struct('valid',anode.valid && ai.steady_flow_info.converged ...
    && hi.steady_flow_info.converged && sample.flow.coolant.info.converged ...
    && ai.edge_pressure_residual.valid && hi.edge_pressure_residual.valid ...
    && sample.flow.air.boundary.valid && sample.flow.hyd.boundary.valid && check.valid, ...
    'anode_boundary',anode,'air_steady_flow',ai.steady_flow_info, ...
    'hyd_steady_flow',hi.steady_flow_info,'coolant_flow',sample.flow.coolant.info, ...
    'air_mapped_edge_pressure',ai.edge_pressure_residual, ...
    'hyd_mapped_edge_pressure',hi.edge_pressure_residual, ...
    'air_boundary',sample.flow.air.boundary,'hyd_boundary',sample.flow.hyd.boundary, ...
    'output_v',check);
sample.t_s = 0; sample.boundary_input = b; sample.exchange_correct = x;
sample.initial_reference_T_K = initial.T_mean_K;
sample.V_predict_V = nan(params.shared.n,1);
sample.diagnostics = d; sample.accepted = true;
sim.t_s = 0; sim.coupling_memory = struct('T_rep_K',x.T_rep_K, ...
    'T_mean_K',x.T_mean_K,'P_sat_Pa',x.P_sat_Pa);
sim.diagnostics_cumulative_valid = d.valid;
sim.coupling_memory.V_cell_V=sample.performance.V_cell_V;
sample.coupling=pemfc_stage1_uncoupled_status(check,check, ...
    ai.steady_flow_info.converged && hi.steady_flow_info.converged, ...
    sample.flow.coolant.info.converged,'initial');
timing.parameter_setup = 0; timing.total = toc(timer); sample.timing = timing;
pemfc_stage1_notify(observer,0,'initial_complete',d);
end
