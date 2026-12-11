function state = pemfc_stage1_compat_state(state,sim,sample,task,inputs,options,health,params)
%PEMFC_STAGE1_COMPAT_STATE Build the original state view from explicit outputs.
% state: preceding legacy view or [] initially. sim/sample: accepted new
% state and observations; task/inputs/options: experiment metadata.
% health: normalized layer struct (new path) or legacy N-vector; params SI.
% Stores full layer health plus a derived per-cell ECSA reporting vector.
% Returns legacy fields/units (including coolant L/min) without global reads.
% Old elec.power_* initialization-only semantics remain on legacy_shared;
% single_stack power fields track the accepted current-step metrics.
is_initial = isempty(state);
if is_initial
    state = struct(); state.dt = task.dt_s; state.t_end = task.t_end_s;
    state.options = options; state.inputs = inputs;
    state.inputs.P_air_outlet_fn = task.air.P_out_abs_Pa_fn;
    state.inputs.P_hyd_outlet_fn = task.hyd.P_out_abs_Pa_fn;
end
state.t = sim.t_s;
for side = {'air','hyd'}
    s = side{1}; c = sim.context.flow.(s); f = sim.flow_state.(s);
    state.(s) = struct('P_nodes',f.P_node_abs_Pa,'Q_edges',f.m_dot_edge_kg_s, ...
        'net',c.net,'init',c.init,'mix_dens',c.legacy_properties.rho_kg_m3, ...
        'mix_visc',c.legacy_properties.mu_Pa_s);
    state.mapping.(s) = sample.flow.(s).mapping;
    state.mapping.(s).Stoich = sample.exchange_correct.(s).stoich_cell;
    state.boundary.(s) = sample.flow.(s).boundary;
    state.solver.(s) = sample.flow.(s).solver;
end
state.mapping.air.Y_O2 = sample.exchange_correct.air.Y_O2;
state.mapping.air.q_o2 = sample.exchange_correct.air.q_o2;
state.mapping.hyd.Y_H2 = sample.exchange_correct.hyd.Y_H2;
state.mapping.hyd.q_h2 = sample.exchange_correct.hyd.q_h2;
c = sample.flow.coolant;
state.coolant = struct('m_cell',c.m_dot_branch_kg_s,'m_manifold',c.m_dot_manifold_kg_s, ...
    'delt_P',c.delta_p_Pa,'Q_inlet',c.volume_flow_m3_s*60000,'info',c.info);
state.cache.coolant = sim.cache.coolant; state.mapping.coolant = state.coolant;
state.solver.coolant = c.info;
v = sample.thermal;
state.thermal = struct('T_mea',v.T_rep_K,'T_cell',v.T_mean_K, ...
    'T_in_air',task.air.T_in_K,'T_in_hyd',task.hyd.T_in_K, ...
    'T_in_coolant',task.coolant.T_in_K,'T_intake_air',v.T_inlet_manifold_air_K, ...
    'T_intake_hyd',v.T_inlet_manifold_hyd_K,'T_intake_coolant',v.T_inlet_manifold_coolant_K);
state.elec.V = sample.performance.V_cell_V; state.elec.ccl = sample.performance.ccl;
if isfield(sample.thermal,'shared')
    state.thermal.shared_mean3 = sample.thermal.shared;
    state.thermal.T_board_K = sample.thermal.shared.T_B_K;
    if ~params.shared.single_stack
        state.coolant.two_stack_shared_volume_flow_m3_s = c.volume_flow_m3_s;
    end
    state.coolant.single_stack=params.shared.single_stack;
    state.coolant.current_stack_volume_flow_m3_s = sum(c.m_dot_branch_kg_s)/c.properties.rho_kg_m3;
    state.mapping.coolant = state.coolant;
end
if isstruct(health)
    state.elec.health=health;
    state.elec.ECSA_factor_cell=health.ECSA_factor_cell;
else
    state.elec.ECSA_factor_cell = health;
end
if is_initial
    % The original t=0 stored T_cell is the input scalar, while its bridge
    % already leaves mean(T_mea) in the gas coupling memory for the next step.
    state.thermal.T_cell = sample.initial_reference_T_K;
    multiplier=4; if params.shared.single_stack, multiplier=1; end
    state.elec.power_gross = multiplier*sample.boundary_input.j_A_m2*params.shared.A_act*sum(state.elec.V);
    state.elec.power_net = state.elec.power_gross;
    state.diagnostics.initial = sample.diagnostics; state.timing.init = sample.timing;
else
    state.diagnostics.last_step = sample.diagnostics; state.timing.last_step = sample.timing;
end
state.diagnostics.valid = sim.diagnostics_cumulative_valid;
metrics_timer = tic;
state.metrics = pemfc_stage1_compat_metrics(state.elec.V,v,sample.flow, ...
    sample.exchange_correct,health,params.shared,options,sample.boundary_input);
if params.shared.single_stack
    state.elec.power_gross=state.metrics.Outpower_all;
    state.elec.power_net=state.metrics.Outpower_net;
end
if ~is_initial
    state.timing.last_step.metrics = toc(metrics_timer);
    state.timing.last_step.total = state.timing.last_step.total + state.timing.last_step.metrics;
end
end
