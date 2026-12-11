function [state,context,out] = pemfc_stage1_legacy_gas_initialize(side,b,reference,p,numerics)
%PEMFC_STAGE1_LEGACY_GAS_INITIALIZE Initialize one original split-CV network.
% side: 'air'/'hyd'; b: SI boundary; reference: initial mean K and Psat Pa;
% p: flow geometry; numerics: old init and per-side boundary settings.
% state: P_node_abs_Pa (4N+2)x1, m_dot_edge_kg_s (5N)x1. context retains
% frozen net/init/legacy properties. out retains old mapping, solver and
% boundary diagnostics (all gas P/Q in Pa/kg/s). Original errors propagate.
pemfc_stage1_legacy_gas_inputs(b,reference,p);
global Stoich_air Stoich_hyd Mix_dens Mix_visc water_visc
Stoich_air = ones(p.n,1)*b.air.stoich_target;
Stoich_hyd = ones(p.n,1)*b.hyd.stoich_target;
opts = numerics.init;
opts.single_stack = p.single_stack;
if isfield(b.(side),'composition'), opts.inlet_composition=b.(side).composition; end
mode = numerics.([side '_boundary_mode']);
if strcmp(mode,'mixed')
    opts.fix_inlet_flow = true;
    opts.inlet_mass_flow_temperature_K = b.(side).T_in_K;
end
if strcmp(side,'air')
    net = build_air_network_step3(p.single_stack);
    [P,Q,net,init] = initialize_air_step3(b.air.P_in_abs_Pa,net,opts);
else
    net = build_hyd_network_out_step3(p.single_stack);
    [P,Q,net,init] = initialize_hyd_out_step3(b.hyd.P_in_abs_Pa,net,opts);
end
context = struct('net',net,'init',init, ...
    'legacy_properties',struct('rho_kg_m3',Mix_dens,'mu_Pa_s',Mix_visc));
if strcmp(side,'air'), context.legacy_properties.water_visc_Pa_s = water_visc; end
state = struct('P_node_abs_Pa',P,'m_dot_edge_kg_s',Q);
out = pemfc_stage1_legacy_gas_output(side,state,context,b,p,mode,init.steady_flow_info);
end
