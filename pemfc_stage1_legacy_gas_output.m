function out = pemfc_stage1_legacy_gas_output(side,state,context,b,p,mode,info)
%PEMFC_STAGE1_LEGACY_GAS_OUTPUT Original network mapping/boundary diagnostics.
% Explicit single-side state/context, SI boundary, n/area, boundary mode and
% original solver info. Returns mapping (N cells, Pa/kg/s), boundary and info.
% Legacy boundary diagnostics require only n and A_act; no hidden state read.
global n A_act
n = p.n; A_act = p.A_act;
mapping_timer = tic;
if strcmp(side,'air')
    out.mapping = map_air_step3_to_cell(state.P_node_abs_Pa,state.m_dot_edge_kg_s,context.net);
    name = 'air';
else
    out.mapping = map_hyd_out_step3_to_cell(state.P_node_abs_Pa,state.m_dot_edge_kg_s,context.net);
    name = 'hydrogen';
end
composition=[];
if isfield(b.(side),'composition'), composition=b.(side).composition; end
out.boundary = evaluate_transient_gas_boundary(name,state.P_node_abs_Pa, ...
    state.m_dot_edge_kg_s,context.net,pemfc_stage1_legacy_operating(b), ...
    b.(side).T_in_K,b.(side).stoich_target,mode,info,composition);
out.solver = info;
out.mapping_elapsed_s = toc(mapping_timer);
end
