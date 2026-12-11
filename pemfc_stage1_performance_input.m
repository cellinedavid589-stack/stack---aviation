function in = pemfc_stage1_performance_input(x,health,context_label)
%PEMFC_STAGE1_PERFORMANCE_INPUT Select only performance ports from exchange.
% x: SI coupling exchange; health: normalized pemfc_stage1_health struct
% (N x Nl layer retention), or N-vector for the legacy path; label: context.
% Output carries the full health port and its derived N-vector report,
% without a gas network, history or thermal cache. No state update/I/O.
if isstruct(health)
    factor=health.ECSA_factor_cell; ids=health.cell_ids;
else
    factor=health(:); ids=(1:numel(factor)).';
end
in = struct('j_A_m2',x.j_A_m2,'T_rep_K',x.T_rep_K, ...
    'air',x.air,'hyd',x.hyd,'ECSA_factor',factor,'phase',x.phase, ...
    't_eval_s',x.gas_time_s,'temperature_source_time_s',x.temperature_source_time_s, ...
    'cell_ids',ids,'context_label',context_label);
if isstruct(health), in.health=health; end
end
