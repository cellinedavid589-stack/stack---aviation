function [log_partial_pressure_term,diagnostics] = compute_nernst_partial_pressures( ...
    P_inlet_hyd,P_inlet_air,RH_anode,RH_cathode,P_sat,P0,inlet)
%COMPUTE_NERNST_PARTIAL_PRESSURES 计算逐片入口反应物分压和能斯特对数项。
% 不对非正分压做截断；任一分压无效时返回实数 NaN 对数项和明确诊断。

% Optional explicit inlet is in Pa; the original six-argument path remains.
if nargin>=7 && ~isempty(inlet)
    p_H2_inlet=inlet.hyd.p_reactant_Pa(:);
    p_O2_inlet=inlet.air.p_reactant_Pa(:);
else
p_H2_inlet = P_inlet_hyd(:)-RH_anode*P_sat(:);
p_O2_inlet = 0.21*(P_inlet_air(:)-RH_cathode*P_sat(:));
end
if numel(p_H2_inlet)~=numel(p_O2_inlet)
    error('PemfcNernst:SizeMismatch','氢气和氧气入口分压数组长度不一致。');
end

invalid_H2 = ~isfinite(p_H2_inlet) | p_H2_inlet<=0;
invalid_O2 = ~isfinite(p_O2_inlet) | p_O2_inlet<=0;
[min_H2,min_H2_index] = minimum_with_cell_index(p_H2_inlet,invalid_H2);
[min_O2,min_O2_index] = minimum_with_cell_index(p_O2_inlet,invalid_O2);
valid = ~any(invalid_H2) && ~any(invalid_O2) && isfinite(P0) && P0>0;

diagnostics = struct( ...
    'valid',valid, ...
    'status','valid', ...
    'p_H2_inlet',p_H2_inlet, ...
    'p_O2_inlet',p_O2_inlet, ...
    'min_p_H2_inlet',min_H2, ...
    'min_p_H2_cell_index',min_H2_index, ...
    'min_p_O2_inlet',min_O2, ...
    'min_p_O2_cell_index',min_O2_index, ...
    'invalid_H2_cell_indices',find(invalid_H2), ...
    'invalid_O2_cell_indices',find(invalid_O2), ...
    'nernst_partial_pressure_basis', ...
    ['p_H2_inlet=P_inlet_hyd-RH_anode*P_sat(T); ', ...
     'p_O2_inlet=0.21*(P_inlet_air-RH_cathode*P_sat(T)); ', ...
     'log term=log(p_H2_inlet/P0)+0.5*log(p_O2_inlet/P0).']);

if nargin>=7 && ~isempty(inlet)
    diagnostics.nernst_partial_pressure_basis='Preserved inlet mole fractions times local pre-reaction pressure; log(p_H2/P0)+0.5*log(p_O2/P0).';
    if isfield(inlet,'mode') && strcmp(inlet.mode,'well_mixed_channel')
        diagnostics.nernst_partial_pressure_basis='Solved well-mixed outlet/representative channel partial pressures; log(p_H2/P0)+0.5*log(p_O2/P0).';
    end
end
if valid
    log_partial_pressure_term = log(p_H2_inlet/P0)+0.5*log(p_O2_inlet/P0);
else
    diagnostics.status = 'invalid_nernst_partial_pressure';
    log_partial_pressure_term = NaN(size(p_H2_inlet));
end
end

function [minimum_value,cell_index] = minimum_with_cell_index(values,invalid_mask)
finite_indices = find(isfinite(values));
if isempty(finite_indices)
    minimum_value = NaN;
    invalid_indices = find(invalid_mask,1);
    if isempty(invalid_indices), cell_index = NaN; else, cell_index = invalid_indices; end
    return
end
[minimum_value,local_index] = min(values(finite_indices));
cell_index = finite_indices(local_index);
end
