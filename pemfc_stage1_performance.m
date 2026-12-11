function [out,cache,diagnostics,timing]=pemfc_stage1_performance(in,p,numerics,cache)
%PEMFC_STAGE1_PERFORMANCE Explicit choice of performance physics.
% Inputs/outputs use pemfc_stage1_legacy_performance SI ports. No I/O/global.
% p.model legacy (default) or potential_field; new mode owns separate water
% and field initial guesses. A backend change discards incompatible caches.
if ~isfield(p,'model') || strcmp(p.model,'legacy')
    if isstruct(cache) && isfield(cache,'field_guesses'), cache=[]; end
    [out,cache,diagnostics,timing]=pemfc_stage1_legacy_performance(in,p,numerics,cache);
elseif strcmp(p.model,'potential_field')
    [out,cache,diagnostics,timing]=pemfc_potential_performance(in,p,numerics,cache);
else
    error('PEMFCPotential:Mode','Unknown performance model %s.',p.model);
end
end
