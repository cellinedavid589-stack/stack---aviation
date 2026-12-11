function metrics = ccl_life_metrics(state, params)
%CCL_LIFE_METRICS Compact state metrics for the fast-clean runner.
% state: complete life state; params: SI life parameters. No state update.
% Outputs include GSA (m2), GSA_layers N x 1 (m2), dimensionless layer
% retention/initial weights, Pt quantities (mol), mean diameter (m).
% Layers are gas-to-membrane. Missing/zero initial layer GSA throws.
% mass_balance_error retains the original inventory diagnostic definition.

active = state.ccl.active;
[gsa,gsa_layers] = ccl_life_gsa(state.ccl.d, state.ccl.Num, active);
pt_mol_solid = ccl_life_pt_moles(state.ccl.d, state.ccl.Num, active, params);
pt_mol_solution = sum(state.ccl.cPt) * params.transport.epsilon ...
    * params.geometry.volume_layer;
pt_mol_total = pt_mol_solid + pt_mol_solution;

metrics.t = state.t;
metrics.GSA = gsa;
metrics.GSA_layers = gsa_layers;
assert(isfield(state.initial,'gsa0_layers') && all(state.initial.gsa0_layers>0), ...
    'CCLLife:LayerBaseline','Positive initial layer GSA is required; old states are unsupported.');
metrics.area_retention_layers = gsa_layers ./ state.initial.gsa0_layers;
metrics.initial_gsa_weights = state.initial.gsa0_layers / state.initial.gsa0;
metrics.ECSA_retention = gsa / state.initial.gsa0;
metrics.Pt_mol = pt_mol_solid;
metrics.Pt_mol_solid = pt_mol_solid;
metrics.Pt_mol_solution = pt_mol_solution;
metrics.Pt_mol_total = pt_mol_total;
metrics.Pt_mass_retention = pt_mol_solid / state.initial.pt_mol0;

num_active = state.ccl.Num;
num_active(~active) = 0;
num_sum = sum(num_active, 'all');
if num_sum > 0
    metrics.mean_diameter = sum(state.ccl.d .* num_active, 'all') / num_sum;
    active_d = state.ccl.d(active);
    metrics.min_diameter = min(active_d);
else
    metrics.mean_diameter = NaN;
    metrics.min_diameter = NaN;
end

metrics.max_theta = max(state.ccl.theta, [], 'all');
metrics.max_cPt = max(state.ccl.cPt);
metrics.min_cPt = min(state.ccl.cPt);
metrics.active_fraction = nnz(active) / numel(active);
metrics.mass_balance_error = (pt_mol_total - state.initial.pt_mol0) ...
    / state.initial.pt_mol0;
end
