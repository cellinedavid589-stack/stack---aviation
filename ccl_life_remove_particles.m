function [state, release] = ccl_life_remove_particles(state, params)
%CCL_LIFE_REMOVE_PARTICLES Remove particle groups below the diameter limit.
%
% Removed groups are deleted from the model by setting Num to zero and
% active to false. Their remaining Pt is not added to the dissolved Pt2+
% source term.

remove_mask = state.ccl.active & state.ccl.d <= params.psd.d_remove;
release_mol_matrix = zeros(size(state.ccl.d));
release_num_matrix = zeros(size(state.ccl.Num));
release_num_matrix(remove_mask) = state.ccl.Num(remove_mask);
release_area_matrix = zeros(size(state.ccl.d));

release.mol_by_layer = sum(release_mol_matrix, 2);
release.mol_total = sum(release.mol_by_layer);
release.Num_by_layer = sum(release_num_matrix, 2);
release.Num_total = sum(release.Num_by_layer);
release.mol_matrix = release_mol_matrix;
release.Num_matrix = release_num_matrix;
release.area_matrix = release_area_matrix;
release.area_by_layer = sum(release_area_matrix, 2);
release.area_total = sum(release.area_by_layer);
release.mask = remove_mask;

state.ccl.Num(remove_mask) = 0;
state.ccl.theta(remove_mask) = 0;
state.ccl.active(remove_mask) = false;
end
