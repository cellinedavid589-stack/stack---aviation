function mol_pt = ccl_life_pt_moles(d, Num, active, params)
%CCL_LIFE_PT_MOLES Total Pt moles represented by active particles.
if nargin < 3 || isempty(active)
    active = true(size(d));
end
volume_particle = ccl_life_particle_volume(d);
volume_pt = sum(volume_particle(active) .* Num(active), 'all');
mol_pt = volume_pt / params.pt.Omega;
end
