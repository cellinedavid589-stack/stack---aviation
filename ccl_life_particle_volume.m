function v = ccl_life_particle_volume(d)
%CCL_LIFE_PARTICLE_VOLUME Hemispherical Pt particle volume from diameter.
v = (2 * pi / 3) .* (d ./ 2).^3;
end
