function [valid,reason] = coolant_network_cache_is_valid(cache,Q,T,density,viscosity,n_coolant,nch_co,width_co,height_co)
%COOLANT_NETWORK_CACHE_IS_VALID 检查稳态调用内冷却液网络缓存是否仍可复用。

valid = false;
if ~isequaln(cache.Q_coolant_in,Q), reason = 'Q_coolant_in_changed'; return, end
if ~isequaln(cache.T_in_coolant,T), reason = 'T_in_coolant_changed'; return, end
if ~isequaln(cache.coolant_dens,density), reason = 'coolant_density_changed'; return, end
if ~isequaln(cache.coolant_visc,viscosity), reason = 'coolant_viscosity_changed'; return, end
if ~isequaln(cache.n_coolant,n_coolant) || ~isequaln(cache.nch_co,nch_co) || ...
        ~isequaln(cache.width_co,width_co) || ~isequaln(cache.height_co,height_co)
    reason = 'coolant_geometry_changed';
    return
end
valid = true;
reason = 'unchanged_inputs_properties_geometry';
end
