function cache = make_coolant_network_cache(Q,T,density,viscosity, ...
    n_coolant,nch_co,width_co,height_co,m_coolant,m_intake_coolant, ...
    delt_P_coolant,info)
%MAKE_COOLANT_NETWORK_CACHE 保存可由恒定冷却液边界复用的网络解。

% 缓存键同时包含入口流量、入口温度、物性和几何。任一量变化时，
% coolant_network_cache_is_valid 会使瞬态求解器自动回退到重新求解。
cache = struct();
cache.Q_coolant_in = Q;
cache.T_in_coolant = T;
cache.coolant_dens = density;
cache.coolant_visc = viscosity;
cache.n_coolant = n_coolant;
cache.nch_co = nch_co;
cache.width_co = width_co;
cache.height_co = height_co;
cache.m_coolant = m_coolant;
cache.m_intake_coolant = m_intake_coolant;
cache.delt_P_coolant = delt_P_coolant;
cache.info = info;
cache.source_iteration = info.source_iteration;
end
