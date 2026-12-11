function [m_coolant,m_intake_coolant,delt_P_coolant,info] = reuse_coolant_network_cache(cache,reuse_reason)
%REUSE_COOLANT_NETWORK_CACHE 返回缓存结果并标记本轮未进入内层迭代。

m_coolant = cache.m_coolant;
m_intake_coolant = cache.m_intake_coolant;
delt_P_coolant = cache.delt_P_coolant;
info = cache.info;
info.source_iterations = cache.info.iterations;
info.iterations = 0;
info.stop_reason = 'reused';
info.reused = true;
info.reuse_reason = reuse_reason;
info.source_iteration = cache.source_iteration;
end
