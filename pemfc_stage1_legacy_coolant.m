function [out,cache] = pemfc_stage1_legacy_coolant(b,p,reuse,cache,iteration,t_s)
%PEMFC_STAGE1_LEGACY_COOLANT Original quasi-steady coolant/cache adapter.
% b: volume_flow_m3_s and T_in_K; p: original geometry. reuse: logical.
% cache: raw old cache or [] initially. iteration: 0 initially, then round(t/dt).
% out: N+1 branch/manifold kg/s, delta_p_Pa, properties and original info.
% Strict old cache keys and errors retained. L/min conversion occurs here.
pemfc_stage1_legacy_geometry(p);
global coolant_dens coolant_visc
coolant_visc = physical_par_weg(b.T_in_K,4);
coolant_dens = physical_par_weg(b.T_in_K,1);
Q = b.volume_flow_m3_s*60000;
if isstruct(cache)
    [valid,reason] = coolant_network_cache_is_valid(cache,Q,b.T_in_K, ...
        coolant_dens,coolant_visc,p.n_coolant,p.nch_co,p.width_co,p.height_co);
    if ~isfield(cache,'single_stack') || cache.single_stack~=p.single_stack
        valid=false; reason='coolant_topology_changed';
    end
else
    valid = false; reason = 'cache_unavailable';
end
if iteration > 0 && reuse && valid
    [mc,mm,dp,info] = reuse_coolant_network_cache(cache,reason);
else
    [mc,mm,dp,info] = flow_u_coolant_in(Q,struct('single_stack',p.single_stack,'verbose',false));
    info.reused = false;
    if iteration == 0
        info.reuse_reason = 'initial_network_solve';
    elseif reuse
        info.reuse_reason = reason;
    else
        info.reuse_reason = 'reuse_disabled';
    end
    info.source_iteration = iteration;
    cache = make_coolant_network_cache(Q,b.T_in_K,coolant_dens,coolant_visc, ...
        p.n_coolant,p.nch_co,p.width_co,p.height_co,mc,mm,dp,info);
    cache.single_stack=p.single_stack;
end
valid = isstruct(info) && isfield(info,'converged') && info.converged ...
    && isreal([mc(:);mm(:);dp]) && all(isfinite([mc(:);mm(:);dp]));
if ~valid
    if iteration == 0
        error('PemfcTransientV1:CoolantInitializationFailed', ...
            'The coolant flow used for transient initialization is invalid or nonconverged.');
    else
        error('PemfcTransientV1:InvalidCoolantFlowState', ...
            '[step t=%.6g s] Coolant flow is invalid or nonconverged.',t_s);
    end
end
out = struct('m_dot_branch_kg_s',mc,'m_dot_manifold_kg_s',mm, ...
    'delta_p_Pa',dp,'volume_flow_m3_s',b.volume_flow_m3_s, ...
    'properties',struct('rho_kg_m3',coolant_dens,'mu_Pa_s',coolant_visc),'info',info);
end
