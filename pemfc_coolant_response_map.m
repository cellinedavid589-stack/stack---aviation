function map = pemfc_coolant_response_map(flow_p,thermal_p,T_in_K,volume_flow_m3_s,source_weights)
%PEMFC_COOLANT_RESPONSE_MAP Steady response of the existing single-stack model.
% Inputs: explicit flow/thermal module structs from pemfc_stage1_parameters;
% scalar inlet K; increasing positive Mx1 total flows m3/s; nonnegative Nx1
% source weights (normalized here). Outputs map with K/W temperature rises,
% M raw hydraulic samples, independent mass/pressure/energy diagnostics, and
% fixed-hA infinite-flow bound. Each sample solves hydraulics anew; uniform
% splits are diagnostic only. No I/O, state update, printing or new globals.
% The reused legacy hydraulic adapter still has its original global effects.
% Invalid input or failed hydraulics throws. No extrapolation/physical fit.
validateattributes(T_in_K,{'double'},{'scalar','real','finite','positive'});
validateattributes(volume_flow_m3_s,{'double'},{'vector','real','finite','positive'});
validateattributes(source_weights,{'double'},{'vector','numel',thermal_p.n,'real','finite','nonnegative'});
q=volume_flow_m3_s(:); w=source_weights(:);
assert(flow_p.single_stack && flow_p.n_coolant==thermal_p.n+1, ...
    'CoolantMap:Topology','Matching single-stack geometry is required.');
assert(all(diff(q)>0) && sum(w)>0,'CoolantMap:Grid','Increasing flow grid and positive total weight required.');
w=w/sum(w); n=thermal_p.n; count=numel(q);
map=struct('schema','coolant_steady_response_v1','T_in_K',T_in_K, ...
    'volume_flow_m3_s',q,'source_weights',w,'n',n, ...
    'hA_W_K',thermal_p.h_W_m2K*thermal_p.coolant_area_m2, ...
    'T_M_rise_K_W',zeros(n,count),'T_B_rise_K_W',zeros(n+1,count), ...
    'uniform_T_M_rise_K_W',zeros(n,count),'uniform_T_B_rise_K_W',zeros(n+1,count));
for k=1:count
    boundary=struct('volume_flow_m3_s',q(k),'T_in_K',T_in_K);
    watch=tic;
    flow=pemfc_stage1_legacy_coolant(boundary,flow_p,false,[],0,0);
    flow_wall_s=toc(watch);
    b=thermal_shared_coolant(T_in_K,flow.m_dot_branch_kg_s,true);
    m=thermal_shared_build(thermal_p,b);
    rise=-(m.A\(m.B*w));
    uniform_b=thermal_shared_coolant(T_in_K,repmat(sum(b.m_dot_kg_s)/(n+1),n+1,1),true);
    uniform_m=thermal_shared_build(thermal_p,uniform_b);
    uniform_rise=-(uniform_m.A\(uniform_m.B*w));
    map.T_M_rise_K_W(:,k)=rise(m.im); map.T_B_rise_K_W(:,k)=rise(m.ib);
    map.uniform_T_M_rise_K_W(:,k)=uniform_rise(m.im);
    map.uniform_T_B_rise_K_W(:,k)=uniform_rise(m.ib);
    d=flow.info.distribution;
    % Independent reconstruction using returned flow/drop arrays, without
    % reusing the solver's reported final residual or pressure recurrence.
    mass=d.Q_manifold_in_kg_s-[d.Q_manifold_in_kg_s(2:end);0]-d.Q_cell_kg_s;
    loop=d.manifold_in_dp_total_Pa(2:end)+d.manifold_out_dp_total_Pa(2:end) ...
        +diff(d.channel_dp_total_Pa);
    pressure=d.P_cell_inlet_gauge_Pa-d.P_cell_outlet_gauge_Pa-d.channel_dp_total_Pa;
    audit=struct('mass_total_residual_kg_s',sum(d.Q_cell_kg_s)-q(k)*b.rho_kg_m3, ...
        'mass_node_residual_max_kg_s',max(abs(mass)), ...
        'loop_residual_max_Pa',max(abs(loop)), ...
        'branch_pressure_residual_max_Pa',max(abs(pressure)), ...
        'steady_rate_residual_K_s_per_W',norm(m.A*rise+m.B*w,inf), ...
        'steady_energy_residual_W_per_W',sum(m.G_W_K.*rise(m.ib))-1, ...
        'uniform_energy_residual_W_per_W',sum(uniform_m.G_W_K.*uniform_rise(m.ib))-1);
    map.samples(k)=struct('flow',flow,'boundary',b,'audit',audit, ...
        'pump_power_W',flow.delta_p_Pa*q(k)/flow_p.pump_efficiency, ...
        'hydraulic_wall_s',flow_wall_s);
end
% Algebraic hA limit at fixed thermal parameters, not a finite pump setting.
deltaG=map.hA_W_K-m.G_W_K;
limitA=m.A-sparse(m.ib,m.ib,deltaG/thermal_p.C_B_J_K,thermal_p.n_state,thermal_p.n_state);
limit_rise=-(limitA\(m.B*w));
map.limit_T_M_rise_K_W=limit_rise(m.im);
map.limit_T_B_rise_K_W=limit_rise(m.ib);
map.limit_rate_residual_K_s_per_W=norm(limitA*limit_rise+m.B*w,inf);
map.limit_energy_residual_W_per_W=sum(map.hA_W_K*limit_rise(m.ib))-1;
map.mean_rise_K_W=mean(map.T_M_rise_K_W,1).';
map.limit_mean_rise_K_W=mean(map.limit_T_M_rise_K_W);
map.prediction='steady, fixed source shape and fixed thermal parameters; linear interpolation between solved flows';
end
