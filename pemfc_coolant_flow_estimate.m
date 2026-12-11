function out = pemfc_coolant_flow_estimate(load,electrical,history,map,flow_bounds_m3_s)
%PEMFC_COOLANT_FLOW_ESTIMATE Offline load feedforward and steady reachability.
% load: scalar struct t_s (s), j_A_m2 (A/m2), T_mean_target_K (K).
% electrical: n (cells), A_act_m2, E_source_V, initial_stack_voltage_V
% (scalar V or [] when unavailable). history: equal-length vectors t_s,
% current_A, gross_power_W, accepted (logical); only accepted t<load.t_s
% with I>0 and finite nonnegative gross power may supply P/I. Empty allowed.
% map: pemfc_coolant_response_map at explicit inlet/source shape/parameters.
% flow_bounds_m3_s: [min max] within map. Output scalar struct includes W,
% m3/s, predicted steady K, validity/source/reachability/status. Unreachable
% targets return the best boundary flow with target_reachable=false. Missing
% or inconsistent heat evidence returns estimate_valid=false and NaN command.
% No extrapolation, feedback, pump dynamics, history commit, globals or I/O.
validateattributes(load.t_s,{'double'},{'scalar','real','finite'});
validateattributes(load.j_A_m2,{'double'},{'scalar','real','finite','nonnegative'});
validateattributes(load.T_mean_target_K,{'double'},{'scalar','real','finite','positive'});
validateattributes(electrical.n,{'double'},{'scalar','integer','positive','finite'});
validateattributes(electrical.A_act_m2,{'double'},{'scalar','positive','finite'});
validateattributes(electrical.E_source_V,{'double'},{'scalar','positive','finite'});
validateattributes(flow_bounds_m3_s,{'double'},{'vector','numel',2,'real','finite','positive'});
bounds=flow_bounds_m3_s(:); q=map.volume_flow_m3_s(:);
assert(numel(q)>=2 && all(diff(q)>0) && bounds(1)<=bounds(2) ...
    && bounds(1)>=q(1) && bounds(2)<=q(end),'CoolantEstimate:Bounds','Bounds must lie within a solved map.');
assert(map.n==electrical.n,'CoolantEstimate:Cells','Electrical and thermal cell counts differ.');
out=struct('estimate_valid',false,'heat_estimate_W',NaN,'heat_source','unavailable', ...
    'history_time_s',NaN,'estimated_stack_voltage_V',NaN, ...
    'volume_flow_m3_s',NaN,'predicted_mean_K',NaN,'predicted_max_K',NaN, ...
    'limit_mean_K',NaN,'target_reachable',false,'flow_limited',false, ...
    'status','no_valid_voltage','prediction','steady_feedforward');
I=load.j_A_m2*electrical.A_act_m2;
if I==0
    Q=0; out.heat_source='zero_current';
else
    V=[];
    if ~isempty(history)
        t=history.t_s(:); ih=history.current_A(:); ph=history.gross_power_W(:); ok=history.accepted(:);
        assert(islogical(ok) && numel(t)==numel(ih) && numel(t)==numel(ph) && numel(t)==numel(ok), ...
            'CoolantEstimate:History','History arrays must match and accepted must be logical.');
        ids=find(ok & isfinite(t) & t<load.t_s & isfinite(ih) & ih>0 & isfinite(ph) & ph>=0);
        if ~isempty(ids)
            [~,latest]=max(t(ids)); r=ids(latest);
            V=ph(r)/ih(r); out.history_time_s=t(r); out.heat_source='latest_accepted_gross_power';
        end
    end
    if isempty(V) && ~isempty(electrical.initial_stack_voltage_V)
        validateattributes(electrical.initial_stack_voltage_V,{'double'},{'scalar','real','finite','nonnegative'});
        V=electrical.initial_stack_voltage_V; out.heat_source='explicit_initial_voltage';
    end
    if isempty(V), return, end
    out.estimated_stack_voltage_V=V;
    Q=I*(electrical.n*electrical.E_source_V-V);
end
if ~isfinite(Q) || Q<0
    out.status='invalid_heat_estimate'; return
end
out.estimate_valid=true; out.heat_estimate_W=Q;
out.limit_mean_K=map.T_in_K+Q*map.limit_mean_rise_K_W;
candidate_q=unique([bounds(1);q(q>bounds(1)&q<bounds(2));bounds(2)]);
candidate_T=map.T_in_K+Q*interp1(q,map.mean_rise_K_W,candidate_q,'linear');
target=load.T_mean_target_K;
% Only invert a monotone cooling response. A changed/invalid model cannot
% silently be sorted into a seemingly valid control characteristic.
if any(diff(candidate_T)>0)
    out.estimate_valid=false; out.status='nonmonotone_response'; return
end
if target<candidate_T(end)
    command=candidate_q(end); out.flow_limited=true;
    if target<out.limit_mean_K
        out.status='target_unreachable_hA_limit';
    else
        out.status='target_unreachable_flow_max';
    end
elseif target>candidate_T(1)
    command=candidate_q(1); out.flow_limited=true; out.status='target_unreachable_flow_min';
else
    out.target_reachable=true; out.status='target_in_map';
    k=find(candidate_T<=target,1);
    if k==1 || candidate_T(k)==target
        command=candidate_q(k);
    else
        fraction=(candidate_T(k-1)-target)/(candidate_T(k-1)-candidate_T(k));
        command=candidate_q(k-1)+fraction*(candidate_q(k)-candidate_q(k-1));
    end
end
out.volume_flow_m3_s=command;
rise=interp1(q,map.T_M_rise_K_W.',command,'linear').';
out.predicted_mean_K=map.T_in_K+Q*mean(rise);
out.predicted_max_K=map.T_in_K+Q*max(rise);
end
