function [next,o,cache] = thermal_shared_step(p,old,Q,b,interval_s,cache)
%THERMAL_SHARED_STEP Frozen-source matrix-exponential thermal advance.
% Inputs: p small thermal parameters; old accepted thermal-only state;
% Q Nx1 finite real W (CCL total once); b explicit coolant boundary;
% interval_s=[old,new] s; cache=[] or returned propagation cache.
% Outputs: candidate next state (K/cumulative J), endpoint and independent
% interval energy diagnostics o, and cache. Does not mutate caller state.
% Exact A and dt cache keys; source/affine input always recomputed. No retry,
% global, printing or I/O. Invalid/nonfinite input/solution throws an error.
if nargin<6, cache = []; end
validateattributes(Q,{'double'},{'vector','numel',p.n,'real','finite'}); Q=Q(:);
validateattributes(old.T_K,{'double'},{'column','numel',p.n_state,'real','finite'});
validateattributes(interval_s,{'double'},{'vector','numel',2,'real','finite'});
dt = interval_s(2)-interval_s(1);
if interval_s(1)~=old.t_s || dt<=0
    error('SharedMean3:Interval','Advance must start at the accepted thermal time with positive dt.');
end
m = thermal_shared_build(p,b); ns=p.n_state;
hit = isstruct(cache) && isequal(cache.A,m.A) && isequal(cache.dt_s,dt);
if ~hit
    % Top blocks of exp([A I 0;0 0 I;0 0 0]dt) are E, F, H.
    % H integrates F, so every flux integral is independent of storage.
    Z = zeros(ns); I = eye(ns);
    X = expm([full(m.A) I Z; Z Z I; Z Z Z]*dt);
    cache = struct('A',m.A,'dt_s',dt,'E',X(1:ns,1:ns), ...
        'F',X(1:ns,ns+1:2*ns),'H',X(1:ns,2*ns+1:3*ns));
end
z0=old.T_K-p.Tref_K;
f=m.B*Q+m.U*(b.T_in_K-p.Tref_K);
z1=cache.E*z0+cache.F*f;
intz=cache.F*z0+cache.H*f;
dEin=Q*dt;
dEL=m.J_L*intz+m.D_L*Q*dt;
dER=m.J_R*intz+m.D_R*Q*dt;
dEc=m.cool_T*intz-m.G_W_K*(b.T_in_K-p.Tref_K)*dt;
values=[z1;intz;dEin;dEL;dER;dEc];
if ~isreal(values) || any(~isfinite(values))
    error('SharedMean3:Nonfinite','Nonfinite or complex thermal solution/integral.');
end
next=old; next.t_s=interval_s(2); next.T_K=z1+p.Tref_K;
next.E_source_J=old.E_source_J+dEin;
next.E_left_J=old.E_left_J+dEL; next.E_right_J=old.E_right_J+dER;
next.E_cool_J=old.E_cool_J+dEc;
o=thermal_shared_observe(p,m,next,Q,b);
dE=p.C_J_K.*(next.T_K-old.T_K);
o.interval_source_J=dEin; o.interval_left_J=dEL; o.interval_right_J=dER;
o.interval_cool_J=dEc; o.interval_storage_J=dE;
o.interval_residual_M_J=dEin-dEL-dER-dE(m.im);
o.interval_residual_B_J=[0;dER]+[dEL;0]-dEc-dE(m.ib);
o.interval_residual_stack_J=sum(dEin)-sum(dEc)-sum(dE);
o.integral_T_out_K_s=b.T_in_K*dt+dEc./m.flow_cp_W_K;
o.interval_enthalpy_residual_J=m.flow_cp_W_K.* ...
    (o.integral_T_out_K_s-b.T_in_K*dt)-dEc;
o.propagator_cache_hit=hit; o.interval_s=interval_s(:).';
end
