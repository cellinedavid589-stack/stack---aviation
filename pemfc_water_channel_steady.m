function [s,d]=pemfc_water_channel_steady(b,g,m,channel,num,initial)
%PEMFC_WATER_CHANNEL_STEADY Simultaneous steady MEA + two mixed gas channels.
% b: scalar T_K, j_A_m2, P_c/a_Pa; local C is solved, not prescribed.
% g/m: water geometry/material (including h_fg_J_mol). channel: 1x2 c/a
% equilibrium inlet structs with explicit molar flows/consumption/T/P.
% num/initial: same numerical controls and water state as pemfc_water_steady.
% s: solved water state, C_vap columns 1/5 are representative channel C.
% d: valid, residuals, Newton counts, full phase/MEA/channel balance audit.
% Isothermal per cell, positive forward dry gas, liquid leaves outlet; no
% channel hold-up/pressure/coverage feedback. Failure remains invalid or an
% explicit input error; no alternate root or relaxed tolerance is substituted.
if nargin<5, num=struct(); end
if nargin<6, initial=[]; end
assert(b.j_A_m2>=0 && b.j_A_m2<=17000,'PEMFCWater:CurrentScope','Current outside water scope.');
validateattributes([b.T_K b.P_c_Pa b.P_a_Pa g.A_exchange_c_m2 g.A_exchange_a_m2], ...
    {'double'},{'real','finite','positive'});
assert(numel(channel)==2,'PEMFCWater:ChannelSides','Supply cathode and anode channel inputs.');
p=struct('A_act_m2',g.A_act_m2,'R_J_mol_K',m.R_J_mol_K,'h_fg_J_mol',m.h_fg_J_mol);
zero=struct('N_vapor_mol_m2_s',0,'N_liquid_mol_m2_s',0); seed_C=zeros(1,2);
for side=1:2
    assert(channel(side).T_K==b.T_K,'PEMFCWater:ChannelTemperature','This closure is isothermal per cell.');
    [o,cd]=pemfc_channel_water_equilibrium(channel(side),zero,p);
    assert(cd.valid,'PEMFCWater:ChannelSupply','Invalid channel inlet: %s.',cd.reason);
    seed_C(side)=o.C_vapor_mol_m3;
end
assert(isequal([channel.P_Pa],[b.P_c_Pa b.P_a_Pa]),'PEMFCWater:ChannelPressure','Channel/MEA pressures differ.');
if ~isempty(initial), seed_C=initial.C_vap([1 5]); end
b.C_channel_c_mol_m3=seed_C(1); b.C_channel_a_mol_m3=seed_C(2);
[x0,lb,ub,cs]=pemfc_water_initial_guess(b,m,initial);
x0=[x0;seed_C.'/cs]; lb=[lb;1e-8;1e-8];
ub=[ub;min(10,.999999*[channel.P_Pa].'/(m.R_J_mol_K*b.T_K*cs))];
x0=min(max(x0,lb+1e-10),ub-1e-10);
fun=@(x) pemfc_water_channel_residual(x,b,g,m,channel);
[x,~,out,flag]=pemfc_water_newton(fun,x0,lb,ub,num);
[res,s,a]=pemfc_water_channel_residual(x,b,g,m,channel); out.funcCount=out.funcCount+1;
tol=1e-9; if isfield(num,'residual_tol'), tol=num.residual_tol; end
domain=all(a.reconstructed_vapor_nodes_mol_m3>=0) && all(s.lamda>1 & s.lamda<25) ...
    && all(x>lb+1e-8 & x<ub-1e-8) && all(s.Pl_all>0) ...
    && all(cellfun(@(q) q.valid,a.channel_diagnostics));
d=struct('valid',flag>0 && norm(res,Inf)<tol && domain, ...
    'scaled_residual_inf',norm(res,Inf),'MEA_residual_inf',norm(res(1:16),Inf), ...
    'channel_residual_inf',norm(res(17:18),Inf),'residual_tolerance',tol, ...
    'domain_valid',domain,'exitflag',flag,'optimizer_output',out,'audit',a, ...
    'x',x,'initial_x',x0,'solver_dimension',18);
end
