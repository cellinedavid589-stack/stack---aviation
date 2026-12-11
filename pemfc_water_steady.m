function [s,d]=pemfc_water_steady(b,g,m,num,initial)
%PEMFC_WATER_STEADY Solve a single-cell steady three-phase water problem.
% b,g,m: SI boundary/geometry/material structs documented by
% pemfc_water_flux_residual. num: solver controls (optional struct).
% initial: struct with Pl_all(1x8 Pa), C_vap(1x8 mol/m3), lamda_all(1x4).
% s: same water arrays plus derived lamda, s_a/s_c and T_all placeholders.
% d: valid, scaled_residual_inf, audit (mol/m2/s), optimizer status.
% Pure numerical solve; no time advance, printing, plots, files or globals.
% Uses damped Newton with Jacobian row scaling and backtracking. Failure
% remains d.valid=false; no restart to a shared seed and no tolerance change.
if nargin<4, num=struct(); end
if nargin<5, initial=[]; end
assert(b.j_A_m2>=0 && b.j_A_m2<=17000,'PEMFCWater:CurrentScope', ...
    'This mature-branch port is scoped to 0 <= j <= 17000 A/m2.');
validateattributes([b.C_channel_c_mol_m3 b.C_channel_a_mol_m3], ...
    {'double'},{'real','finite','nonnegative'});
validateattributes([g.A_exchange_c_m2 g.A_exchange_a_m2], ...
    {'double'},{'real','finite','positive'});
[x0,lb,ub]=pemfc_water_initial_guess(b,m,initial);
tol=option(num,'residual_tol',1e-9);
fun=@(x) pemfc_water_flux_residual(x,b,g,m);
[x,~,out,flag]=pemfc_water_newton(fun,x0,lb,ub,num);
[res,s,a]=pemfc_water_flux_residual(x,b,g,m); out.funcCount=out.funcCount+1;
domain=all(a.reconstructed_vapor_nodes_mol_m3>=0) && all(s.lamda>1 & s.lamda<25) ...
    && all(x>lb+1e-8 & x<ub-1e-8) && all(s.Pl_all>0);
d=struct('valid',flag>0 && norm(res,Inf)<tol && domain, ...
    'scaled_residual_inf',norm(res,Inf),'residual_tolerance',tol,'domain_valid',domain, ...
    'exitflag',flag,'optimizer_output',out,'audit',a,'x',x,'initial_x',x0);
end

function v=option(s,name,fallback)
if isfield(s,name), v=s.(name); else, v=fallback; end
end
