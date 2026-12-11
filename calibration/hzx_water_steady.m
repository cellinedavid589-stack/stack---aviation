function [s,d]=hzx_water_steady(b,g,m,num,initial,mode)
%HZX_WATER_STEADY Solve a single-cell steady three-phase water problem.
% b,g,m: SI boundary/geometry/material structs documented by
% hzx_water_flux_residual. num: solver controls (optional struct).
% initial: struct with Pl_all(1x8 Pa), C_vap(1x8 mol/m3), lamda_all(1x4).
% s: same water arrays plus derived lamda, s_a/s_c and T_all placeholders.
% d: valid, scaled_residual_inf, audit (mol/m2/s), optimizer status.
% mode: legacy / interface_fixed / conservative; see hzx_water_flux_residual.
% Pure numerical solve; no time advance, printing, plots, files or globals.
% Uses damped Newton with Jacobian row scaling and backtracking. Failure
% remains d.valid=false; no restart to a shared seed and no tolerance change.
if nargin<4, num=struct(); end
assert(b.j_A_m2>=0 && b.j_A_m2<=17000,'PEMFCWater:CurrentScope', ...
    'This mature-branch port is scoped to 0 <= j <= 17000 A/m2.');
T=b.T_K; Tc=T-273.15;
cs=m.P_ref_Pa*10^(1.4454e-7*Tc^3-9.1837e-5*Tc^2+.02953*Tc-2.1794)/(m.R_J_mol_K*T);
base=[repmat(b.P_c_Pa,1,4) repmat(b.P_a_Pa,1,4)];
if nargin<5 || isempty(initial)
    initial=struct('Pl_all',base,'C_vap',repmat(cs,1,8),'lamda_all',[15 11 10 8]);
end
x0=[(initial.Pl_all(2:7)-base(2:7))/1e4,initial.C_vap([2 3 4 6 7 8])/cs,initial.lamda_all/10].';
tol=option(num,'residual_tol',1e-9); maxiter=option(num,'max_iterations',150);
% Search guards avoid undefined capillary iterates. These are numerical
% bounds, not a physical pressure/saturation constraint; active guards fail.
lb=[(1-base(2:7))/1e4,ones(1,6)*1e-8,ones(1,4)*.01].';
ub=[ones(1,6),ones(1,6)*10,ones(1,4)*3].';
x0=min(max(x0,lb+1e-10),ub-1e-10);
fun=@(x) hzx_water_flux_residual(x,b,g,m,mode);
x=x0; evaluations=0; trace=zeros(maxiter,2); flag=0; reason='iteration_limit';
for it=1:maxiter
    res=fun(x); evaluations=evaluations+1; trace(it,:)=[it,norm(res,Inf)];
    if norm(res,Inf)<tol, flag=1; reason='flux_residual'; break; end
    J=zeros(16); h=option(num,'difference_step',1e-7);
    for z=1:16
        xp=x; xm=x; xp(z)=xp(z)+h; xm(z)=xm(z)-h;
        J(:,z)=(fun(xp)-fun(xm))/(2*h);
    end
    evaluations=evaluations+32;
    rows=max(vecnorm(J,2,2),1e-8); J=J./rows; f=res./rows;
    if rcond(J)<eps, reason='singular_jacobian'; break; end
    step=-J\f;
    alpha=min(1,.3/max(abs(step)));
    pos=step>0; neg=step<0;
    alpha=min([alpha;.99*(ub(pos)-x(pos))./step(pos);.99*(lb(neg)-x(neg))./step(neg)]);
    accepted=false;
    for z=1:30
        xn=x+alpha*step; fn=fun(xn); evaluations=evaluations+1;
        if norm(fn./rows)<(1-1e-4*alpha)*norm(f), accepted=true; break; end
        alpha=.5*alpha;
    end
    if ~accepted, reason='line_search_stalled'; break; end
    x=xn;
end
[res,s,a]=hzx_water_flux_residual(x,b,g,m,mode); evaluations=evaluations+1;
if norm(res,Inf)<tol, flag=1; reason='flux_residual'; end
out=struct('iterations',it,'funcCount',evaluations,'reason',reason,'trace',trace(1:it,:));
domain=all(a.reconstructed_vapor_nodes_mol_m3>=0) && all(s.lamda>1 & s.lamda<25) ...
    && all(x>lb+1e-8 & x<ub-1e-8) && all(s.Pl_all>0);
d=struct('valid',flag>0 && norm(res,Inf)<tol && domain, ...
    'scaled_residual_inf',norm(res,Inf),'residual_tolerance',tol,'domain_valid',domain, ...
    'exitflag',flag,'optimizer_output',out,'audit',a,'x',x,'initial_x',x0);
end

function v=option(s,name,fallback)
if isfield(s,name), v=s.(name); else, v=fallback; end
end

