function [x,res,out,flag]=pemfc_water_newton(fun,x0,lb,ub,num)
%PEMFC_WATER_NEWTON Shared damped Newton for 16/18 water-balance coordinates.
% fun: real residual function; x0/lb/ub: equal-length column vectors.
% num: residual_tol (1e-9), max_iterations (150), difference_step (1e-7).
% x/res: final candidate/residual; out: iterations, function evaluations,
% reason, trace; flag=1 only for the residual test. Caller checks domain.
% Same row scaling, step limit and backtracking as the original 16-variable
% solver. No restarts, changed tolerances, globals, state or I/O.
tol=option(num,'residual_tol',1e-9); maxiter=option(num,'max_iterations',150);
x=x0; count=numel(x); evaluations=0; trace=zeros(maxiter,2); flag=0; reason='iteration_limit';
for it=1:maxiter
    res=fun(x); evaluations=evaluations+1; trace(it,:)=[it,norm(res,Inf)];
    if norm(res,Inf)<tol, flag=1; reason='flux_residual'; break; end
    J=zeros(count); h=option(num,'difference_step',1e-7);
    for z=1:count
        xp=x; xm=x; xp(z)=xp(z)+h; xm(z)=xm(z)-h;
        J(:,z)=(fun(xp)-fun(xm))/(2*h);
    end
    evaluations=evaluations+2*count;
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
res=fun(x); evaluations=evaluations+1;
if norm(res,Inf)<tol, flag=1; reason='flux_residual'; end
out=struct('iterations',it,'funcCount',evaluations,'reason',reason,'trace',trace(1:it,:));
end

function v=option(s,name,fallback)
if isfield(s,name), v=s.(name); else, v=fallback; end
end
