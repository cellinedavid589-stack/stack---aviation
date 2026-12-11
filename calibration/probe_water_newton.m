function r=probe_water_newton(path)
%PROBE_WATER_NEWTON Experiment: line-search Newton on unchanged flux equations.
d=load(path,'r'); old=d.r; r=struct('points',{cell(5,5)},'rows',table());
for i=1:5
 for k=1:5
    p=old.points{i,k}; b=p.boundary; g=p.geometry; m=p.material;
    x=p.diagnostics.initial_x; fun=@(v) pemfc_water_flux_residual(v,b,g,m);
    base=[repmat(b.P_c_Pa,1,4),repmat(b.P_a_Pa,1,4)];
    lb=[(1-base(2:7))/1e4,ones(1,6)*1e-8,ones(1,4)*.01].';
    ub=[ones(1,6),ones(1,6)*10,ones(1,4)*3].';
    trace=[];
    for it=1:150
        f=fun(x); trace=[trace;it norm(f,Inf)]; %#ok<AGROW>
        if norm(f,Inf)<1e-9, break; end
        J=zeros(16); h=1e-7;
        for z=1:16
            xp=x; xm=x; xp(z)=xp(z)+h; xm(z)=xm(z)-h;
            J(:,z)=(fun(xp)-fun(xm))/(2*h);
        end
        rows=max(vecnorm(J,2,2),1e-8); J=J./rows; ff=f./rows;
        step=-J\ff;
        if any(~isfinite(step)), break; end
        alpha=min(1, .3/max(abs(step)));
        pos=step>0; neg=step<0;
        alpha=min([alpha;.99*(ub(pos)-x(pos))./step(pos);.99*(lb(neg)-x(neg))./step(neg)]);
        accepted=false;
        for z=1:30
            xn=x+alpha*step; fn=fun(xn);
            if norm(fn./rows)<(1-1e-4*alpha)*norm(ff), accepted=true; break; end
            alpha=alpha*.5;
        end
        if ~accepted, break; end
        x=xn;
    end
    [f,s,a]=fun(x); r.points{i,k}=struct('x',x,'state',s,'audit',a,'trace',trace);
    row=table(i,k,norm(f,Inf),it,s.lamda(2),'VariableNames',{'case_id','seed','residual','iterations','lambda_m'});
    r.rows=[r.rows;row]; fprintf('%d %d residual %.4g it %d lambda %.8f\n',i,k,norm(f,Inf),it,s.lamda(2));
 end
end
save(fullfile(fileparts(path),'newton_probe.mat'),'r'); writetable(r.rows,fullfile(fileparts(path),'newton_probe.csv'));
end
