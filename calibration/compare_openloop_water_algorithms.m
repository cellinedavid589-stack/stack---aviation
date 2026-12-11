function report=compare_openloop_water_algorithms(output_dir)
%COMPARE_OPENLOOP_WATER_ALGORITHMS Independent trust-region diagnostic.
% Original residual and existing final acceptance; requires Optimization
% Toolbox for this optional diagnostic only. Does not change project solver.
data=load(fullfile(output_dir,'water_point_analysis.mat'),'report'); old=data.report;
p=old.point; b=p.boundary; g=p.geometry; m=p.material;
report=struct('toolbox_available',license('test','Optimization_Toolbox'),'rows',table());
if ~report.toolbox_available, save(fullfile(output_dir,'water_algorithm_probe.mat'),'report'); return; end
fun=@(x)pemfc_water_flux_residual(x,b,g,m);
x0=old.points{3}.diagnostics.initial_x;
J=zeros(16); h=1e-7;
for j=1:16
    xp=x0; xm=x0; xp(j)=xp(j)+h; xm(j)=xm(j)-h;
    J(:,j)=(fun(xp)-fun(xm))/(2*h);
end
rowscale=max(vecnorm(J,2,2),1e-8);
opts=optimoptions('fsolve','Algorithm','trust-region-dogleg','Display','off', ...
    'FunctionTolerance',1e-14,'StepTolerance',1e-14,'OptimalityTolerance',1e-12, ...
    'MaxIterations',500,'MaxFunctionEvaluations',20000);
records=struct([]); points=cell(3,1);
for k=1:3
    seed=x0;
    if k>1
        seed=old.points{3}.diagnostics.x; target=4+(2*k-5)*.01;
        seed(15:16)=seed(15:16)+(target-5*sum(seed(15:16)))/10;
    end
    [x,~,flag,output]=fsolve(@(y) fun(y)./rowscale,seed,opts);
    [res,s]=fun(x);
    record=struct('seed',k,'exitflag',flag,'iterations',output.iterations, ...
        'residual',norm(res,Inf),'meets_original_residual',norm(res,Inf)<1e-9,'lambda_a',s.lamda(3));
    if isempty(records), records=record; else, records(end+1)=record; end %#ok<AGROW>
    points{k}=struct('x',x,'state',s,'residual',res,'output',output);
end
report.rows=struct2table(records); report.points=points;
save(fullfile(output_dir,'water_algorithm_probe.mat'),'report');
writetable(report.rows,fullfile(output_dir,'water_algorithm_probe.csv')); disp(report.rows);
end
