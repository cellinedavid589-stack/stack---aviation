function f=fit_repaired_conductivity(result_dir)
%FIT_REPAIRED_CONDUCTIVITY Compare coupled conductivity/kinetic candidates.
% Same five stored water roots, same geometry, no adjustment to gas pressure
% losses or water parameters. Coordinates: log10 i0a/i0a0, log10 i0c/i0c0,
% log10 conductivity factor, alpha_c. Saves all multistart outcomes.
d=load(fullfile(result_dir,'analysis.mat'),'r'); r=d.r;
models={struct('name','cathode_i0_conductivity','ids',[2 3]), ...
    struct('name','anode_i0_conductivity','ids',[1 3]), ...
    struct('name','two_exchange_conductivity','ids',[1 2 3]), ...
    struct('name','cathode_i0_alpha_conductivity','ids',[2 3 4])};
lb=[-3 -6 log10(.2) .05]; ub=[5 4 log10(10) .95]; base=[0 0 0 .5];
starts=[base;1 -2 log10(2) .4;3 -3 log10(.7) .7];
opts=optimoptions('lsqnonlin','Display','off','MaxIterations',150,'MaxFunctionEvaluations',700, ...
    'FunctionTolerance',1e-10,'StepTolerance',1e-9,'OptimalityTolerance',1e-6, ...
    'FiniteDifferenceType','central','FiniteDifferenceStepSize',1e-4);
f=struct('result_dir',result_dir,'models',{cell(size(models))},'summary',table(),'search_lb',lb,'search_ub',ub, ...
    'trials',{cell(numel(models),3)});
for z=1:numel(models)
    model=models{z}; ids=model.ids; best=[];
    for ss=1:size(starts,1)
        x0=starts(ss,ids); fun=@(x) residual(x,ids,base,r,1:5); watch=tic;
        [x,ssq,res,flag,out,~,jac]=lsqnonlin(fun,x0,lb(ids),ub(ids),opts);
        par=base; par(ids)=x;
        trial=struct('parameters',decode(par,r.parameters),'x',x,'ids',ids,'full_coordinates',par, ...
            'residual_mV',res,'SSE_mV2',ssq,'exitflag',flag,'optimizer_output',out,'jacobian',full(jac),'elapsed_s',toc(watch));
        f.trials{z,ss}=trial;
        if isempty(best)||trial.SSE_mV2<best.SSE_mV2, best=trial; end
        fprintf('%s start%d RMSE=%.5f max=%.5f i0a=%.6g i0c=%.6g kappa=%.6g alpha=%.6g %.1fs\n', ...
            model.name,ss,sqrt(mean(res.^2)),max(abs(res)),trial.parameters.kinetics.i0_a_A_m2Pt, ...
            trial.parameters.kinetics.i0_c_A_m2Pt,trial.parameters.geometry.proton_conductivity_scale, ...
            trial.parameters.kinetics.alpha_c,trial.elapsed_s);
    end
    best.name=model.name; best.bound_hit=any(abs(best.x-lb(ids))<1e-4|abs(best.x-ub(ids))<1e-4);
    best.jacobian_singular_values=svd(best.jacobian); f.models{z}=best;
    f.summary=[f.summary;table(string(model.name),numel(ids),sqrt(mean(best.residual_mV.^2)),max(abs(best.residual_mV)), ...
        best.parameters.kinetics.i0_a_A_m2Pt,best.parameters.kinetics.i0_c_A_m2Pt,best.parameters.geometry.proton_conductivity_scale, ...
        best.parameters.kinetics.alpha_c,best.bound_hit, ...
        'VariableNames',{'candidate','parameters_fitted','RMSE_mV','max_error_mV','i0_a_A_m2Pt','i0_c_A_m2Pt', ...
        'proton_conductivity_scale','alpha_c','bound_hit'})];
    save(fullfile(result_dir,'conductivity_candidates.mat'),'f','-v7.3'); writetable(f.summary,fullfile(result_dir,'conductivity_candidates.csv'));
end
copyfile([mfilename('fullpath') '.m'],fullfile(result_dir,'source_used'));
disp(f.summary);
end

function res=residual(x,ids,base,r,subset)
z=base; z(ids)=x; p=decode(z,r.parameters); voltage=zeros(numel(subset),1);
for k=1:numel(subset)
    i=subset(k); pt=r.points{i}; e=pemfc_potential_batch(pt.boundary,pt.water,1,p,r.field_numerics,[]);
    voltage(k)=e.V_cell_V;
end
res=1000*(voltage-r.targets.voltage_V(subset));
end

function p=decode(z,p)
p.kinetics.i0_a_A_m2Pt=p.kinetics.i0_a_A_m2Pt*10^z(1);
p.kinetics.i0_c_A_m2Pt=p.kinetics.i0_c_A_m2Pt*10^z(2);
p.geometry.proton_conductivity_scale=10^z(3); p.kinetics.alpha_c=z(4);
end
