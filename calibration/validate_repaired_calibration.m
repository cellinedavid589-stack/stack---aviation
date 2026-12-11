function q=validate_repaired_calibration(result_dir)
%VALIDATE_REPAIRED_CALIBRATION Conditional leave-one-out and grid checks.
% Same five CFD saved states; these are sensitivity checks, not independent
% experimental validation. Checks 2/3-parameter alternatives before selection.
d=load(fullfile(result_dir,'analysis.mat'),'r'); r=d.r;
d=load(fullfile(result_dir,'conductivity_candidates.mat'),'f'); f=d.f;
q=struct('leave_one_out',table(),'models',{cell(3,1)},'grid',table(),'baseline_unchanged_V',0);
opts=optimoptions('lsqnonlin','Display','off','MaxIterations',150,'MaxFunctionEvaluations',700, ...
    'FunctionTolerance',1e-10,'StepTolerance',1e-9,'OptimalityTolerance',1e-6, ...
    'FiniteDifferenceType','central','FiniteDifferenceStepSize',1e-4);
for z=1:3
    fit=f.models{z}; ids=fit.ids; trials=cell(5,1);
    for omitted=1:5
        subset=setdiff(1:5,omitted); best=[];
        starts=[fit.x;zeros(size(fit.x))];
        for ss=1:2
            fun=@(x) residual(x,ids,r,subset);
            [x,ssq,res,flag,out]=lsqnonlin(fun,starts(ss,:),f.search_lb(ids),f.search_ub(ids),opts);
            if isempty(best)||ssq<best.SSE
                best=struct('x',x,'SSE',ssq,'residual',res,'exitflag',flag,'optimizer_output',out);
            end
        end
        assert(best.exitflag>0);
        omitted_error=residual(best.x,ids,r,omitted); p=decode(best.x,ids,r.parameters);
        best.omitted_error_mV=omitted_error; best.parameters=p; trials{omitted}=best;
        q.leave_one_out=[q.leave_one_out;table(string(fit.name),r.targets.source_column(omitted),omitted_error, ...
            p.kinetics.i0_a_A_m2Pt,p.kinetics.i0_c_A_m2Pt,p.geometry.proton_conductivity_scale, ...
            'VariableNames',{'candidate','omitted_case','prediction_error_mV','i0_a_A_m2Pt','i0_c_A_m2Pt','conductivity_scale'})];
    end
    q.models{z}=struct('name',fit.name,'trials',{trials}, ...
        'LOO_RMSE_mV',sqrt(mean(cellfun(@(p) p.omitted_error_mV^2,trials))), ...
        'jacobian_column_correlation',corrcoef(fit.jacobian), ...
        'normalized_jacobian_singular_values',svd(fit.jacobian./vecnorm(fit.jacobian)));
    fprintf('%s LOO RMSE %.5f mV\n',fit.name,q.models{z}.LOO_RMSE_mV);
end
% The simplest low-error candidate is checked on 20/40 and 40/80 grids.
selected=f.models{1}; p=selected.parameters; fine=r.field_numerics; fine.N_a=40; fine.N_c=80;
q.selected_fields=cell(5,1); q.fine_fields=cell(5,1);
for i=1:5
    pt=r.points{i}; base=pemfc_potential_batch(pt.boundary,pt.water,1,r.parameters,r.field_numerics,[]);
    q.baseline_unchanged_V=max(q.baseline_unchanged_V,abs(base.V_cell_V-pt.electrical.V_cell_V));
    a=pemfc_potential_batch(pt.boundary,pt.water,1,p,r.field_numerics,[]);
    b=pemfc_potential_batch(pt.boundary,pt.water,1,p,fine,[]);
    q.selected_fields{i}=a; q.fine_fields{i}=b;
    assert(a.diagnostics.converged && b.diagnostics.converged);
    q.grid=[q.grid;table(r.targets.source_column(i),a.V_cell_V,b.V_cell_V,1e3*(b.V_cell_V-a.V_cell_V), ...
        a.diagnostics.max_residual_inf,a.diagnostics.max_charge_error_A_m2,a.diagnostics.max_power_error_W_m2, ...
        'VariableNames',{'source_column','V_20_40','V_40_80','difference_mV','residual_inf','charge_error_A_m2','power_error_W_m2'})];
end
q.core_tests=test_pemfc_potential();
save(fullfile(result_dir,'calibration_checks.mat'),'q','-v7.3');
writetable(q.leave_one_out,fullfile(result_dir,'leave_one_out.csv')); writetable(q.grid,fullfile(result_dir,'mesh_checks.csv'));
copyfile([mfilename('fullpath') '.m'],fullfile(result_dir,'source_used'));
disp(q.grid); fprintf('Baseline unchanged %.3g V\n',q.baseline_unchanged_V);
end

function res=residual(x,ids,r,subset)
p=decode(x,ids,r.parameters); voltage=zeros(numel(subset),1);
for k=1:numel(subset)
    i=subset(k); pt=r.points{i}; e=pemfc_potential_batch(pt.boundary,pt.water,1,p,r.field_numerics,[]);
    voltage(k)=e.V_cell_V;
end
res=1000*(voltage-r.targets.voltage_V(subset));
end

function p=decode(x,ids,p)
z=[0 0 0 .5]; z(ids)=x;
p.kinetics.i0_a_A_m2Pt=p.kinetics.i0_a_A_m2Pt*10^z(1);
p.kinetics.i0_c_A_m2Pt=p.kinetics.i0_c_A_m2Pt*10^z(2);
p.geometry.proton_conductivity_scale=10^z(3); p.kinetics.alpha_c=z(4);
end
