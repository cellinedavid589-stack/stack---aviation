function report=analyze_openloop_water_failure(output_dir)
%ANALYZE_OPENLOOP_WATER_FAILURE Isolate a captured point without model edits.
% Runs numerical difference-step/iteration controls and the original default
% cold guess. Saves residual/domain/branch diagnostics. No production cache
% replacement, changed equations, relaxed tolerance or model state advance.
root=fileparts(fileparts(mfilename('fullpath'))); addpath(root);
data=load(fullfile(output_dir,'water_failure_point.mat'),'point'); p=data.point;
if isfile(fullfile(output_dir,'trajectory_failure.mat'))
    data=load(fullfile(output_dir,'trajectory_failure.mat'),'failure_event');
    p.boundary.T_K=data.failure_event.diagnostics.heat.T_M_K(p.cell_id);
end
b=p.boundary; g=p.geometry; m=p.material;
rows=struct([]); points=cell(0,1);
hvalues=[1e-5,1e-6,1e-7,5e-8,1e-8,1e-9,1e-10];
for k=1:numel(hvalues)+1
    num=p.numerics; initial=p.initial; label='original_warm';
    if k<=numel(hvalues), num.difference_step=hvalues(k);
    else, initial=[]; label='default_cold'; num.difference_step=1e-7; end
    num.max_iterations=500;
    [s,d]=pemfc_water_steady(b,g,m,num,initial);
    Tc=b.T_K-273.15;
    cs=m.P_ref_Pa*10^(1.4454e-7*Tc^3-9.1837e-5*Tc^2+.02953*Tc-2.1794)/(m.R_J_mol_K*b.T_K);
    activity=min(s.C_vap([4 8])/cs,1)+2*[s.s_c(3),s.s_a(3)];
    row=struct('initial',label,'difference_step',num.difference_step,'valid',d.valid, ...
        'residual',d.scaled_residual_inf,'domain',d.domain_valid,'iterations',d.optimizer_output.iterations, ...
        'reason',d.optimizer_output.reason,'lambda_c',s.lamda(1),'lambda_m',s.lamda(2), ...
        'lambda_a',s.lamda(3),'activity_c',activity(1),'activity_a',activity(2));
    if isempty(rows), rows=row; else, rows(end+1)=row; end %#ok<AGROW>
    points{end+1,1}=struct('state',s,'diagnostics',d,'numerics',num); %#ok<AGROW>
end
report=struct('point',p,'experiments',struct2table(rows),'points',{points});
save(fullfile(output_dir,'water_point_analysis.mat'),'report');
writetable(report.experiments,fullfile(output_dir,'water_point_analysis.csv'));
disp(b); disp(report.experiments);
end
