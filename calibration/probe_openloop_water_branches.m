function report=probe_openloop_water_branches(output_dir)
%PROBE_OPENLOOP_WATER_BRANCHES Check seeds on both sides of lambda_a=4.
% Original equations/acceptance tolerance; diagnostics only, no production
% retry policy or constitutive changes. Starts near the saved stalled point.
data=load(fullfile(output_dir,'water_point_analysis.mat'),'report'); old=data.report;
p=old.point; x=old.points{3}.diagnostics.x;
targets=[3,3.9,3.99,4.01,4.1,5]; rows=struct([]); points=cell(numel(targets),1);
for k=1:numel(targets)
    guess=x; guess(15:16)=guess(15:16)+(targets(k)-5*sum(x(15:16)))/10;
    [~,initial]=pemfc_water_flux_residual(guess,p.boundary,p.geometry,p.material);
    [s,d]=pemfc_water_steady(p.boundary,p.geometry,p.material,struct('max_iterations',500),initial);
    row=struct('initial_lambda_a',targets(k),'final_lambda_a',s.lamda(3), ...
        'valid',d.valid,'residual',d.scaled_residual_inf,'reason',d.optimizer_output.reason);
    if isempty(rows), rows=row; else, rows(end+1)=row; end %#ok<AGROW>
    points{k}=struct('initial',initial,'state',s,'diagnostics',d);
end
% One-sided residual limits: change only anode mean lambda by +/-epsilon.
epsilon=1e-9; residuals=zeros(16,2);
for k=1:2
    xx=x; xx(15:16)=xx(15:16)+(4+(2*k-3)*epsilon-5*sum(x(15:16)))/10;
    residuals(:,k)=pemfc_water_flux_residual(xx,p.boundary,p.geometry,p.material);
end
report=struct('experiments',struct2table(rows),'points',{points}, ...
    'one_sided_lambda_a',[4-epsilon,4+epsilon],'one_sided_residuals',residuals, ...
    'residual_jump_inf',norm(diff(residuals,1,2),Inf));
save(fullfile(output_dir,'water_branch_probe.mat'),'report');
writetable(report.experiments,fullfile(output_dir,'water_branch_probe.csv'));
disp(report.experiments); fprintf('One-sided residual jump: %.12g\n',report.residual_jump_inf);
end
