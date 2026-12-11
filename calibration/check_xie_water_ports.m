function checks=check_xie_water_ports(output_dir)
%CHECK_XIE_WATER_PORTS Check shared-relation wiring through public performance.
% output_dir: char/string output directory; requires completed review.mat.
% Uses the five saved SI cases and their own electrical parameters. Verifies
% independent/public entry agreement and that an intentionally unfinished
% water solve is rejected. No fitting, physical-time advance or old-result
% update. Output checks contains numerical evidence; MAT/CSV are written here.
root=fileparts(fileparts(mfilename('fullpath')));
addpath(root,fullfile(root,'pemfc_potential'));
if nargin<1, output_dir=fullfile(root,'calibration_results','xie_water_continuity_20261211'); end
data=load(fullfile(root,'calibration_results','water_flux_repair_20261210_105629_628','flux_repair.mat'),'r');
prior=data.r; data=load(fullfile(output_dir,'review.mat'),'report'); reference=data.report;
checks=struct('rows',table(),'failure_rejected',false);
num=struct('mode','cached_fast','verbose_timing',false,'potential',prior.field_numerics);
for k=1:5
    pt=prior.points{k,1}; in=pt.input;
    p=struct('n',1,'A_act',pt.geometry.A_act_m2,'model','potential_field','potential',prior.parameters);
    in.health=pemfc_stage1_health(1,1,linspace(0,p.potential.geometry.L_c_m,num.potential.N_c+1).');
    [out,cache,d,t]=pemfc_stage1_performance(in,p,num,[]);
    [warm,~,dw]=pemfc_stage1_performance(in,p,num,cache);
    voltage_delta=abs(out.V_cell_V-reference.electrical.V_cell_V(k));
    warm_delta=abs(warm.V_cell_V-out.V_cell_V);
    assert(d.valid && dw.valid && strcmp(t.water_solver,'flux_steady'));
    assert(voltage_delta<1e-8 && warm_delta<1e-8,'WaterReview:PortMismatch', ...
        'Equivalent explicit and public calls disagree.');
    checks.rows=[checks.rows;table(string(prior.targets.source_column(k)),voltage_delta,warm_delta, ...
        t.water_residual_inf,'VariableNames',{'source_column','public_minus_independent_abs_V', ...
        'warm_minus_cold_abs_V','scaled_water_residual_inf'})];
end
bad=num; bad.water_numerics=struct('max_iterations',1);
try
    pemfc_stage1_performance(in,p,bad,[]);
catch err
    if ~strcmp(err.identifier,'OutputV:WaterNotConverged'), rethrow(err); end
    checks.failure_rejected=true; checks.failure_identifier=err.identifier;
end
assert(checks.failure_rejected,'WaterReview:FailurePublished','Invalid water solve was not rejected.');
checks.static=checkcode(mfilename('fullpath'),'-id');
save(fullfile(output_dir,'port_checks.mat'),'checks');
writetable(checks.rows,fullfile(output_dir,'port_checks.csv'));
copyfile([mfilename('fullpath') '.m'],fullfile(output_dir,'source_used','check_xie_water_ports.m'));
disp(checks.rows); fprintf('Unfinished water solve rejected: %d\n',checks.failure_rejected);
end
