function report=audit_combined_flight_cooling(run_dir)
%AUDIT_COMBINED_FLIGHT_COOLING Frozen-source cooling capacity for saved flight.
% run_dir: completed combined-flight output. Uses the accepted source shape
% at 180 s and the final time, re-solving existing coolant hydraulics at
% 50..900 L/min and steady thermal response. Units are explicit in the table.
% This is an offline diagnostic range, not an approved pump operating range
% or a dynamic controller. No source/model/production-boundary changes.
root=fileparts(fileparts(mfilename('fullpath'))); addpath(root); openloop_setup();
z=load(fullfile(run_dir,'checkpoint.mat'),'params','result','rows');
assert(z.result.completed,'CombinedCooling:Incomplete','Use a completed window.');
assert(strcmp(openloop_source_identity(),z.result.source_digest), ...
    'CombinedCooling:SourceChanged','Use the same computational source version.');
times=intersect([180 z.result.last_accepted_t_s],z.rows.t_s);
q=[50 75 100 150 300 550 900].'/60000;
report=struct('run_dir',run_dir,'rows',table(),'maps',{cell(numel(times),1)});
for k=1:numel(times)
    t=times(k); v=load(fullfile(run_dir,'steps',sprintf('step_%04d.mat',round(t))),'sample');
    I=v.sample.boundary_input.j_A_m2*z.params.shared.A_act;
    heat=I*(1.23-v.sample.performance.V_cell_V(:));
    map=pemfc_coolant_response_map(z.params.flow,z.params.thermal, ...
        z.result.condition.T_coolant_in_K,q,heat);
    report.maps{k}=map; total=sum(heat);
    meanT=map.T_in_K+total*map.mean_rise_K_W;
    maxT=map.T_in_K+total*max(map.T_M_rise_K_W,[],1).';
    n=numel(q); pump=[map.samples.pump_power_W].';
    report.rows=[report.rows;table(repmat(t,n,1),repmat(total,n,1),q*60000,meanT,maxT,pump, ...
        repmat(map.T_in_K+total*map.limit_mean_rise_K_W,n,1), ...
        'VariableNames',{'source_t_s','frozen_heat_W','flow_L_min','steady_T_mean_K', ...
        'steady_T_max_K','model_pump_power_W','infinite_flow_T_mean_K'})];
end
writetable(report.rows,fullfile(run_dir,'cooling_capacity.csv'));
save(fullfile(run_dir,'cooling_capacity.mat'),'report','-v7');
copyfile([mfilename('fullpath') '.m'],fullfile(run_dir,'audit_combined_flight_cooling.m'));
disp(report.rows);
end
