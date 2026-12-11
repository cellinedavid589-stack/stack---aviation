function result=replay_xie_water_ramp(output_dir)
%REPLAY_XIE_WATER_RAMP Advance saved NTNP state from 198 through 210 s.
% output_dir: char/string directory for complete accepted window history,
% latest full state, CSV and any failed candidate/event. Uses the saved
% task, geometry, cooling (450 L/min), health and solver tolerances.
% Only the active water-diffusion endpoint differs from the original model.
% This is a restart window, not an independent 0-210 s or 1200 s flight.
% result: completed/failed, checkpoint origin, accepted rows and N-cell
% histories (time s, T K, V V, lambda dimensionless, heat W, water residual).
root=fileparts(fileparts(mfilename('fullpath'))); addpath(root); openloop_setup();
if nargin<1
    stamp=char(datetime('now','TimeZone','Asia/Shanghai','Format','yyyyMMdd_HHmmss_SSS'));
    output_dir=fullfile(root,'calibration_results',['xie_water_ramp_' stamp]);
end
if ~isfolder(output_dir), mkdir(output_dir); end
origin=fullfile(root,'calibration_results','aviation_water_failure_20261210_235155','trajectory_failure.mat');
old=load(origin,'sim','task','health','params','numerics');
sim=old.sim; task=old.task; health=old.health; params=old.params; numerics=old.numerics;
assert(sim.t_s==198 && task.dt_s==1,'WaterReview:Restart','Unexpected restart state/time step.');
result=struct('output_dir',output_dir,'origin',origin,'initial_t_s',sim.t_s, ...
    'model','lambda4_endpoint_1p622456_20261211','completed',false,'failed',false, ...
    'initial_min_lambda',min(sim.cache.performance.water.lamda,[],'all'), ...
    'history',{cell(0,1)},'rows',table());
failure_event=[]; failed_candidate=[]; watch=tic;
save_checkpoint();
try
    while sim.t_s<210
        [candidate,sample]=pemfc_stage1_step(sim,task,health,params,numerics,@observe);
        if ~sample.accepted || ~sample.diagnostics.valid
            failed_candidate=struct('state',candidate,'sample',sample);
            error('WaterReview:StepInvalid','Step %.9g s was not valid.',sample.t_s);
        end
        % Commit only accepted states; record every step before continuing.
        sim=candidate; w=sim.cache.performance.water;
        water=sample.performance.internal_diagnostics.water;
        residual=cellfun(@(d) d.scaled_residual_inf,water.cells);
        balance=cellfun(@(d) d.audit.total_balance_mol_m2_s,water.cells);
        item=struct('t_s',sim.t_s,'j_A_m2',sample.boundary_input.j_A_m2, ...
            'T_cell_K',sample.thermal.T_rep_K,'V_cell_V',sample.performance.V_cell_V, ...
            'lambda_c_m_a',w.lamda,'s_c',w.s_c,'s_a',w.s_a, ...
            'Q_applied_W',sample.thermal.shared.Q_applied_W, ...
            'Q_from_performance_W',sample.thermal.shared.Q_from_performance_W, ...
            'water_residual_inf',residual,'water_balance_mol_m2_s',balance, ...
            'coupling',sample.coupling,'valid',true);
        result.history{end+1,1}=item;
        I=item.j_A_m2*params.shared.A_act; T=item.T_cell_K;
        row=table(sim.t_s,item.j_A_m2,I*sum(item.V_cell_V),mean(T),max(T), ...
            max(residual),max(abs(balance)),w.lamda(334,1),w.lamda(334,2),w.lamda(334,3), ...
            sum(item.Q_applied_W),sum(item.Q_from_performance_W), ...
            'VariableNames',{'t_s','j_A_m2','gross_power_W','T_mean_K','T_max_K', ...
            'max_water_residual_inf','max_water_balance_mol_m2_s','lambda_c_334','lambda_m_334', ...
            'lambda_a_334','heat_applied_W','heat_from_performance_W'});
        result.rows=[result.rows;row];
        save_checkpoint();
        fprintf('XIE_RAMP t=%g power=%.6f kW water_res=%.3g lambda_a_334=%.8f\n', ...
            sim.t_s,row.gross_power_W/1e3,row.max_water_residual_inf,row.lambda_a_334);
    end
    result.completed=true;
catch err
    result.failed=true; result.identifier=err.identifier; result.message=err.message;
    token=regexp(err.message,'Cell (\d+) water solve failed','tokens','once');
    if ~isempty(token) && isstruct(failure_event) && isfield(failure_event.diagnostics,'heat')
        cell_id=str2double(token{1});
        capture_openloop_water_failure(cell_id,output_dir,failure_event.diagnostics.heat.T_M_K(cell_id));
    end
    fprintf('XIE_RAMP_FAILURE %s: %s\n',err.identifier,err.message);
end
result.last_accepted_t_s=sim.t_s; result.elapsed_s=toc(watch);
save_checkpoint();
copyfile([mfilename('fullpath') '.m'],fullfile(output_dir,'replay_xie_water_ramp.m'));
disp(rmfield(result,{'history','rows'}));

    function save_checkpoint()
        save(fullfile(output_dir,'ramp_checkpoint.mat'),'sim','task','health','params', ...
            'numerics','result','failure_event','failed_candidate','-v7.3');
        if ~isempty(result.rows), writetable(result.rows,fullfile(output_dir,'ramp_history.csv')); end
    end
    function observe(event)
        if strcmp(event.phase,'coupling_hard_failure'), failure_event=event; end
    end
end
