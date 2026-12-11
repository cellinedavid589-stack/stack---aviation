function result = run_coolant_flow_study(output_dir)
%RUN_COOLANT_FLOW_STUDY Independent 350-cell coolant/thermal manual example.
% Optional output_dir: new directory path (char). No arguments creates a
% timestamped calibration_results directory. Returns summary with output path.
% Reads the accepted 198 s snapshot only for parameters and frozen voltage.
% Runs 75/85 C, 450/600/750/900 L/min hydraulics, fixed-source equilibria,
% estimator edge cases, cache checks and a CONSTRUCTED 300 s thermal history.
% Saves MAT/CSV/PNG, including accepted history before a failed candidate.
% No electrochemistry, water, flight driver publication or physical fitting.
root=fileparts(fileparts(mfilename('fullpath'))); addpath(root); openloop_setup();
if nargin<1
    output_dir=fullfile(root,'calibration_results',['coolant_flow_study_',char(datetime('now','Format','yyyyMMdd_HHmmss'))]);
end
assert(~isfolder(output_dir),'CoolantStudy:OutputExists','Use a new output directory.');
mkdir(output_dir);
result=struct('output_dir',output_dir,'complete',false);
source_files={'flow_u_coolant_in.m','pemfc_coolant_response_map.m', ...
    'pemfc_coolant_flow_estimate.m','calibration/run_coolant_flow_study.m', ...
    'calibration/plot_coolant_flow_study.m', ...
    'pemfc_stage1_legacy_coolant.m','single_stack_flow_loop.m','physical_par_weg.m', ...
    'calculate_R_s_in.m','calculate_R_s_out.m','calculate_R_c_in.m','calculate_R_c_out.m', ...
    'calculate_friction_co.m','thermal_shared_mean3/thermal_shared_build.m', ...
    'thermal_shared_mean3/thermal_shared_step.m','thermal_shared_mean3/thermal_shared_observe.m'};
for file_index=1:numel(source_files)
    destination=fullfile(output_dir,'source_used',source_files{file_index});
    if ~isfolder(fileparts(destination)), mkdir(fileparts(destination)); end
    copyfile(fullfile(root,source_files{file_index}),destination);
end
source_file=fullfile(root,'calibration_results','aviation_water_failure_20261210_235155','trajectory_failure.mat');
s=load(source_file,'sim','params');
assert(s.sim.t_s==198,'CoolantStudy:AcceptedTime','Expected the accepted 198 s state.');
params=s.params; n=params.shared.n; area=params.shared.A_act;
I198=1.3e4*area; V198=s.sim.coupling_memory.V_cell_V(:);
Q_cell=I198*(1.23-V198); Q_high=sum(Q_cell); weights=Q_cell/Q_high;
config=struct('source_file',source_file,'source_time_s',198,'source_description', ...
    'Frozen Q_from_V from accepted 198 s; not actual applied-source history', ...
    'Q_cell_frozen_W',Q_cell,'E_source_V',1.23,'Q_low_constructed_W',72000, ...
    'T_in_K',[348.15;358.15],'T_initial_K',[353.15;363.15], ...
    'T_mean_target_K',[353.15;363.15],'flow_grid_m3_s',[450;600;750;900]/60000, ...
    'transient_description','Constructed: 72 kW 0-60 s, ramp to frozen-198 heat 60-90 s, hold to 210 s, ramp down to 240 s, hold to 300 s');
maps=cell(2,1); transients=cell(2,4); active_history=[]; failed_candidate=[];
hydraulic_rows=struct([]); thermal_rows=struct([]); estimator_rows=struct([]);
checks=struct(); sensitivity_rows=struct([]);
save(fullfile(output_dir,'study.mat'),'result','config','params','-v7.3');
try
    for c=1:2
        fprintf('COOLANT_STUDY mapping inlet %.1f C\n',config.T_in_K(c)-273.15);
        maps{c}=pemfc_coolant_response_map(params.flow,params.thermal, ...
            config.T_in_K(c),config.flow_grid_m3_s,weights);
        map=maps{c};
        for k=1:numel(config.flow_grid_m3_s)
            sample=map.samples(k); f=sample.flow; d=f.info.distribution;
            Lmin=d.Q_cell_kg_s/sample.boundary.rho_kg_m3*60000;
            row=struct('T_in_C',map.T_in_K-273.15,'flow_L_min',map.volume_flow_m3_s(k)*60000, ...
                'branch_min_L_min',min(Lmin),'branch_mean_L_min',mean(Lmin), ...
                'branch_max_L_min',max(Lmin),'max_min_ratio',max(Lmin)/min(Lmin), ...
                'flow_cv',std(Lmin,1)/mean(Lmin),'branch334_L_min',Lmin(334), ...
                'branch335_L_min',Lmin(335),'delta_p_kPa',f.delta_p_Pa/1000, ...
                'pump_kW',sample.pump_power_W/1000,'iterations',f.info.iterations, ...
                'solver_residual_Pa',f.info.final_residual, ...
                'mass_residual_kg_s',sample.audit.mass_total_residual_kg_s, ...
                'node_mass_residual_kg_s',sample.audit.mass_node_residual_max_kg_s, ...
                'loop_residual_Pa',sample.audit.loop_residual_max_Pa, ...
                'pressure_residual_Pa',sample.audit.branch_pressure_residual_max_Pa, ...
                'in_friction_sum_kPa',sum(d.manifold_in_dp_friction_Pa(2:end))/1000, ...
                'in_local_sum_kPa',sum(d.manifold_in_dp_local_Pa(2:end))/1000, ...
                'out_friction_sum_kPa',sum(d.manifold_out_dp_friction_Pa(2:end))/1000, ...
                'out_local_sum_kPa',sum(d.manifold_out_dp_local_Pa(2:end))/1000, ...
                'Re_channel_min',min(d.Re_channel),'Re_channel_max',max(d.Re_channel), ...
                'hydraulic_wall_s',sample.hydraulic_wall_s);
            hydraulic_rows=append_row(hydraulic_rows,row);
            bt=struct2table(d); bt.branch_index=(1:n+1)'; bt.board_index=(0:n)';
            bt.branch_L_min=Lmin;
            writetable(bt,fullfile(output_dir,sprintf('branches_%gC_%gLmin.csv',row.T_in_C,row.flow_L_min)));
            TM=map.T_in_K+Q_high*map.T_M_rise_K_W(:,k);
            TU=map.T_in_K+Q_high*map.uniform_T_M_rise_K_W(:,k);
            TB=map.T_in_K+Q_high*map.T_B_rise_K_W(:,k);
            cooling=sample.boundary.cp_J_kgK*f.m_dot_branch_kg_s.* ...
                (-expm1(-map.hA_W_K./(sample.boundary.cp_J_kgK*f.m_dot_branch_kg_s))).*(TB-map.T_in_K);
            thermal_rows=append_row(thermal_rows,struct('T_in_C',row.T_in_C,'flow_L_min',row.flow_L_min, ...
                'source_kW',Q_high/1000,'mean_C',mean(TM)-273.15,'max_C',max(TM)-273.15, ...
                'span_K',max(TM)-min(TM),'cell334_C',TM(334)-273.15, ...
                'uniform_mean_C',mean(TU)-273.15,'uniform_max_C',max(TU)-273.15, ...
                'limit_mean_C',map.T_in_K+Q_high*map.limit_mean_rise_K_W-273.15, ...
                'cooling_kW',sum(cooling)/1000,'energy_residual_W',sum(cooling)-Q_high, ...
                'rate_residual_K_s',sample.audit.steady_rate_residual_K_s_per_W*Q_high));
            writetable(table((1:n)',Q_cell,TM-273.15,TU-273.15, ...
                'VariableNames',{'cell_index','source_W','real_C','uniform_C'}), ...
                fullfile(output_dir,sprintf('temperature_%gC_%gLmin.csv',row.T_in_C,row.flow_L_min)));
        end
        % Parameter sensitivity only; never modify production thermal params.
        % Same 900 L/min split and same source, vary hA by a labelled factor.
        for factor=[1 2 4]
            tp=params.thermal; tp.h_W_m2K=tp.h_W_m2K*factor;
            b=map.samples(end).boundary; m=thermal_shared_build(tp,b);
            rise=-(m.A\(m.B*Q_cell));
            sensitivity_rows=append_row(sensitivity_rows,struct('T_in_C',map.T_in_K-273.15, ...
                'hA_factor',factor,'flow_L_min',900,'mean_C',map.T_in_K+mean(rise(m.im))-273.15, ...
                'max_C',map.T_in_K+max(rise(m.im))-273.15, ...
                'frozen_property_inlet_for_target_C',config.T_mean_target_K(c)-mean(rise(m.im))-273.15));
        end
        save(fullfile(output_dir,'study.mat'),'maps','hydraulic_rows','thermal_rows','sensitivity_rows','-append');
    end
    fprintf('COOLANT_STUDY checking estimator and cache invalidation\n');
    electrical=struct('n',n,'A_act_m2',area,'E_source_V',config.E_source_V, ...
        'initial_stack_voltage_V',sum(V198));
    for c=1:2
        map=maps{c}; bounds=[map.volume_flow_m3_s(1),map.volume_flow_m3_s(end)];
        demand=struct('t_s',199,'j_A_m2',1.3e4,'T_mean_target_K',config.T_mean_target_K(c));
        history=struct('t_s',[197;198;198.5;199;200;198.6;198.8], ...
            'current_A',[I198*ones(5,1);0;I198], ...
            'gross_power_W',I198*[sum(V198)+1;sum(V198);1;1;1;1;NaN], ...
            'accepted',[true;true;false;true;true;true;true]);
        base=pemfc_coolant_flow_estimate(demand,electrical,history,map,bounds);
        cases={'normal_target','startup','zero_current','no_voltage','invalid_heat', ...
            'interior_target','rising_current','flow_max_limit','low_load_34kW'};
        for k=1:numel(cases)
            l=demand; e=electrical; h=history;
            switch cases{k}
                case 'startup', h=[];
                case 'zero_current', l.j_A_m2=0; h=[]; e.initial_stack_voltage_V=[];
                case 'no_voltage', h=[]; e.initial_stack_voltage_V=[];
                case 'invalid_heat', h=[]; e.initial_stack_voltage_V=n*e.E_source_V+1;
                case 'interior_target'
                    l.T_mean_target_K=map.T_in_K+Q_high*mean(map.mean_rise_K_W(2:3));
                case 'rising_current', l.j_A_m2=1.316666666666667e4;
                case 'flow_max_limit'
                    l.T_mean_target_K=map.T_in_K+Q_high*(map.mean_rise_K_W(end)+map.limit_mean_rise_K_W)/2;
                case 'low_load_34kW', l.j_A_m2=demand.j_A_m2*34000/Q_high;
            end
            estimate=pemfc_coolant_flow_estimate(l,e,h,map,bounds);
            er=struct('T_in_C',map.T_in_K-273.15,'case_name',cases{k}, ...
                'target_C',l.T_mean_target_K-273.15,'estimate_valid',estimate.estimate_valid, ...
                'heat_W',estimate.heat_estimate_W,'flow_L_min',estimate.volume_flow_m3_s*60000, ...
                'predicted_mean_C',estimate.predicted_mean_K-273.15, ...
                'reachable',estimate.target_reachable,'status',estimate.status, ...
                'source',estimate.heat_source,'history_time_s',estimate.history_time_s, ...
                'recomputed_mean_C',NaN,'interpolation_error_K',NaN);
            if ismember(cases{k},{'interior_target','low_load_34kW'})
                refined=pemfc_coolant_response_map(params.flow,params.thermal,map.T_in_K,estimate.volume_flow_m3_s,weights);
                er.recomputed_mean_C=map.T_in_K+estimate.heat_estimate_W*refined.mean_rise_K_W-273.15;
                er.interpolation_error_K=er.recomputed_mean_C-er.predicted_mean_C;
            end
            estimator_rows=append_row(estimator_rows,er);
        end
        checks.history_time_s(c)=base.history_time_s;
        checks.frozen_heat_recovery_error_W(c)=base.heat_estimate_W-Q_high;
    end
    b=struct('T_in_K',config.T_in_K(1),'volume_flow_m3_s',config.flow_grid_m3_s(1));
    [~,cache]=pemfc_stage1_legacy_coolant(b,params.flow,true,[],0,0);
    [same,~]=pemfc_stage1_legacy_coolant(b,params.flow,true,cache,1,1);
    b.volume_flow_m3_s=config.flow_grid_m3_s(end);
    [changed,~]=pemfc_stage1_legacy_coolant(b,params.flow,true,cache,2,2);
    checks.hydraulic_same_reused=same.info.reused;
    checks.hydraulic_changed_reused=changed.info.reused;
    checks.hydraulic_changed_reason=changed.info.reuse_reason;
    % Reproduce a nonconverged one-iteration exit to inspect final arrays.
    [qx,qin,~,info]=flow_u_coolant_in(450,struct('single_stack',true,'verbose',false,'max_iterations',1));
    checks.one_iteration_converged=info.converged;
    checks.one_iteration_mass_node_error_kg_s=max(abs(qin-[qin(2:end);0]-qx));
    checks.one_iteration_returned_residual_error_Pa=norm( ...
        info.distribution.manifold_in_dp_total_Pa(2:end)+info.distribution.manifold_out_dp_total_Pa(2:end) ...
        +diff(info.distribution.channel_dp_total_Pa)-info.final_residual_vector,inf);
    save(fullfile(output_dir,'study.mat'),'estimator_rows','checks','-append');
    for c=1:2
        for scenario=1:4
            k=[1 4 1 4]; sample=maps{c}.samples(k(scenario)); b=sample.boundary;
            uniform=scenario>2;
            if uniform, b.m_dot_kg_s(:)=sum(b.m_dot_kg_s)/(n+1); end
            fprintf('COOLANT_STUDY thermal %.0f C %.0f L/min uniform=%d\n',b.T_in_K-273.15,config.flow_grid_m3_s(k(scenario))*60000,uniform);
            state=thermal_shared_initial(params.thermal,config.T_initial_K(c)); cache=[];
            initial_model=thermal_shared_build(params.thermal,b);
            initial_observation=thermal_shared_observe(params.thermal,initial_model,state,nan(n,1),b);
            pump=sample.pump_power_W; if uniform, pump=NaN; end
            active_history=struct('t_s',0,'T_M_K',state.T_K(2:2:end), ...
                'T_B_K',initial_observation.T_B_K,'T_out_K',initial_observation.T_out_K, ...
                'Q_cool_branch_W',initial_observation.Q_cool_W, ...
                'mean_K',config.T_initial_K(c),'max_K',config.T_initial_K(c), ...
                'source_W',NaN,'cooling_W',sum(initial_observation.Q_cool_W),'storage_W',NaN,'energy_residual_J',0, ...
                'flow_m3_s',config.flow_grid_m3_s(k(scenario)), ...
                'pump_W',pump,'uniform_diagnostic',uniform, ...
                'propagator_rebuild_s',[],'max_interval_energy_residual_J',0);
            for t=1:300
                if t<=60, Q=config.Q_low_constructed_W;
                elseif t<=90, Q=config.Q_low_constructed_W+(Q_high-config.Q_low_constructed_W)*(t-60)/30;
                elseif t<=210, Q=Q_high;
                elseif t<=240, Q=Q_high+(config.Q_low_constructed_W-Q_high)*(t-210)/30;
                else, Q=config.Q_low_constructed_W;
                end
                failed_candidate=struct('case_index',c,'scenario',scenario,'t_s',t,'source_W',Q);
                watch=tic;
                [next,o,cache]=thermal_shared_step(params.thermal,state,Q*weights,b,[t-1 t],cache);
                if ~o.propagator_cache_hit, active_history.propagator_rebuild_s(end+1)=toc(watch); end
                state=next; failed_candidate=[];
                active_history.t_s(end+1)=t; active_history.T_M_K(:,end+1)=o.T_M_K;
                active_history.T_B_K(:,end+1)=o.T_B_K; active_history.T_out_K(:,end+1)=o.T_out_K;
                active_history.Q_cool_branch_W(:,end+1)=o.Q_cool_W;
                active_history.mean_K(end+1)=mean(o.T_M_K); active_history.max_K(end+1)=max(o.T_M_K);
                active_history.source_W(end+1)=Q; active_history.cooling_W(end+1)=sum(o.Q_cool_W);
                active_history.storage_W(end+1)=sum(o.storage_M_W)+sum(o.storage_B_W);
                active_history.energy_residual_J(end+1)=o.residual_stack_J;
                active_history.max_interval_energy_residual_J=max(active_history.max_interval_energy_residual_J,abs(o.interval_residual_stack_J));
                if mod(t,60)==0
                    save(fullfile(output_dir,'active_history.mat'),'active_history','state','c','scenario','-v7.3');
                end
            end
            transients{c,scenario}=active_history;
            a=active_history; nt=numel(a.t_s);
            % Uniform split has no solved pump requirement: report NaN there.
            ht=table(a.t_s(:),a.mean_K(:)-273.15,a.max_K(:)-273.15, ...
                (max(a.T_M_K)-min(a.T_M_K)).',a.source_W(:),a.cooling_W(:),a.storage_W(:), ...
                a.energy_residual_J(:),repmat(a.flow_m3_s,nt,1),repmat(pump,nt,1), ...
                'VariableNames',{'t_s','mean_C','max_C','span_K','source_W','cooling_W','storage_W', ...
                'energy_residual_J','flow_m3_s','pump_W'});
            writetable(ht,fullfile(output_dir,sprintf('transient_case%d_scenario%d.csv',c,scenario)));
            save(fullfile(output_dir,'study.mat'),'transients','-append');
            if c==1 && scenario==1
                [~,same_o,~]=thermal_shared_step(params.thermal,state,Q*weights,b,[300 301],cache);
                changed_b=maps{c}.samples(end).boundary;
                watch=tic;
                [~,changed_o,~]=thermal_shared_step(params.thermal,state,Q*weights,changed_b,[300 301],cache);
                checks.thermal_changed_rebuild_s=toc(watch);
                checks.thermal_same_cache_hit=same_o.propagator_cache_hit;
                checks.thermal_changed_cache_hit=changed_o.propagator_cache_hit;
            end
        end
    end
    writetable(struct2table(hydraulic_rows),fullfile(output_dir,'hydraulic_summary.csv'));
    writetable(struct2table(thermal_rows),fullfile(output_dir,'thermal_summary.csv'));
    writetable(struct2table(estimator_rows),fullfile(output_dir,'estimator_checks.csv'));
    writetable(struct2table(sensitivity_rows),fullfile(output_dir,'hA_sensitivity.csv'));
    plot_coolant_flow_study(output_dir,maps,transients,config,Q_high);
    result.complete=true; result.Q_frozen_W=Q_high;
    save(fullfile(output_dir,'study.mat'),'result','checks','-append');
    fprintf('COOLANT_STUDY_COMPLETE %s\n',output_dir);
catch ME
    result.failure_identifier=ME.identifier; result.failure_message=ME.message;
    save(fullfile(output_dir,'failure.mat'),'result','maps','transients','active_history', ...
        'failed_candidate','hydraulic_rows','thermal_rows','estimator_rows','checks','-v7.3');
    rethrow(ME)
end
end

function rows=append_row(rows,row)
if isempty(rows), rows=row; else, rows(end+1)=row; end
end

