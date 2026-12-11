function v = thermal4_assess(p,models,experiments,cfg,pairs)
%THERMAL4_ASSESS 降阶误差、变化速度、数值误差和成本独立对照。
% 输入p物性，models{reference,mean3,ccl4}，实验/config，主算例pairs。
% 输出v含table/struct和扫描诊断。只计算，不绘图保存或无条件打印。
% 成本中各模型预热后交错重复运行；公共观测相同，均不输出全厚度场。
ref = models{1}; red = models{2};
v.comparison = table(); v.candidate_comparison = table(); v.temporal = table();
for j = 1:numel(experiments)
    v.comparison = [v.comparison;thermal4_compare(pairs{j,1},pairs{j,2})];
    v.candidate_comparison = [v.candidate_comparison;thermal4_compare(pairs{j,1},pairs{j,3})];
    for k = 1:3
        exact = thermal4_solve(models{k},experiments{j},cfg.solver,'modal',false);
        row = thermal4_compare(exact,pairs{j,k}); row.Model = string(models{k}.kind);
        v.temporal = [v.temporal;row];
    end
end
% 独立调用原阶段3求解器，核对三个原算例的接续没有改变定义。
[old,c3] = thermal_ref_cases();
v.stage3_reuse = table();
for j = 1:3
    oldr = thermal_ref_solve(ref.full,old(j),experiments{j}.t_s,c3.solver,'ode15s');
    v.stage3_reuse = [v.stage3_reuse;thermal4_compare(oldr,pairs{j,1})];
end
v.ramp_scan = table(); v.candidate_ramp_scan = table();
for kind = {'source_ramp','coolant_ramp'}
    for tau = cfg.transition_s
        e = thermal4_case(kind{1},tau);
        a = thermal4_solve(ref,e,cfg.solver,'modal',false);
        b = thermal4_solve(red,e,cfg.solver,'modal',false);
        row = thermal4_compare(a,b); row.Transition_s = tau;
        v.ramp_scan = [v.ramp_scan;row];
        c = thermal4_solve(models{3},e,cfg.solver,'modal',false);
        row = thermal4_compare(a,c); row.Transition_s = tau;
        v.candidate_ramp_scan = [v.candidate_ramp_scan;row];
    end
end
% 新输入的空间与时间复核：包含最短源过渡、平滑源、单侧冷却阶跃。
checks = {thermal4_case('source_ramp',min(cfg.transition_s)),experiments{4},experiments{5}};
v.spatial = table(); v.spatial_error_change = table(); v.tight_time = table();
fine_ref=cell(size(checks)); coarse_ref=cell(size(checks));
for k = 1:3
    coarse = thermal4_prepare_modal(thermal4_build(p,cfg.coarse_cells,models{k}.kind));
    for j = 1:numel(checks)
        a = thermal4_solve(models{k},checks{j},cfg.solver,'modal',false);
        b = thermal4_solve(coarse,checks{j},cfg.solver,'modal',false);
        row = thermal4_compare(a,b); row.Model = string(models{k}.kind);
        v.spatial = [v.spatial;row];
        if k==1
            fine_ref{j}=a; coarse_ref{j}=b;
        else
            af=fine_ref{j}; bc=coarse_ref{j};
            dm=(b.T_internal_mean_K-bc.T_internal_mean_K)-(a.T_internal_mean_K-af.T_internal_mean_K);
            dt=(b.T_CCL_mean_K-bc.T_CCL_mean_K)-(a.T_CCL_mean_K-af.T_CCL_mean_K);
            dq=(b.Q_to_plate_W-bc.Q_to_plate_W)-(a.Q_to_plate_W-af.Q_to_plate_W);
            rr=table(string(checks{j}.name),string(models{k}.kind),max(abs(dm)),max(abs(dt)), ...
                max(abs(dq),[],'all'),'VariableNames',{'Case','Model','Mean_error_change_K','CCL_error_change_K','Q_error_change_W'});
            v.spatial_error_change=[v.spatial_error_change;rr];
        end
        ordinary = thermal4_solve(models{k},checks{j},cfg.solver,'ode15s',false);
        tight = thermal4_solve(models{k},checks{j},cfg.tight_solver,'ode15s',false);
        row = thermal4_compare(a,ordinary); row.Model = string(models{k}.kind); row.RelTol = cfg.solver.RelTol;
        v.tight_time = [v.tight_time;row];
        row = thermal4_compare(a,tight); row.Model = string(models{k}.kind); row.RelTol = cfg.tight_solver.RelTol;
        v.tight_time = [v.tight_time;row];
    end
end
% 关热后的反向热流：采样最小值及所在时间，不声称连续时间极值。
v.reverse = table();
for k = 1:3
    r = pairs{3,k}; ids = find(r.t_s>=60);
    [q,idx] = min(r.Q_to_plate_W(ids,2));
    v.reverse = [v.reverse;table(string(models{k}.kind),q,r.t_s(ids(idx))-60, ...
        'VariableNames',{'Model','Min_QR_W','Time_after_off_s'})];
end
% 固定时间窗口的最大差及正热源下的伪降温/反向热流，不据此自设验收阈值。
v.early_windows=table(); v.positivity=table();
edges=[0 0.001 0.01 0.1 1];
for k=2:3
    for event=[0 60]
        a=pairs{3,1}; b=pairs{3,k};
        for j=1:numel(edges)-1
            mask=a.t_s>=event+edges(j) & a.t_s<=event+edges(j+1);
            row=table(string(models{k}.kind),event,edges(j),edges(j+1), ...
                max(abs(b.T_internal_mean_K(mask)-a.T_internal_mean_K(mask))), ...
                max(abs(b.T_CCL_mean_K(mask)-a.T_CCL_mean_K(mask))), ...
                max(abs(b.Q_to_plate_W(mask,:)-a.Q_to_plate_W(mask,:)),[],'all'), ...
                'VariableNames',{'Model','Event_s','Window_from_s','Window_to_s','Mean_max_K','CCL_max_K','Q_max_W'});
            v.early_windows=[v.early_windows;row];
        end
    end
end
for k=1:3
    r=pairs{2,k}; mask=r.t_s<=0.1;
    v.positivity=[v.positivity;table(string(models{k}.kind), ...
        min(r.T_K(mask,:)-348.15,[],'all'),min(r.Q_to_plate_W(mask,1)), ...
        'VariableNames',{'Model','Minimum_rise_first_0p1s_K','Minimum_QL_first_0p1s_W'})];
end
% 热源阶跃的代数直通；动态状态初值连续，局部重构是否跳变由D决定。
du = zeros(9,1); du(5)=100;
v.step_feedthrough = struct('CCL_jump_K',red.P(2,:)*du, ...
    'mean_jump_K',red.P(1,:)*du,'plate_jump_K',red.P(3:4,:)*du, ...
    'Qplate_jump_W',red.P(5:6,:)*du,'field_jump_K',red.D*du, ...
    'field_jump_energy_J',ref.full.C_J_K'*(red.D*du));
v.candidate_structure = struct('capacity_J_K',sum(models{3}.C_energy_J_K), ...
    'CCL_jump_K',models{3}.P(2,:)*du,'Qplate_jump_W',models{3}.P(5:6,:)*du, ...
    'mean_R_error',models{3}.mean_constraint_R_error,'mean_D_error',models{3}.mean_constraint_D_error, ...
    'energy_R_error',models{3}.energy_map_R_error,'energy_D_error',models{3}.energy_map_D_error, ...
    'time_constants_s',sort(-1./models{3}.modal_lambda,'descend'));
v.structure = struct('mean_map_R_residual',red.mean_constraint_R_error, ...
    'mean_map_D_residual',red.mean_constraint_D_error, ...
    'energy_map_R_residual_J_K',red.energy_map_R_error, ...
    'energy_map_D_residual',red.energy_map_D_error, ...
    'ref_capacity_J_K',sum(ref.C_energy_J_K), ...
    'reduced_capacity_J_K',sum(red.C_energy_J_K), ...
    'ref_state_count',ref.n_state,'reduced_state_count',red.n_state, ...
    'reduced_time_constants_s',sort(-1./red.modal_lambda,'descend'));
% 平衡与稳态相同并非瞬态准确性的充分条件。
u = zeros(9,1); u(5)=100;
zs = -(red.A\(red.B*u)); xf = -(ref.A\(ref.B*u));
v.structure.steady_field_max_K = max(abs(red.R*zs+red.D*u-xf));
v.structure.max_instant_balance_ref_W = 0; v.structure.max_instant_balance_reduced_W = 0;
for j=1:numel(experiments)
    v.structure.max_instant_balance_ref_W = max(v.structure.max_instant_balance_ref_W,max(abs(pairs{j,1}.total_balance_residual_W)));
    v.structure.max_instant_balance_reduced_W = max(v.structure.max_instant_balance_reduced_W,max(abs(pairs{j,2}.total_balance_residual_W)));
end
for k=1:3, thermal4_solve(models{k},experiments{3},cfg.solver,'ode15s',false); end
timings = zeros(cfg.benchmark_repeats,3); steps = zeros(size(timings));
for j=1:cfg.benchmark_repeats
    order = circshift(1:3,j-1);
    for k=order
        r = thermal4_solve(models{k},experiments{3},cfg.solver,'ode15s',false);
        timings(j,k)=r.elapsed_common_output_s; steps(j,k)=sum(r.solver_steps);
    end
end
v.benchmark = table((1:cfg.benchmark_repeats)',timings(:,1),timings(:,2),timings(:,3),steps(:,1),steps(:,2),steps(:,3), ...
    'VariableNames',{'Repeat','Reference_s','Reduced_s','Candidate_s','Reference_steps','Reduced_steps','Candidate_steps'});
v.cost = struct('median_reference_s',median(timings(:,1)), ...
    'median_reduced_s',median(timings(:,2)),'median_ratio',median(timings(:,1))/median(timings(:,2)), ...
    'median_candidate_s',median(timings(:,3)),'candidate_ratio',median(timings(:,1))/median(timings(:,3)), ...
    'scope','ode15s + same output times + common outputs; excludes setup, full field, plotting and saving');
end
