function v = thermal_ref_verify(p,m,experiments,cfg,runs)
%THERMAL_REF_VERIFY 结构、热流符号、解析稳态、网格和时间精度对照。
% 输入p/m/cfg为参数/模型/数值配置，experiments为算例数组，runs为cell。
% 输出v为数值诊断和table；不打印、不保存，不设置任意通过/不通过阈值。
% 网格对照使用指数时间解消除时间积分误差；时间对照使用固定最细网格。
% 模态解和ode15s共享空间模型；连续稳态解提供独立的空间/符号核对。
C_layer = p.area_m2*p.layer.thickness_m.*p.layer.rho_kg_m3.*p.layer.cp_J_kgK;
C_plate = p.area_m2*p.plate.thickness_m.*p.plate.solid_fraction ...
    .*p.plate.rho_kg_m3.*p.plate.cp_J_kgK;
v.structure.internal_capacity_J_K = sum(C_layer);
v.structure.plate_capacity_J_K = C_plate;
v.structure.total_capacity_J_K = sum(m.C_J_K);
v.structure.capacity_count_residual_J_K = sum(m.C_J_K)-sum(C_layer)-sum(C_plate);
v.structure.source_sum_residual = full(max(abs(sum(m.source_map,1)-1)));
v.structure.internal_flux_cancellation_W_K = norm(full(sum(m.K_W_K,1)'-sum(m.cool_map,2)),inf);
v.structure.matrix_symmetry_W_K = norm(m.K_W_K-m.K_W_K',inf);
v.structure.min_face_conductance_W_K = min(m.face_G_W_K);
v.structure.coolant_heat_for_plate_1K_warmer_W = m.cool_G_W_K.';
v.structure.coolant_heat_for_inlet_1K_warmer_W = -m.cool_G_W_K.';
% 直接用同温初态的RHS检查：源刚打开时，界面温差为0，热先储存在CCL。
q0 = experiments(2).Q_layer_W(1,:).';
dT0 = (m.source_map*q0)./m.C_J_K;
v.structure.initial_internal_heating_K_s = sum(m.C_J_K(m.internal).*dT0(m.internal))/m.C_internal_J_K;
v.structure.initial_CCL_heating_K_s = sum(q0)/C_layer(5);
v.structure.initial_plate_heating_K_s = dT0(m.plates).';
v.equilibrium_max_temperature_change_K = max(abs(runs{1}.theta_K(:)));
v.equilibrium_max_heat_W = max(abs(runs{1}.Q_cool_W(:)));
% 两侧同时互换且将热源层序反转，温度/热流应镜像，而不是规定均分。
mirror = experiments(2); mirror.Q_layer_W = fliplr(mirror.Q_layer_W);
rmirror = thermal_ref_solve(m,mirror,cfg.t_s,cfg.solver,'modal');
modal_step = thermal_ref_solve(m,experiments(2),cfg.t_s,cfg.solver,'modal');
v.mirror_temperature_residual_K = max(abs(rmirror.theta_K-fliplr(modal_step.theta_K)),[],'all');
v.mirror_heat_residual_W = max(abs(rmirror.Q_to_plate_W-fliplr(modal_step.Q_to_plate_W)),[],'all');
% 同结构改为膜中心对称热源，只作对称性检查，不改变正式CCL算例。
symmetric = experiments(2); symmetric.Q_layer_W = [0 0 0 100 0 0 0];
rsym = thermal_ref_solve(m,symmetric,cfg.t_s,cfg.solver,'modal');
v.symmetric_side_heat_difference_W = max(abs(rsym.Q_to_plate_W(:,1)-rsym.Q_to_plate_W(:,2)));
% 最慢/最快半离散模态来自实际含接触和两块板的矩阵，非单层估计。
D = spdiags(1./sqrt(m.C_J_K),0,m.n_state,m.n_state);
[vectors,E] = eig(full(D*m.K_W_K*D));
[rates,order] = sort(diag(E)); vectors = vectors(:,order);
v.mode_times_s = 1./rates;
nmodes = min(8,numel(rates));
internal_fraction = sum(vectors(m.internal,1:nmodes).^2,1).';
left_fraction = vectors(1,1:nmodes).'.^2;
right_fraction = vectors(end,1:nmodes).'.^2;
v.leading_modes = table((1:nmodes).',v.mode_times_s(1:nmodes), ...
    internal_fraction,left_fraction,right_fraction,'VariableNames', ...
    {'mode_index','time_constant_s','internal_capacity_weighted_fraction', ...
    'left_plate_capacity_weighted_fraction','right_plate_capacity_weighted_fraction'});
v.steady_exact = thermal_ref_steady_exact(p,q0.',experiments(2).coolant_inlet_K(1,:));
steady_theta = m.K_W_K\(m.source_map*q0); % 本组两侧入口和初温相同。
Tbase = experiments(2).initial_K;
v.steady_discrete_CCL_K = Tbase+sum(steady_theta(m.internal).*full(m.layer_mean_weights(:,5)));
v.steady_discrete_CCL_error_K = v.steady_discrete_CCL_K-v.steady_exact.T_CCL_mean_K;
v.steady_discrete_heat_W = [m.face_G_W_K(1)*(steady_theta(2)-steady_theta(1)), ...
    m.face_G_W_K(end)*(steady_theta(end-1)-steady_theta(end))];
v.steady_discrete_heat_error_W = v.steady_discrete_heat_W-v.steady_exact.Q_to_plate_W;
ng = numel(cfg.mesh_multipliers); nm = 5;
series = cell(ng,1); raw = zeros(ng,5); finest = cfg.reference_multiplier*cfg.base_cells;
for j = 1:ng
    mesh = cfg.mesh_multipliers(j)*cfg.base_cells;
    mg = thermal_ref_build(p,mesh);
    if isequal(mesh,finest)
        rr = modal_step;
    else
        rr = thermal_ref_solve(mg,experiments(2),cfg.t_s,cfg.solver,'modal');
    end
    series{j} = [rr.T_internal_mean_K rr.T_CCL_mean_K rr.T_plate_K rr.Q_to_plate_W];
    stat = mg.K_W_K\(mg.source_map*q0);
    ccl_steady = Tbase+sum(stat(mg.internal).*full(mg.layer_mean_weights(:,5)));
    raw(j,:) = [sum(mesh) max(mg.dx_m)*1e6 ccl_steady ...
        abs(ccl_steady-v.steady_exact.T_CCL_mean_K) max(abs(rr.energy_residual_J))];
end
delta = NaN(ng,nm); diff_finest = zeros(ng,nm);
for j = 1:ng
    err = max(abs(series{j}-series{end}),[],1);
    diff_finest(j,:) = [err(1:2) max(err(3:4)) err(5:6)];
    if j>1
        err = max(abs(series{j}-series{j-1}),[],1);
        delta(j,:) = [err(1:2) max(err(3:4)) err(5:6)];
    end
end
v.spatial = array2table([cfg.mesh_multipliers(:) raw diff_finest delta], ...
    'VariableNames',{'multiplier','n_internal','max_dx_um','steady_CCL_K', ...
    'steady_CCL_error_K','max_energy_residual_J','mean_diff_finest_K', ...
    'CCL_diff_finest_K','plate_diff_finest_K','left_heat_diff_finest_W', ...
    'right_heat_diff_finest_W','mean_change_previous_K','CCL_change_previous_K', ...
    'plate_change_previous_K','left_heat_change_previous_W','right_heat_change_previous_W'});
% 固定空间离散，对停热算例进行独立的容差收紧和最大步长对照。
exact = thermal_ref_solve(m,experiments(3),cfg.t_s,cfg.solver,'modal');
nt = numel(cfg.time_RelTol); temp = zeros(nt,10);
for j = 1:nt
    op = cfg.solver;
    op.RelTol = cfg.time_RelTol(j); op.AbsTol_K = cfg.time_AbsTol_K(j); op.AbsTol_J = cfg.time_AbsTol_J(j);
    rr = thermal_ref_solve(m,experiments(3),cfg.t_s,op,'ode15s');
    temp(j,:) = temporal_row(rr,exact,op);
end
names = {'RelTol','AbsTol_K','MaxStep_s','max_state_error_K','CCL_error_K', ...
    'mean_error_K','side_heat_error_W','cool_energy_error_J','max_energy_residual_J','accepted_steps'};
v.temporal = array2table(temp,'VariableNames',names);
temp = zeros(numel(cfg.maxstep_values_s),10);
for j = 1:numel(cfg.maxstep_values_s)
    op = cfg.solver; op.MaxStep_s = cfg.maxstep_values_s(j);
    rr = thermal_ref_solve(m,experiments(3),cfg.t_s,op,'ode15s');
    temp(j,:) = temporal_row(rr,exact,op);
end
v.maxstep = array2table(temp,'VariableNames',names);
v.exact_modal_max_energy_residual_J = max(abs(exact.energy_residual_J));
v.output_samples = sample_results(runs);
end

function row = temporal_row(r,x,op)
% 同一输出时刻的绝对最大误差；容差是积分器设置，不是验收阈值。
row = [op.RelTol op.AbsTol_K op.MaxStep_s ...
    max(abs(r.theta_K-x.theta_K),[],'all') ...
    max(abs(r.T_CCL_mean_K-x.T_CCL_mean_K)) ...
    max(abs(r.T_internal_mean_K-x.T_internal_mean_K)) ...
    max(abs(r.Q_to_plate_W-x.Q_to_plate_W),[],'all') ...
    max(abs(r.E_cool_side_J-x.E_cool_side_J),[],'all') ...
    max(abs(r.energy_residual_J)) sum(r.solver_stats.accepted_steps)];
end

function tab = sample_results(runs)
% 用预先包含在输出网格中的时刻取样，避免额外插值解释。
times = [0 .001 .01 .1 1 10 60 60.001 60.01 60.1 61 70 120];
rows = []; case_name = strings(0,1);
for k = 1:numel(runs)
    r = runs{k};
    for t = times
        [~,j] = min(abs(r.t_s-t));
        rows(end+1,:) = [r.t_s(j) r.T_internal_mean_K(j) r.T_CCL_mean_K(j) ...
            r.T_plate_K(j,:) r.Q_to_plate_W(j,:) r.Q_cool_W(j,:) ...
            r.T_cool_out_K(j,:) r.E_input_J(j) r.E_cool_J(j) ...
            r.delta_E_solid_J(j) r.energy_residual_J(j)]; %#ok<AGROW>
        case_name(end+1,1) = string(r.name); %#ok<AGROW>
    end
end
tab = [table(case_name) array2table(rows,'VariableNames', ...
    {'time_s','T_mean_K','T_CCL_K','T_plate_L_K','T_plate_R_K','Q_to_plate_L_W', ...
    'Q_to_plate_R_W','Q_cool_L_W','Q_cool_R_W','T_out_L_K','T_out_R_K', ...
    'E_input_J','E_cool_J','delta_E_solid_J','energy_residual_J'})];
end
