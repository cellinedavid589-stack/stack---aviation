function [experiments,cfg] = thermal_ref_cases()
%THERMAL_REF_CASES 阶段3独立工况、初始条件与数值设置（不属于物性）。
% 无输入；输出experiments(1x3 struct)和cfg struct。
% 三算例：无源同温平衡、t=0施加CCL 100 W、加热60 s后冷却至120 s。
% 给定源按层均匀分布，其他层源为0；两侧入口348.15 K。
% 这些时间长度/网格/容差为数值实验设置，不是物理参数或验收门槛。
q = [0 0 0 0 100 0 0];
base = struct('name','','edges_s',[0 120], ...
    'Q_layer_W',zeros(1,7),'coolant_inlet_K',[348.15 348.15],'initial_K',348.15);
experiments = repmat(base,1,3);
experiments(1).name = 'equilibrium';
experiments(2).name = 'source_step'; experiments(2).Q_layer_W = q;
experiments(3).name = 'heating_cooling';
experiments(3).edges_s = [0 60 120];
experiments(3).Q_layer_W = [q;zeros(1,7)];
experiments(3).coolant_inlet_K = repmat([348.15 348.15],2,1);
cfg.base_cells = [8 2 2 8 2 2 8];
cfg.mesh_multipliers = [1 2 4 8 16];
cfg.reference_multiplier = 16;
% 在开热、停热后加密输出；输出采样不替代自适应时间积分。
early = logspace(-5,0,151).';
cfg.t_s = unique([0;early;(1:0.25:120).';60+early; ...
    0.001;0.01;0.1;1;10;60;60.001;60.01;60.1;61;70;120]);
cfg.solver = struct('RelTol',1e-8,'AbsTol_K',1e-10,'AbsTol_J',1e-7,'MaxStep_s',0.5);
cfg.time_RelTol = [1e-4 1e-6 1e-8];
cfg.time_AbsTol_K = [1e-6 1e-8 1e-10];
cfg.time_AbsTol_J = [1e-3 1e-5 1e-7];
cfg.maxstep_values_s = [0.5 0.1 0.02];
end
