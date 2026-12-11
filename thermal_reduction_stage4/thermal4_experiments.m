function [experiments,cfg] = thermal4_experiments()
%THERMAL4_EXPERIMENTS 阶段4给定输入、初态和数值实验设置。
% 每段输入u=u0+uc*cos(omega*(t-a))，u为[7层W;两侧入口温差K]。
% 无输入；输出5个实验及cfg。第三阶段3个工况原样复用。
% 冷却单侧+5 K是实验扰动；物性、流量、h不改变。初态字段uniform或steady100。
[~,old] = thermal_ref_cases();
cfg.cells = old.base_cells*16;
cfg.coarse_cells = old.base_cells*8;
cfg.solver = old.solver;
cfg.tight_solver = struct('RelTol',1e-10,'AbsTol_K',1e-12,'AbsTol_J',1e-9,'MaxStep_s',0.1);
cfg.transition_s = [0.001 0.003 0.01 0.03 0.1 0.3 1 3 10];
cfg.benchmark_repeats = 5;
cfg.base_t_s = old.t_s;
experiments = cell(1,5);
experiments{1} = thermal4_case('equilibrium',0);
experiments{2} = thermal4_case('source_step',0);
experiments{3} = thermal4_case('heating_cooling',0);
experiments{4} = thermal4_case('smooth_source',1);
experiments{5} = thermal4_case('coolant_step',0);
end
