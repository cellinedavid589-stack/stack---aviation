function bundle = run_thermal_reference_stage3(output_dir,make_plots)
%RUN_THERMAL_REFERENCE_STAGE3 单片7层+两板热瞬态参考模型独立入口。
% 调用bundle=run_thermal_reference_stage3()；默认执行全部算例/精度对照，
% 输出到本目录results下的新时间戳目录，并绘制保存PNG/FIG。
% 可传output_dir字符路径、make_plots逻辑值；false只跳过绘图。
% 输出bundle为参数、模型、数值配置、三组运行结果、检查表的struct。
% 工况见thermal_ref_cases，参数见thermal_ref_parameters；本函数负责IO。
% 不读取旧系统，不新增global；MATLAB求解失败直接抛出实际错误。
if nargin<1 || isempty(output_dir)
    output_dir = fullfile(fileparts(mfilename('fullpath')),'results', ...
        ['stage3_' char(datetime('now','Format','yyyyMMdd_HHmmss'))]);
end
if nargin<2, make_plots = true; end
if ~exist(output_dir,'dir'), mkdir(output_dir); end
p = thermal_ref_parameters();
[experiments,cfg] = thermal_ref_cases();
m = thermal_ref_build(p,cfg.reference_multiplier*cfg.base_cells);
fprintf('Stage3: MATLAB %s; %d internal volumes, two independent plates.\n',version,m.n_internal);
timer = tic;
runs = cell(size(experiments));
for k = 1:numel(experiments)
    fprintf('Running %s ...\n',experiments(k).name);
    runs{k} = thermal_ref_solve(m,experiments(k),cfg.t_s,cfg.solver,'ode15s');
end
fprintf('Checking space/time accuracy and independent energy balances ...\n');
verification = thermal_ref_verify(p,m,experiments,cfg,runs);
bundle = struct('parameters',p,'model',m,'experiments',experiments,'configuration',cfg, ...
    'runs',{runs},'verification',verification,'matlab_version',version, ...
    'computed_at',char(datetime('now','Format','yyyy-MM-dd HH:mm:ss')), ...
    'elapsed_compute_s',toc(timer),'output_directory',output_dir);
figs = gobjects(0);
if make_plots, figs = plot_thermal_reference_stage3(bundle); end
save_thermal_reference_stage3(bundle,figs,output_dir);
if ~isempty(figs), close(figs); end
disp(verification.spatial);
disp(verification.temporal);
disp(verification.maxstep);
fprintf('Saved %s\nCompute time %.3f s\n',output_dir,bundle.elapsed_compute_s);
end
