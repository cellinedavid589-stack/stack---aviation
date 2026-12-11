function bundle = run_thermal_reduction_stage4(output_dir,make_plots)
%RUN_THERMAL_REDUCTION_STAGE4 独立执行阶段4降阶与全阶对照。
% output_dir可选字符路径，默认新时间戳；make_plots默认true。
% 输出bundle含参数/模型/算例/运行/核查。由本入口负责日志及外围IO。
% 自动添加同项目阶段3路径，物性单一来源；不读取旧系统或修改其文件。
root = fileparts(mfilename('fullpath'));
addpath(fullfile(fileparts(root),'thermal_reference_stage3'));
if nargin<1 || isempty(output_dir)
    output_dir = fullfile(root,'results',['stage4_' char(datetime('now','Format','yyyyMMdd_HHmmss'))]);
end
if nargin<2, make_plots = true; end
if ~exist(output_dir,'dir'), mkdir(output_dir); end
p = thermal_ref_parameters(); [experiments,cfg] = thermal4_experiments();
models = cell(1,3); setup_s=zeros(1,3); modal_setup_s=zeros(1,3);
kinds = {'reference','mean3','ccl4'};
for k=1:3
    t=tic; models{k}=thermal4_build(p,cfg.cells,kinds{k}); setup_s(k)=toc(t);
    t=tic; models{k}=thermal4_prepare_modal(models{k}); modal_setup_s(k)=toc(t);
end
fprintf('Stage4 MATLAB %s: reference %d temperatures; reduction %d.\n',version,models{1}.n_state,models{2}.n_state);
pairs = cell(numel(experiments),3);
for j=1:numel(experiments)
    fprintf('Paired run: %s\n',experiments{j}.name);
    for k=1:3
        pairs{j,k}=thermal4_solve(models{k},experiments{j},cfg.solver,'ode15s',true);
    end
end
fprintf('Checking numerical error, input speed dependence and compute cost ...\n');
v = thermal4_assess(p,models,experiments,cfg,pairs);
bundle=struct('parameters',p,'models',{models},'experiments',{experiments}, ...
    'configuration',cfg,'pairs',{pairs},'verification',v,'matlab_version',version, ...
    'setup_s',setup_s,'modal_setup_s',modal_setup_s, ...
    'computed_at',char(datetime('now','Format','yyyy-MM-dd HH:mm:ss')),'output_directory',output_dir);
figs=gobjects(0);
if make_plots, figs=plot_thermal_reduction_stage4(bundle); end
save_thermal_reduction_stage4(bundle,figs,output_dir);
if ~isempty(figs), close(figs); end
disp(v.comparison); disp(v.reverse); disp(v.ramp_scan); disp(v.cost);
fprintf('Saved %s\n',output_dir);
end
