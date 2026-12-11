%% 绘制航空任务循环次数与 ECSA 保有率的关系
clear;
clc;

%% 用户设置
result_mat_file = [ ...
    'C:\Users\jialin yang\Desktop\mdocument\CCL\life_results_fast_clean\' ...
    'ccl_aviation_cell175_40missions_20260811\' ...
    'ccl_aviation_cell175_40missions_40missions.mat'];

% 如需保存图片，将此项改为 true。图片保存在本脚本所在文件夹。
save_png = false;
png_name = 'aviation_ECSA_retention_vs_mission.png';

%% 读取并检查数据
if exist(result_mat_file,'file') ~= 2
    error('ECSAPlot:FileNotFound','找不到结果文件：%s',result_mat_file);
end

data = load(result_mat_file,'mission_summary');
if ~isfield(data,'mission_summary') || ~istable(data.mission_summary)
    error('ECSAPlot:MissingMissionSummary', ...
        '结果文件中不存在表格变量 mission_summary。');
end

mission_summary = data.mission_summary;
required_fields = {'mission','ECSA_retention'};
if ~all(ismember(required_fields,mission_summary.Properties.VariableNames))
    error('ECSAPlot:MissingFields', ...
        'mission_summary 必须包含 mission 和 ECSA_retention 字段。');
end

mission = double(mission_summary.mission(:));
ecsa_retention = double(mission_summary.ECSA_retention(:));
valid = isfinite(mission) & isfinite(ecsa_retention);
mission = mission(valid);
ecsa_retention = ecsa_retention(valid);

if isempty(mission)
    error('ECSAPlot:NoValidData','没有可用于绘图的有效 ECSA 数据。');
end

[mission,order] = sort(mission);
ecsa_retention = ecsa_retention(order);

%% 绘图
figure('Color','w','Name','ECSA degradation versus mission cycle');
plot(mission,100*ecsa_retention,'-o', ...
    'LineWidth',1.8, ...
    'MarkerSize',5, ...
    'MarkerFaceColor',[0.15 0.45 0.75], ...
    'Color',[0.15 0.45 0.75]);
grid on;
box on;
xlabel('飞行任务循环次数');
ylabel('ECSA 保有率 (%)');
title('航空飞行剖面循环下的 ECSA 衰退');

xlim([min(mission),max(mission)]);
y_min = max(0,floor(100*min(ecsa_retention)/5)*5-5);
ylim([y_min,105]);

final_label = sprintf('  第 %g 次：%.2f%%', ...
    mission(end),100*ecsa_retention(end));
text(mission(end),100*ecsa_retention(end),final_label, ...
    'HorizontalAlignment','left', ...
    'VerticalAlignment','bottom', ...
    'FontWeight','bold');

fprintf('\nECSA 循环衰退绘图完成。\n');
fprintf('初始 ECSA 保有率：%.6f（%.2f%%）\n', ...
    ecsa_retention(1),100*ecsa_retention(1));
fprintf('最终 ECSA 保有率：%.6f（%.2f%%），循环次数：%g\n', ...
    ecsa_retention(end),100*ecsa_retention(end),mission(end));
fprintf('累计 ECSA 降幅：%.2f 个百分点\n', ...
    100*(ecsa_retention(1)-ecsa_retention(end)));

if save_png
    script_dir = fileparts(mfilename('fullpath'));
    png_file = fullfile(script_dir,png_name);
    exportgraphics(gcf,png_file,'Resolution',300);
    fprintf('图片已保存：%s\n',png_file);
end
