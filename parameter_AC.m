% compressorMapBuilder.m
%% Step1:：数据结构设计（创建空表框架）
%% 第一部分：数据结构设计（创建空表框架）
compressorData = table('Size', [0, 7],...
    'VariableNames', {'MassFlow', 'PressureRatio', 'Speed','Efficiency',...
                     'SurgeLine', 'ChokeLine', 'FeatureType'},...
    'VariableTypes', {'double', 'double', 'double', 'double',...
                     'logical', 'logical', 'string'});

%% 第二部分：数据融合算法（正确实现）
% 1. 喘振线处理（正确使用nan）
nSurge = size(surgePoints, 1);
surgeData = table(...
    surgePoints(:, 1), ...        % MassFlow
    surgePoints(:, 2), ...        % PressureRatio
    zeros(nSurge, 1), ...         % Speed(0初始化)
    zeros(nSurge, 1), ...         % Efficiency
    true(nSurge, 1), ...          % SurgeLine
    false(nSurge, 1), ...         % ChokeLine
    repmat("Surge", nSurge, 1), ... % FeatureType
    'VariableNames', compressorData.Properties.VariableNames);

compressorData = [compressorData; surgeData];

% 2. 阻塞线处理
Choke = size(chokePoints, 1);
chokeData = table(...
    chokePoints(:, 1), ...
    chokePoints(:, 2), ...
    zeros(Choke, 1), ... 
    zeros(Choke, 1), ...
    false(Choke, 1), ...
    true(Choke, 1), ...
    repmat("Choke", Choke, 1), ...
    'VariableNames', compressorData.Properties.VariableNames);

compressorData = [compressorData; chokeData];

% 3. 等转速线处理
% n=30\40\50\55\60\65\70\75\80krpm
for i = 1:9
    if i == 1
        speedValue = 30000;
    elseif i == 2
        speedValue = 40000;
    else
        speedValue =(i*5+35)*1000;
    end
nSpeed = size(isoSpeed{i}, 1);
speedData = table(...
    isoSpeed{i}(:, 1), ...        %  MassFlow
    isoSpeed{i}(:, 2), ...        % PressureRatio
    repmat(speedValue, nSpeed, 1), ...   % 固定转速值
    zeros(nSpeed, 1), ...           % Efficiency (0初始化）
    false(nSpeed, 1), ...
    false(nSpeed, 1), ...
    repmat('IsoSpeed',nSpeed, 1), ...
    'VariableNames', compressorData.Properties.VariableNames);
compressorData = [compressorData; speedData];
end

% 4. 等效率线处理
% eff=28\33\37\41\45\49\53\57\61\65\69\73%
for i = 1:12
    if i == 1
        effValue = 0.28;
    else
        effValue = 0.25+0.04*i;
    end
nEff = size(effContours{i}, 1);
effData = table(...
    effContours{i}(:, 1), ...      % MassFlow
    effContours{i}(:, 2), ...      % PressureRatio
    zeros(nEff, 1), ...            % Speed
    repmat(effValue, nEff, 1), ...   % 固定效率值
    false(nEff, 1), ...
    false(nEff, 1), ...
    repmat("IsoEff", nEff, 1), ...
    'VariableNames', compressorData.Properties.VariableNames);
compressorData = [compressorData; effData];
end


%% Step3：曲面重建
% 步骤1：数据预处理（处理0值）
% 标记需要重建的字段
needSpeedReconstruction = (compressorData.Speed == 0) & ~compressorData.SurgeLine & ~compressorData.ChokeLine;
needEffReconstruction = (compressorData.Efficiency == 0) & ~compressorData.SurgeLine & ~compressorData.ChokeLine;

% 步骤2：创建转速曲面（Speed = f(MassFlow, PressureRatio)）
% 使用已知转速点（等转速线）
knownSpeedIdx = contains(compressorData.FeatureType, "IsoSpeed");
F_Speed = scatteredInterpolant(...
    compressorData.MassFlow(knownSpeedIdx), ...
    compressorData.PressureRatio(knownSpeedIdx), ...
    compressorData.Speed(knownSpeedIdx), ...
    'natural', 'linear');

% 重建未知转速
if any(needSpeedReconstruction)
    compressorData.Speed(needSpeedReconstruction) = F_Speed(...
        compressorData.MassFlow(needSpeedReconstruction), ...
        compressorData.PressureRatio(needSpeedReconstruction));
end

% 步骤3：创建效率曲面（Efficiency = f(MassFlow, PressureRatio)）
% 使用已知效率点（等效率线）
knownEffIdx = contains(compressorData.FeatureType, "IsoEff");
F_Eff = scatteredInterpolant(...
    compressorData.MassFlow(knownEffIdx), ...
    compressorData.PressureRatio(knownEffIdx), ...
    compressorData.Efficiency(knownEffIdx), ...
    'natural', 'linear');

% 重建未知效率
if any(needEffReconstruction)
    compressorData.Efficiency(needEffReconstruction) = F_Eff(...
        compressorData.MassFlow(needEffReconstruction), ...
        compressorData.PressureRatio(needEffReconstruction));
end

% 步骤4：生成网格数据（自变量：MassFlow和PressureRatio）
mf_vals = linspace(min(compressorData.MassFlow), max(compressorData.MassFlow), 100);
pr_vals = linspace(min(compressorData.PressureRatio), max(compressorData.PressureRatio), 100);
[mf_grid, pr_grid] = meshgrid(mf_vals, pr_vals);

% 计算因变量网格
speed_grid = F_Speed(mf_grid, pr_grid);
eff_grid = F_Eff(mf_grid, pr_grid);

% 创建网格数据表
gridData = table(mf_grid(:), pr_grid(:), speed_grid(:), eff_grid(:), ...
    'VariableNames', {'MassFlow', 'PressureRatio', 'Speed', 'Efficiency'});

%% Step4：边界处理和物理约束
% 1. 喘振边界约束
surgeFit = fit(compressorData.MassFlow(compressorData.SurgeLine), ...
               compressorData.PressureRatio(compressorData.SurgeLine), ...
               'pchipinterp');

% 2. 阻塞边界约束
chokeFit = fit(compressorData.MassFlow(compressorData.ChokeLine), ...
               compressorData.PressureRatio(compressorData.ChokeLine), ...
               'pchipinterp');

% 3. 应用边界约束到网格数据
for i = 1:height(gridData)
    % 获取当前工作点
    mf = gridData.MassFlow(i);
    pr = gridData.PressureRatio(i);
    
    % 计算边界值
    surgePR = surgeFit(mf);
    chokePR = chokeFit(mf);
    
    % 应用边界约束
    if pr > surgePR
        gridData.Speed(i) = 0;  % 喘振区
        gridData.Efficiency(i) = 0;
    elseif pr < chokePR
        gridData.Speed(i) = 0;  % 阻塞区
        gridData.Efficiency(i) = 0;
    end
end

% 4. 物理合理性约束
% 转速范围约束
minSpeed = min(compressorData.Speed(compressorData.Speed > 0));
maxSpeed = max(compressorData.Speed);
gridData.Speed(gridData.Speed > 0) = max(min(gridData.Speed(gridData.Speed > 0), maxSpeed), minSpeed);

% 效率范围约束 (0.25-0.95)
gridData.Efficiency(gridData.Efficiency > 0) = min(max(gridData.Efficiency(gridData.Efficiency > 0), 0.25), 0.95);

%% Step4:创建并保存插值函数转速、效率

    % 1. 创建插值网格
mf_vals = linspace(min(gridData.MassFlow), max(gridData.MassFlow), 100);
pr_vals = linspace(min(gridData.PressureRatio), max(gridData.PressureRatio), 100);
[mf_grid, pr_grid] = ndgrid(mf_vals, pr_vals);
    
    % 2. 准备数据矩阵 (转置为NDGRID格式)
speed_matrix = reshape(gridData.Speed, [length(pr_vals), length(mf_vals)])';
eff_matrix = reshape(gridData.Efficiency, [length(pr_vals), length(mf_vals)])';
    
    % 3. 创建插值函数
    F_speed = griddedInterpolant(mf_grid, pr_grid, speed_matrix, 'linear');
    F_eff = griddedInterpolant(mf_grid, pr_grid, eff_matrix, 'linear');
    
    % 4. 保存模型数据
    %save('compressorModelData.mat', 'F_speed', 'F_eff', 'surgeFit', 'chokeFit');

%% Step4：模型验证与可视化
    % 计算整个网格的值
    speed_vals = F_speed(mf_grid, pr_grid);
    eff_vals = F_eff(mf_grid, pr_grid);
    
    % 创建安全区域掩码
    safe_region = zeros(size(mf_grid));
    for i = 1:size(mf_grid, 1)
        for j = 1:size(mf_grid, 2)
            mf = mf_grid(i, j);
            pr = pr_grid(i, j);
            surgePR = surgeFit(mf);
            chokePR = chokeFit(mf);
            safe_region(i, j) = (pr >= surgePR) && (pr <= chokePR);
        end
    end
    
    % 1. 转速曲面图
    figure
    surf(mf_grid, pr_grid, speed_vals, 'EdgeColor', 'none')
    hold on
    scatter3(gridData.MassFlow, gridData.PressureRatio, gridData.Speed, 10, 'r', 'filled')
    title('压缩机转速曲面')
    xlabel('流量 (kg/s)')
    ylabel('压比')
    zlabel('转速 (RPM)')
    colorbar
    view(-30, 30)
    
    % 2. 效率曲面图
   % 创建二维等高线图
figure
hold on

% 绘制等高线图，使用contourf填充颜色
contourf(mf_grid, pr_grid, eff_vals, 20, 'LineStyle', 'none')
colormap(jet) % 使用jet颜色映射

% 添加等高线标签
[C, h] = contour(mf_grid, pr_grid, eff_vals, 10, 'LineColor', 'k', 'LineWidth', 0.5);
clabel(C, h, 'FontSize', 8, 'Color', 'k', 'LabelSpacing', 300);

% 添加数据点（二维散点图）
%scatter(gridData.MassFlow, gridData.PressureRatio, 20, 'r', 'filled', 'MarkerEdgeColor', 'k')

% 添加标题和标签
title('压缩机效率图')
xlabel('流量 (kg/s)')
ylabel('压比')

% 添加颜色条
colorbar
caxis([min(eff_vals(:)), max(eff_vals(:))]) % 设置颜色范围

% 添加网格
grid on
box on

% 设置图形美观
set(gca, 'FontSize', 12, 'FontWeight', 'bold')
hold off
    
