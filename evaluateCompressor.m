%% 创建独立的压缩机评估函数
function [speed, eff, status] = evaluateCompressor(massFlow, pressureRatio)
    % 持久变量存储模型数据
    global F_speed F_eff surgeFit chokeFit
    
    % 如果模型未加载，从文件加载
    if isempty(F_speed)
        modelData = load('compressorModelData.mat');
        F_speed = modelData.F_speed;
        F_eff = modelData.F_eff;
        surgeFit = modelData.surgeFit;
        chokeFit = modelData.chokeFit;
    end
    
    % 检查工作点是否在安全区内
    surgePR = surgeFit(massFlow);
    chokePR = chokeFit(massFlow);
    
    if pressureRatio > surgePR
        status = "SURGE";
        speed = 0;
        eff = 0;
    elseif pressureRatio < chokePR
        status = "CHOKE";
        speed = 0;
        eff = 0;
    else
        status = "NORMAL";
        speed = F_speed(massFlow, pressureRatio);
        eff = F_eff(massFlow, pressureRatio);
        
        % 应用物理约束
        eff = max(min(eff, 0.95), 0.25);  % 效率约束在25%-95%之间
    end
end