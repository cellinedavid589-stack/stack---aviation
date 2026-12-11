% 燃料电池高空环境及空压机模型
function [power,eff] = enviroment_ac(h,P_inlet_ca,Q_cathode_in)
% 参数说明：h  飞行高度 m；P_inlet_ca 电堆阴极进口 Pa,Q_cathode_in 电堆阴极进口干空气质量流量 kg/s
% Step 1: Calculate Enviroment parameters

T0 = 15+273.15;     % 海平面温度 K
P0 = 101325;        % 海平面气压 Pa

if h < 11000
    Tf = T0-0.0065*h;         % 高空飞行温度 K
    Pf = P0*(Tf/T0)^5.2559;   % 高空飞行气压 Pa
elseif h < 20000
    Tf = 216.65;
    Pf = 22632*exp(-1.5679e-04*(h-11000));
else
    disp("The flight altitude is too high!");
end

% Step 2: Caculate environment air parameter
cp_air = -3.612e-10*Tf^3.0+7.897e-07*Tf^2.0-0.0003288*Tf+1.0417;    % 空气的比热容 kJ/kgK
gamma_air = 1.877e-10*Tf^3.0-3.837e-07*Tf^2.0+0.0001469*Tf+1.385;   % 空气的绝热系数 
density_air_in = Pf/1000/0.2869/Tf;  % kg/m3

% Step 3: Air Compressor Model
pressureRatio = P_inlet_ca/Pf; % 空压机的压缩比
massFlow = Q_cathode_in*1000;       % 空压机的进气质量 g/s

[speed, eff, status] = evaluateCompressor(massFlow, pressureRatio);
if status == "NORMAL" && speed > 0 && eff > 0
    % 等熵压缩功
    work_ideal = cp_air * Tf * (pressureRatio^((gamma_air-1)/gamma_air) - 1); 
    % 实际功率 W
    power = (massFlow * work_ideal) / eff;
else
    power = 0;  % 非正常工作区功率为0
end
end

