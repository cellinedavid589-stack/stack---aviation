function y = calculate_hyd_parameter(T,i)
% 根据空气温度计算标准大气氢气的相关物性
%  输入参数说明：T 温度 单位：K；
%  输入参数说明：i=1，2，3，4，5 密度(kg/m3)，粘度(Pa·s)，比热 kJ/(kg·K)，导热系数 W/(m·K)，Pr
% 拟合参数说明1:y1密度 单位：kg/m3；y2 空气粘度 单位：Pa·s
% 拟合参数说明2:y3 氢气的比热 单位：kJ/(kg·K)；y4 导热系数 单位：W/(m·K);
% 注：温度为-50-100摄氏度
t = T-273.15; % 温度单位转化摄氏度
p1 = [9.33998599439784e-07	-0.000329214635854342	0.0876306197478991];
p2 = [-1.60801820728282e-11	2.02729796918767e-08	8.40558350840336e-06];
p3 = [-2.69607843137234e-05	0.00576568627450974	14.1725000000000];
p4 = [-4.52556022408944e-07	0.000511171918767507	0.167283981092437];
p5 = [-1.92577030812321e-06	-0.000103711484593838	0.719138655462185];
y = 0;
if i==1
    for k=2:-1:0
        y = y + p1(3-k)*power(t,k);
    end
else if i==2
        for k=2:-1:0
            y = y + p2(3-k)*power(t,k);
        end  
else if i==3
        for k=2:-1:0
            y = y + p3(3-k)*power(t,k);
        end
else if i==4
        for k=2:-1:0
            y = y + p4(3-k)*power(t,k);
        end
else if i==5
        for k=2:-1:0
            y = y + p5(3-k)*power(t,k);
        end
else
    fprintf("input error: i= %d, but i should be 1 for density ,2 for viscosity, 3 for specific heat capacity, 4 for conductivity,5 for Pr i= %d is not allowed,\i',i,i);");
end
end
end
end
end
          