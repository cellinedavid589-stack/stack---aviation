function y = calculate_air_parameter(T,i)
% 根据空气温度计算标准大气干空气的相关物性
%  输入参数说明：T 温度 单位：K；
%  输入参数说明：i=1，2，4，5 密度(kg/m3)，粘度(Pa·s)，比热 kJ/(kg·K)，导热系数 W/(m·K)
% 拟合参数说明1:y1密度 单位：kg/m3；y2 空气粘度 单位：Pa·s
% 拟合参数说明2:y3 空气的比热 单位：kJ/(kg·K)；y4 导热系数 单位：W/(m·K);
% 注：温度为-50-100摄氏度
t = T-273.15; % 温度单位转化摄氏度
p1 = [1.42279411764708e-05	-0.00486977941176471	1.29680514705882];
p2 = [-1.83823529411737e-11	4.95808823529411e-08	1.71797794117647e-05];
p4 = [-2.38795518207250e-08	7.88057422969187e-05	0.0243705252100840];
p5 = [1.32352941176478e-06	-0.000332352941176473	0.709669117647059];
y = 0;
if i==1
    for k=2:-1:0
        y = y + p1(3-k)*power(t,k);
    end
else if i==2
        for k=2:-1:0
            y = y + p2(3-k)*power(t,k);
        end
else if i==4
        for k=2:-1:0
            y = y + p4(3-k)*power(t,k);
        end
else if i==5
        for k=2:-1:0
            y = y + p5(3-k)*power(t,k);
        end
else if i==3
        p3 = [1.013 1.013 1.013 1.009 1.009 1.009 1.009 1.013 1.013 1.013 1.017 1.017 1.017 1.022 1.022 1.022];
        num1 = floor((t+50)/10);
        num2 = (t+50)/10-num1;
        y = p3(num1+1)+(p3(num1+2)-p3(num1+1))*num2;
else
    fprintf("input error: i= %d, but i should be 1 for density ,2 for viscosity, 3 for specific heat capacity, 4 for conductivity,5 for Pr i= %d is not allowed,\i',i,i);");
end
end
end
end
end

          