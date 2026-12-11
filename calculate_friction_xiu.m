function y=calculate_friction_xiu(Re,x) 
% 子函数:矩阵通道摩擦系数修正后系数   
if  Re <= 2000
    y = -0.707*x^3+1.96*x^2-1.87*x+1.5;
else
    y = -0.0781*x^3+0.203*x^2-0.224*x+1.1;   
end
end