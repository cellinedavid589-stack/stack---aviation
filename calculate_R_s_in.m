function Rst_in = calculate_R_s_in(x)
% 计算第i处的T型歧管进气流道的水头阻力系数
%   输入参数说明x：Q_in(i+1)/Q_in(i)
Rst_in=x^2.0-1.5*x+0.5;
end