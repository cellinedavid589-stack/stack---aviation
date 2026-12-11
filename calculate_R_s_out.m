function Rst_out = calculate_R_s_out(x, ratio_S_xout_local)
% 计算第i+1处的T型歧管出气流道汇流的水头阻力系数
%   输入参数说明x：Q_out(i+1)/Q_out(i)
% 面积比由调用方根据对应流体几何显式传入。
K=2*ratio_S_xout_local/(ratio_S_xout_local+0.5*cos(3/8*pi));
Rst_out=K*(1-x^2.0-(1-x)^2.0*ratio_S_xout_local*cos(3/8*pi))+(1-x)^2.0*ratio_S_xout_local^2.0-1;
end
