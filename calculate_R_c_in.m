function Rc_in = calculate_R_c_in(x, ratio_S_xin_local)
% 计算第i处的T型单电池进口流道分流的水头阻力系数
%   输入参数说明x：Q_in(i+1)/Q_in(i)
% 面积比由调用方根据对应流体几何显式传入。
Rc_in=(1-x)^2.0*ratio_S_xin_local^2.0+1-2*ratio_S_xin_local*(1-x)*cos(3/8*pi);
end
