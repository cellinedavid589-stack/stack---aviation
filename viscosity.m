function visc=viscosity(T,n)
%计算气体黏度，主要针对氢气、空气、水蒸汽
% 参考文献：《PEM燃料电池：理论与实践》的第134-135页
% 输入参数温度，物质序号，输出参数粘性系数 单位 kg/(m*s) ；
% n为1表示氢气 Hydrogen、n为2表示空气 Air、n为2表示水蒸气 Water vapor
m=3;
vis_0=zeros(m,1);
visc=0;
T0=273.15+25;
T_ratio=0.0;
C=zeros(m,1);
vis_0(1)=0.92*0.00001;
vis_0(2)=1.81*0.00001;
vis_0(3)=1.02*0.00001;
C(1)=72;
C(2)=120;
C(3)=660;
T_ratio=T/T0;
if n==1
    visc=vis_0(1)*power(T_ratio,1.5)*(T0+C(1))/(T0+C(1));
elseif n==2
    visc=vis_0(2)*power(T_ratio,1.5)*(T0+C(2))/(T0+C(2));
elseif n==3
    visc=vis_0(3)*power(T_ratio,1.5)*(T0+C(3))/(T0+C(3));
else
   fprintf('input error: n= %d, but n should be 1 for Hydrogen ,2 for Air, 3 for Water vapor, n= %d is not allowed,\n',n,n);
   pause;
end

end