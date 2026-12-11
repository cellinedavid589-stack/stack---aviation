function TP_x=TP_mutiplier(u_x,f,Re,L,Dh,q_h2o)
% 子函数:计算多相流影响系数(Lockhart-Martinelli/Mortazavi method)   
% 输入参数说明：L/Dh 为研究点距离拐点距离与通道的当量直径之比
    global nc Ax water_visc Mix_visc
    TP_x=zeros(1,2);
    water_dens=970;  
    Martinelli=(q_h2o/water_dens/nc/Ax/u_x)*water_visc/Mix_visc; %  Martinelli parameter平方系数
    TP_x(1)=1+10/3*sqrt(Martinelli)+0.5*Martinelli;                %  Two_phase_flow_multiplier 考虑两相流后的摩擦压降变化平方系数
    K=898.67*Re^-0.775;
    Mortazavi=f*K*L/Dh;    
    TP_x(2)=1+Martinelli+1/Mortazavi+5*sqrt(Martinelli)*sqrt(1+1/Mortazavi);
end