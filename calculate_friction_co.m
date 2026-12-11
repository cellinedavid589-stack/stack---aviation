function f=calculate_friction_co(Re) 
% 子函数:单相流摩擦系数   
    if  Re <= 2100
        f=64/Re;        
    else
        f=0.3164*(Re)^(-0.25);    
    end
end