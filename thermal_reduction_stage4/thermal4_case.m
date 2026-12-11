function e = thermal4_case(kind,tau)
%THERMAL4_CASE 创建指定给定输入实验，不包含物性和求解器。
% kind为5个主算例或source_ramp/coolant_ramp；tau为半余弦过渡秒数。
% 输出e含分段边界、常量/余弦9维输入、角频率、输出时刻和初态。
% 热源100 W仅CCL；入口基准348.15 K，扰动只作用左侧+5 K。
% 源/入口阶跃右连续；半余弦两端斜率为0。非法名称或tau报错。
q = zeros(1,9); q(5) = 100;
c = zeros(1,9); c(8) = 5;
e = struct('name',kind,'edges_s',[],'u0',[],'uc',[],'omega',[], ...
    'initial_mode','uniform','transition_s',tau,'event_s',0);
switch kind
    case 'equilibrium'
        e.edges_s = [0 120]; e.u0 = zeros(1,9);
    case 'source_step'
        e.edges_s = [0 120]; e.u0 = q;
    case 'heating_cooling'
        e.edges_s = [0 60 120]; e.u0 = [q;zeros(1,9)]; e.event_s = [0 60];
    case 'smooth_source'
        validateattributes(tau,{'double'},{'scalar','positive','<',50});
        e.edges_s = [0 5 5+tau 60 60+tau 120];
        e.u0 = [zeros(1,9);q/2;q;q/2;zeros(1,9)];
        e.uc = [zeros(1,9);-q/2;zeros(1,9);q/2;zeros(1,9)];
        e.omega = [0;pi/tau;0;pi/tau;0]; e.event_s = [5 60];
    case 'coolant_step'
        e.edges_s = [0 30 120]; e.u0 = [q;q+c];
        e.initial_mode = 'steady100'; e.event_s = 30;
    case {'source_ramp','coolant_ramp'}
        validateattributes(tau,{'double'},{'scalar','positive','finite'});
        e.edges_s = [0 tau tau+3]; e.event_s = 0;
        if strcmp(kind,'source_ramp')
            e.u0 = [q/2;q]; e.uc = [-q/2;zeros(1,9)];
        else
            e.u0 = [q+c/2;q+c]; e.uc = [-c/2;zeros(1,9)];
            e.initial_mode = 'steady100';
        end
        e.omega = [pi/tau;0];
    otherwise
        error('Thermal4:Experiment','Unknown experiment %s.',kind);
end
if isempty(e.uc), e.uc = zeros(size(e.u0)); end
if isempty(e.omega), e.omega = zeros(size(e.u0,1),1); end
% 事件前后加密，同时覆盖完整慢响应；并非积分步长。
tend = e.edges_s(end);
t = (0:0.25:tend)';
early = [0;0.001;0.01;0.03;0.1;0.3;logspace(-7,0,301)';linspace(0,0.5,401)'];
for a = e.edges_s(1:end-1)
    t = [t;a+early;a-1e-8]; %#ok<AGROW>
end
for j = 1:numel(e.omega)
    if e.omega(j)>0
        t = [t;linspace(e.edges_s(j),e.edges_s(j+1),401)']; %#ok<AGROW>
    end
end
e.t_s = unique([t(t>=0 & t<=tend);e.edges_s(:)]);
end
