function report = test_thermal_shared_mean3(output_root)
%TEST_THERMAL_SHARED_MEAN3 Ordered independent thermal numerical experiments.
% Optional output_root absolute directory. Saves inputs, solver settings,
% actual differences/residuals MAT/CSV/JSON, with no numerical pass threshold.
% Direct prescribed flows only; no small-N legacy hydraulic call. SI units.
root=fileparts(fileparts(mfilename('fullpath')));
addpath(root,fullfile(root,'thermal_reference_stage3'),fullfile(root,'thermal_reduction_stage4'));
if nargin<1, output_root=fullfile(root,'thermal_shared_results'); end
out=fullfile(output_root,['pure_thermal_' char(datetime('now','TimeZone','Asia/Shanghai','Format','yyyyMMdd_HHmmss_SSS'))]);
mkdir(out); watch=tic;
[~,cfg]=thermal4_experiments(); settings=cfg.solver;
p1=thermal_shared_parameters(1); p2=thermal_shared_parameters(2);
b1=thermal_shared_coolant(348.15,[0.018;0.027],true);
% 1. Exact same local mean3 with original water and with WEG boundary.
water=b1; water.cp_J_kgK=p1.prototype.coolant.cp_J_kgK;
[report.single_water,single_water]=compare_single(p1,water,settings);
[report.single_weg,single_weg]=compare_single(p1,b1,settings);
fprintf('1 single mean3: water/WEG max T diff %.9g / %.9g K\n', ...
    report.single_water.max_T_difference_K,report.single_weg.max_T_difference_K);
% 2. Two cells, three physical boards, asymmetric direct flows.
b2=thermal_shared_coolant(348.15,[0.018;0.022;0.027],true);
two=run_constant(p2,b2,[100;0],20);
unperturbed=run_constant(p2,b2,[0;0],20);
report.two=struct('n_state',p2.n_state,'n_boards',numel(two.final.T_K(1:2:end)), ...
    'C_stack_J_K',sum(p2.C_J_K),'C_expected_J_K',2*p2.C_M_J_K+3*p2.C_B_J_K, ...
    'C_attribution_J_K',sum(p2.cell_attributed_C_J_K), ...
    'n_cooling_ports',numel(two.last.Q_cool_W), ...
    'neighbor_delta_T_K',two.last.T_M_K(2)-unperturbed.last.T_M_K(2), ...
    'shared_board_delta_T_K',two.last.T_B_K(2)-unperturbed.last.T_B_K(2));
fprintf('2 shared boards: C %.12g J/K, neighbor perturbation %.9g K\n', ...
    report.two.C_stack_J_K,report.two.neighbor_delta_T_K);
% 3. Close heat exchange explicitly, keep positive flows.
off=b2; off.enabled=false; adiabatic=run_constant(p2,off,[100;70],20);
report.adiabatic=account(adiabatic);
fprintf('3 closed cooling: energy residual %.9g J\n',report.adiabatic.max_stack_residual_J);
% 4. Cooling/source and signed-flux observations; 5 K specified initial offset.
cooled=run_constant(p2,b2,[100;70],20); report.cooled=account(cooled);
fprintf('4 cooled: energy residual %.9g J; enthalpy %.9g W\n', ...
    report.cooled.max_stack_residual_J,report.cooled.max_enthalpy_residual_W);
% 5a. Shared two-cell system vs ode15s, independently integrate every port.
[report.two_ode,two_ode]=compare_ode(p2,b2,[100;70],settings);
% 5b. Continuous ramp, exact augmented input vs endpoint-frozen inputs.
[report.input_time_discretization,input_time_discretization]=ramp_compare(p2,b2,settings);
% Exact cache semantics: Q may change, A or dt changes must invalidate.
s=thermal_shared_initial(p2,353.15); q=[100;70]; c=[];
[s,~,c]=thermal_shared_step(p2,s,q,b2,[0 1],c);
[~,same,c]=thermal_shared_step(p2,s,q+1,b2,[1 2],c);
report.cache.source_change_hit=same.propagator_cache_hit;
variants={b2,b2,thermal_shared_coolant(349.15,b2.m_dot_kg_s,true),off};
variants{2}.m_dot_kg_s(2)=0.024;
dt=[0.5 1 1 1]; misses=false(4,1); fresh_difference=zeros(4,1);
for k=1:4
    [a,oa]=thermal_shared_step(p2,s,q,variants{k},[1 1+dt(k)],c);
    fresh=thermal_shared_step(p2,s,q,variants{k},[1 1+dt(k)],[]);
    misses(k)=~oa.propagator_cache_hit;
    fresh_difference(k)=max(abs(a.T_K-fresh.T_K));
end
report.cache.dt_flow_property_port_changes_miss=misses;
report.cache.max_fresh_difference_K=max(fresh_difference);
before=s; report.hard_error='';
try
    thermal_shared_step(p2,s,[NaN;70],b2,[1 2],c);
catch e
    report.hard_error=e.identifier;
end
report.accepted_state_unchanged=isequaln(before,s);
assert(all(misses) && report.cache.source_change_hit && ~isempty(report.hard_error));
assert(report.two.n_state==5 && report.two.n_boards==3 && report.two.n_cooling_ports==3);
report.output_dir=out; report.elapsed_s=toc(watch); report.matlab_version=version;
report.ode15s_settings=settings; report.threshold_policy='report actual values; no arbitrary acceptance threshold';
save(fullfile(out,'thermal_checks.mat'),'report','p1','p2','b1','b2','settings', ...
    'single_water','single_weg','two','unperturbed','adiabatic','cooled','two_ode','input_time_discretization');
writetable(struct2table(report.input_time_discretization),fullfile(out,'input_time_discretization.csv'));
writejson(fullfile(out,'thermal_checks.json'),report);
fprintf('Pure thermal checks saved: %s (%.3f s)\n',out,report.elapsed_s);
end

function [r,data]=compare_single(p,b,opt)
base=p.prototype; base.coolant.mass_flow_kg_s=b.m_dot_kg_s(:).';
base.coolant.cp_J_kgK=b.cp_J_kgK;
prototype=thermal4_build(base,p.reconstruction_cells,'mean3');
u=zeros(9,1); u(5)=170; u(8:9)=b.T_in_K-p.Tref_K;
t=[0;.001;.01;.1;1;2;5;10];
odeopt=odeset('RelTol',opt.RelTol,'AbsTol',[repmat(opt.AbsTol_K,3,1);repmat(opt.AbsTol_J,3,1)], ...
    'MaxStep',opt.MaxStep_s,'Jacobian',prototype.Aaug);
sol=ode15s(@(~,y) prototype.Aaug*y+prototype.Baug*u,[0 10],[5;5;5;0;0;0],odeopt);
ode=deval(sol,t)'; s=thermal_shared_initial(p,353.15); c=[];
T=zeros(numel(t),3); ec=zeros(numel(t),2); obs=zeros(numel(t),10);
T(1,:)=s.T_K'; obs(1,:)=(prototype.O*(s.T_K-p.Tref_K)+prototype.P*u)';
for k=2:numel(t)
    [s,o,c]=thermal_shared_step(p,s,170,b,t(k-1:k),c);
    T(k,:)=s.T_K'; ec(k,:)=s.E_cool_J';
    obs(k,:)=[o.T_M_K-p.Tref_K o.T_CCL_reconstructed_K-p.Tref_K ...
        (o.T_B_K-p.Tref_K)' o.Q_left_W o.Q_right_W o.Q_cool_W' (o.T_out_K-p.Tref_K)'];
end
origobs=ode(:,1:3)*prototype.O'+repmat((prototype.P*u)',numel(t),1);
m=thermal_shared_build(p,b);
r=struct('max_A_difference_s_inv',max(abs(full(m.A-prototype.A)),[],'all'), ...
    'max_B_difference_K_J',max(abs(full(m.B-prototype.B(:,5)))), ...
    'max_T_difference_K',max(abs(T-(ode(:,1:3)+p.Tref_K)),[],'all'), ...
    'max_CCL_difference_K',max(abs(obs(:,2)-origobs(:,2))), ...
    'max_interface_difference_W',max(abs(obs(:,5:6)-origobs(:,5:6)),[],'all'), ...
    'max_cool_integral_difference_J',max(abs(ec-ode(:,4:5)),[],'all'), ...
    'ode_steps',numel(sol.x)-1);
data=struct('t_s',t,'T_K',T,'ode',ode,'observations',obs,'prototype_observations',origobs,'boundary',b);
end

function r=run_constant(p,b,q,duration)
s=thermal_shared_initial(p,353.15); c=[];
r.T_K=s.T_K'; r.observations=cell(duration,1);
for k=1:duration
    [s,o,c]=thermal_shared_step(p,s,q,b,[k-1 k],c);
    r.T_K(k+1,:)=s.T_K'; r.observations{k}=o;
end
r.final=s; r.last=o;
end

function a=account(r)
obs=r.observations;
a=struct('max_stack_residual_J',0,'max_local_residual_J',0, ...
    'max_rate_residual_W',0,'max_enthalpy_residual_W',0,'minimum_interface_W',Inf);
for k=1:numel(obs)
    o=obs{k};
    a.max_stack_residual_J=max(a.max_stack_residual_J,abs(o.residual_stack_J));
    a.max_local_residual_J=max(a.max_local_residual_J,max(abs([o.residual_M_J;o.residual_B_J])));
    a.max_rate_residual_W=max(a.max_rate_residual_W,max(abs([o.rate_residual_M_W;o.rate_residual_B_W])));
    a.max_enthalpy_residual_W=max(a.max_enthalpy_residual_W,max(abs(o.enthalpy_residual_W)));
    a.minimum_interface_W=min(a.minimum_interface_W,min([o.Q_left_W;o.Q_right_W]));
end
a.E_source_J=sum(r.final.E_source_J); a.E_cool_J=sum(r.final.E_cool_J);
a.delta_E_solid_J=r.last.delta_E_solid_J;
end

function [r,data]=compare_ode(p,b,q,opt)
m=thermal_shared_build(p,b); ns=p.n_state; n=p.n;
F=[m.J_L;m.J_R;m.cool_T]; D=[m.D_L;m.D_R;sparse(n+1,n)];
nc=size(F,1); A=[m.A sparse(ns,nc);F sparse(nc,nc)];
aff=[m.B*q+m.U*(b.T_in_K-p.Tref_K);D*q+[zeros(2*n,1);-m.G_W_K*(b.T_in_K-p.Tref_K)]];
settings=odeset('RelTol',opt.RelTol,'AbsTol',[repmat(opt.AbsTol_K,ns,1);repmat(opt.AbsTol_J,nc,1)], ...
    'MaxStep',opt.MaxStep_s,'Jacobian',A);
sol=ode15s(@(~,y) A*y+aff,[0 20],[ones(ns,1)*5;zeros(nc,1)],settings);
exact=run_constant(p,b,q,20); ode=deval(sol,0:20)';
integrals=[exact.final.E_left_J;exact.final.E_right_J;exact.final.E_cool_J];
r=struct('max_T_difference_K',max(abs(exact.T_K-ode(:,1:ns)-p.Tref_K),[],'all'), ...
    'max_final_flux_integral_difference_J',max(abs(integrals-ode(end,ns+1:end)')), ...
    'ode_steps',numel(sol.x)-1);
data=struct('ode',ode,'exact',exact,'settings',opt);
end

function [r,data]=ramp_compare(p,b,opt)
m=thermal_shared_build(p,b); ns=p.n_state; q0=[60;90]; slope=[8;3]; duration=10;
f=m.B*q0+m.U*(b.T_in_K-p.Tref_K); df=m.B*slope;
L=[full(m.A) f df;zeros(1,ns+2);zeros(1,ns) 1 0];
y0=[ones(ns,1)*5;1;0]; exact=expm(L*duration)*y0;
settings=odeset('RelTol',opt.RelTol,'AbsTol',opt.AbsTol_K,'MaxStep',opt.MaxStep_s,'Jacobian',m.A);
sol=ode15s(@(t,y) m.A*y+f+df*t,[0 duration],y0(1:ns),settings);
data.continuous_expm_K=exact(1:ns)+p.Tref_K;
data.continuous_ode_K=deval(sol,duration)+p.Tref_K;
data.continuous_ode_difference_K=max(abs(data.continuous_expm_K-data.continuous_ode_K));
dts=[1 .5 .25 .125]; r=struct([]);
for j=1:numel(dts)
    dt=dts(j); s=thermal_shared_initial(p,353.15); c=[];
    for k=1:round(duration/dt)
        t=k*dt;
        [s,~,c]=thermal_shared_step(p,s,q0+slope*t,b,[s.t_s t],c);
    end
    r(j).dt_s=dt;
    r(j).max_endpoint_frozen_T_difference_K=max(abs(s.T_K-data.continuous_expm_K));
    r(j).input_integral_excess_J=sum(s.E_source_J)-sum(q0*duration+slope*duration^2/2);
    r(j).continuous_expm_ode_difference_K=data.continuous_ode_difference_K;
    data.frozen{j}=s;
end
data.q0_W=q0; data.slope_W_s=slope; data.duration_s=duration;
end

function writejson(path,value)
fid=fopen(path,'w','n','UTF-8'); assert(fid>=0); c=onCleanup(@() fclose(fid));
fprintf(fid,'%s\n',jsonencode(value,PrettyPrint=true));
end
