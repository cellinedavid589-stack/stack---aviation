function result=analyze_coolant_control_authority()
%ANALYZE_COOLANT_CONTROL_AUTHORITY Plant-only evidence for controller design.
% No inputs. Reads the saved 198 s frozen-source thermal parameters and
% current NT/HT coolant boundaries. Saves new MAT/CSV/PNG diagnostics.
% Scans a diagnostic flow grid (not a pump operating envelope), solves
% fixed-source equilibria, and integrates the existing 701-state linear
% thermal model following a 550->575 L/min step with ode15s. Local gains
% and PI tuning estimates are numerical design candidates, not validation.
% No production controller, physical parameters or flight state are changed.
root=fileparts(fileparts(mfilename('fullpath'))); addpath(root); openloop_setup();
out=fullfile(root,'calibration_results',['coolant_control_design_', ...
    char(datetime('now','TimeZone','Asia/Shanghai','Format','yyyyMMdd_HHmmss'))]);
mkdir(out);
s=load(fullfile(root,'calibration_results','coolant_flow_study_20261211_005219','study.mat'),'params','config');
p=s.params.thermal; fp=s.params.flow; source=s.config.Q_cell_frozen_W; Q0=sum(source);
flows=[50 75 100 125 150 200 250 300 350 400 450 500 525 550 575 600 650 750 900]'/60000;
ids={'normal_temp_normal_pressure','high_temp_normal_pressure'};
target_K=[353.15;363.15]; % Explicit average-temperature targets, not initial states.
maps=cell(2,1); steps=cell(2,1); rows=cell(2,1); dynamic_rows=cell(2,1); targets=cell(2,1);
schedule_rows=cell(2,1);
for c=1:2
    condition=aviation_ccl_operating_condition_v1(ids{c});
    Tin=condition.T_coolant_in_K; Ttarget=target_K(c);
    fprintf('COOLANT_CONTROL_PLANT inlet=%.0f C\n',Tin-273.15);
    map=pemfc_coolant_response_map(fp,p,Tin,flows,source); maps{c}=map;
    capacity=(Ttarget-Tin)./map.mean_rise_K_W;
    pump=arrayfun(@(x)x.pump_power_W,map.samples).';
    rows{c}=table(repmat(Tin-273.15,numel(flows),1),flows*60000,capacity/1000, ...
        Tin+Q0*map.mean_rise_K_W-273.15,pump/1000, ...
        'VariableNames',{'inlet_C','flow_L_min','heat_at_target_kW','frozen_source_mean_C','pump_kW'});
    demand_heat=[40e3;60e3;72e3;90e3;Q0;1.1*Q0;1.2*Q0];
    exact_flow=nan(size(demand_heat)); ratio_flow=550*demand_heat/Q0;
    ratio_temperature=nan(size(demand_heat)); exact_temperature=nan(size(demand_heat));
    schedule_gain=nan(size(demand_heat)); schedule_tau=nan(size(demand_heat));
    target_maps=cell(numel(demand_heat),1);
    for j=1:numel(demand_heat)
        if demand_heat(j)>=min(capacity) && demand_heat(j)<=max(capacity)
            seed=interp1(capacity,flows,demand_heat(j),'pchip');
            % Refine the interpolated inverse with fresh hydraulic solves.
            q=fzero(@(q)equilibrium_error(q,Tin,Ttarget,demand_heat(j),fp,p,source), ...
                [max(flows(1),seed*0.8),min(flows(end),seed*1.2)],optimset('TolX',1e-9));
            target_maps{j}=pemfc_coolant_response_map(fp,p,Tin,q,source);
            exact_flow(j)=q*60000;
            exact_temperature(j)=Tin+demand_heat(j)*target_maps{j}.mean_rise_K_W-273.15;
            dq=min(5/60000,q*.05);
            local_map=pemfc_coolant_response_map(fp,p,Tin,[q-dq;q;q+dq],source);
            ma=thermal_shared_build(p,local_map.samples(1).boundary);
            mb=thermal_shared_build(p,local_map.samples(2).boundary);
            mc=thermal_shared_build(p,local_map.samples(3).boundary);
            equilibrium=-(mb.A\(mb.B*(source*demand_heat(j)/Q0)));
            input_vector=(mc.A-ma.A)*equilibrium/(2*dq);
            state_gain=-(mb.A\input_vector);
            moment=mb.A\state_gain;
            schedule_gain(j)=mean(state_gain(mb.im))/60000;
            schedule_tau(j)=-mean(moment(mb.im))/mean(state_gain(mb.im));
        end
        if ratio_flow(j)>=flows(1)*60000 && ratio_flow(j)<=flows(end)*60000
            ratio_map=pemfc_coolant_response_map(fp,p,Tin,ratio_flow(j)/60000,source);
            ratio_temperature(j)=Tin+demand_heat(j)*ratio_map.mean_rise_K_W-273.15;
        end
    end
    targets{c}=table(repmat(Tin-273.15,numel(demand_heat),1),demand_heat/1000, ...
        exact_flow,exact_temperature,ratio_flow,ratio_temperature, ...
        'VariableNames',{'inlet_C','heat_kW','map_flow_L_min','recomputed_mean_C','ratio_flow_L_min','ratio_mean_C'});
    schedule_rows{c}=table(repmat(Tin-273.15,numel(demand_heat),1),demand_heat/1000,exact_flow, ...
        schedule_gain,schedule_tau,schedule_tau./(abs(schedule_gain)*30.5), ...
        'VariableNames',{'inlet_C','heat_kW','flow_L_min','gain_K_per_Lmin','moment_tau_s','candidate_Kp_Lmin_K'});
    % Exact steady state at nominal flow; linearize only the flow input.
    i0=find(abs(flows*60000-550)<1e-8); ilo=i0-1; ihi=i0+1;
    m0=thermal_shared_build(p,map.samples(i0).boundary);
    ml=thermal_shared_build(p,map.samples(ilo).boundary);
    mh=thermal_shared_build(p,map.samples(ihi).boundary);
    x0=-(m0.A\(m0.B*source)); xhi=-(mh.A\(mh.B*source));
    gain_si=Q0*(map.mean_rise_K_W(ihi)-map.mean_rise_K_W(ilo))/(flows(ihi)-flows(ilo));
    bu=(mh.A-ml.A)*x0/(flows(ihi)-flows(ilo));
    dxss=-(m0.A\bu);
    gain_linearized=mean(dxss(m0.im));
    first_moment=m0.A\dxss;
    moment_tau=-mean(first_moment(m0.im))/gain_linearized;
    opts=odeset('Jacobian',mh.A,'RelTol',1e-8,'AbsTol',1e-9);
    [time,x]=ode15s(@(~,x)mh.A*x+mh.B*source,(0:0.1:120)',x0,opts);
    mean_T=Tin+mean(x(:,mh.im),2); initial=Tin+mean(x0(m0.im)); final=Tin+mean(xhi(mh.im));
    response=(mean_T-initial)/(final-initial);
    levels=[.1 .632120558828558 .9 .95]; crossings=zeros(size(levels));
    for j=1:numel(levels)
        k=find(response>=levels(j),1); crossings(j)=interp1(response(k-1:k),time(k-1:k),levels(j));
    end
    tau_fit=(crossings(3)-crossings(1))/log(9);
    delay_fit=crossings(1)+tau_fit*log(.9);
    tau_c=30; sample_s=1; delay_used=max(delay_fit,0)+sample_s/2;
    Kp=tau_fit/(abs(gain_si)*(tau_c+delay_used));
    Ti=min(tau_fit,4*(tau_c+delay_used));
    steps{c}=struct('time_s',time,'mean_K',mean_T,'normalized',response,'initial_K',initial, ...
        'final_K',final,'flow_initial_m3_s',flows(i0),'flow_final_m3_s',flows(ihi));
    dynamic_rows{c}=table(Tin-273.15,gain_si/60000,gain_linearized/60000,moment_tau, ...
        crossings(1),crossings(2),crossings(3),crossings(4),tau_fit,delay_fit, ...
        Kp*60000,Ti,Kp/Ti*60000, ...
        'VariableNames',{'inlet_C','static_gain_K_per_Lmin','linear_gain_K_per_Lmin','moment_tau_s', ...
        't10_s','t63_s','t90_s','t95_s','tau_fit_s','delay_fit_s','candidate_Kp_Lmin_K','candidate_Ti_s','candidate_Ki_Lmin_K_s'});
end
curve=vertcat(rows{:}); inverse=vertcat(targets{:}); dynamics=vertcat(dynamic_rows{:});
result=struct('output_dir',out,'source_W',Q0,'flow_grid_m3_s',flows, ...
    'curve',curve,'inverse',inverse,'dynamics',dynamics, ...
    'gain_schedule',vertcat(schedule_rows{:}), ...
    'description','Existing plant only; diagnostic flow limits and candidate PI gains; no closed-loop validation');
save(fullfile(out,'plant_analysis.mat'),'result','maps','steps','p','fp','source','target_K','-v7.3');
writetable(curve,fullfile(out,'flow_capacity.csv'));
writetable(inverse,fullfile(out,'inverse_vs_ratio.csv'));
writetable(dynamics,fullfile(out,'local_dynamics.csv'));
writetable(result.gain_schedule,fullfile(out,'gain_schedule.csv'));
f=figure('Visible','off','Position',[40 40 1200 780]); cleanup=onCleanup(@()close(f));
subplot(2,2,1); hold on
for c=1:2, plot(rows{c}.flow_L_min,rows{c}.heat_at_target_kW,'-o','LineWidth',1.2); end
yline(Q0/1000,'k:'); xline(550,'k:'); grid on; xlabel('Total flow (L/min)'); ylabel('Heat removable at target (kW)');
legend('65 C inlet / 80 C target','75 C inlet / 90 C target','Reference heat','Nominal flow','Location','southeast');
subplot(2,2,2); hold on
for c=1:2, plot(rows{c}.flow_L_min,rows{c}.pump_kW,'-o','LineWidth',1.2); end
grid on; xlabel('Total flow (L/min)'); ylabel('Model pump power (kW)'); legend('65 C inlet','75 C inlet','Location','northwest');
subplot(2,2,3); hold on
plot(targets{1}.heat_kW,targets{1}.map_flow_L_min,'-o','LineWidth',1.2);
plot(targets{1}.heat_kW,targets{1}.ratio_flow_L_min,'--o','LineWidth',1.2);
grid on; xlabel('Prescribed heat (kW)'); ylabel('Feedforward flow (L/min)'); legend('Model inverse at 65 C','550 times heat / reference heat','Location','northwest');
subplot(2,2,4); hold on
for c=1:2, plot(steps{c}.time_s,steps{c}.normalized,'LineWidth',1.2); end
grid on; xlabel('Time after 550 to 575 L/min step (s)'); ylabel('Fraction of final mean-temperature change');
legend('65 C inlet','75 C inlet','Location','southeast');
exportgraphics(f,fullfile(out,'control_authority.png'),'Resolution',160);
disp(inverse); disp(dynamics); fprintf('COOLANT_CONTROL_PLANT_COMPLETE %s\n',out);
end

function error_K=equilibrium_error(q,Tin,target,Q,fp,p,source)
map=pemfc_coolant_response_map(fp,p,Tin,q,source);
error_K=Tin+Q*map.mean_rise_K_W-target;
end
