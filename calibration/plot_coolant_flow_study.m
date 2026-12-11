function plot_coolant_flow_study(out,maps,histories,cfg,Q)
%PLOT_COOLANT_FLOW_STUDY Export plots from an independent coolant study.
% One char directory input loads study.mat; alternatively pass the already
% computed map/history/config structs and frozen total heat Q (W).
% Visualization only. No physical computation or mutation of saved states.
if nargin==1
    s=load(fullfile(out,'study.mat'),'maps','transients','config','result');
    maps=s.maps; histories=s.transients; cfg=s.config; Q=s.result.Q_frozen_W;
end
f=figure('Visible','off','Position',[50 50 1200 800]); clean=onCleanup(@()close(f));
for c=1:2
    subplot(2,2,c); hold on
    for k=1:4
        s=maps{c}.samples(k); plot(1:351,s.flow.m_dot_branch_kg_s/s.boundary.rho_kg_m3*60000,'LineWidth',1.3);
    end
    xlabel('Branch index (board index + 1)'); ylabel('Branch flow (L/min)'); grid on
    title(sprintf('Inlet %.0f C',cfg.T_in_K(c)-273.15)); legend('450','600','750','900','Location','northeast');
    subplot(2,2,c+2); hold on
    for k=1:4, plot(1:350,maps{c}.T_in_K+Q*maps{c}.T_M_rise_K_W(:,k)-273.15,'LineWidth',1.3); end
    plot(1:350,maps{c}.T_in_K+Q*maps{c}.limit_T_M_rise_K_W-273.15,'k--','LineWidth',1.3);
    yline(cfg.T_mean_target_K(c)-273.15,':'); xlabel('Cell index'); ylabel('Frozen-source steady T_M (C)'); grid on
    legend('450','600','750','900','Infinite-flow bound','Target','Location','northwest');
    ylim([cfg.T_mean_target_K(c)-274.15,ceil(max(maps{c}.T_in_K+Q*maps{c}.T_M_rise_K_W(:)-273.15))+1]);
end
exportgraphics(f,fullfile(out,'flow_and_steady_temperature.png'),'Resolution',160); clear clean
f=figure('Visible','off','Position',[50 50 1200 800]); clean=onCleanup(@()close(f));
for c=1:2
    subplot(2,2,c); hold on
    for j=1:4, a=histories{c,j}; plot(a.t_s,a.mean_K-273.15,'LineWidth',1.3); end
    yline(cfg.T_mean_target_K(c)-273.15,':'); grid on; xlabel('Constructed time (s)'); ylabel('Mean T_M (C)');
    ylim([cfg.T_mean_target_K(c)-274.15,ceil(max(histories{c,1}.mean_K)-273.15)+1]);
    title(sprintf('Inlet %.0f C; prescribed heat',cfg.T_in_K(c)-273.15));
    legend('Real 450','Real 900','Uniform 450','Uniform 900','Target','Location','southeast');
    subplot(2,2,c+2); hold on
    for j=1:4, a=histories{c,j}; plot(a.t_s,a.max_K-273.15,'LineWidth',1.3); end
    grid on; xlabel('Constructed time (s)'); ylabel('Max T_M (C)');
end
exportgraphics(f,fullfile(out,'constructed_thermal_history.png'),'Resolution',160); clear clean
f=figure('Visible','off','Position',[50 50 1200 800]); clean=onCleanup(@()close(f));
d=maps{1}.samples(1).flow.info.distribution; x=(1:351)';
subplot(2,2,1); plot(x,[d.P_cell_inlet_gauge_Pa,d.P_cell_outlet_gauge_Pa,d.channel_dp_total_Pa]/1000,'LineWidth',1.3);
xlabel('Branch index'); ylabel('Gauge pressure / branch drop (kPa)'); legend('Inlet','Outlet','Branch drop'); grid on
subplot(2,2,2); plot(x,[d.channel_dp_friction_Pa,d.channel_dp_fit_quadratic_Pa,d.channel_dp_entry_Pa,d.channel_dp_exit_Pa]/1000,'LineWidth',1.3);
xlabel('Branch index'); ylabel('Branch drop components (kPa)'); legend('Fit linear','Fit quadratic','Entry','Exit'); grid on
subplot(2,2,3); plot(x,[d.manifold_in_dp_friction_Pa,d.manifold_in_dp_local_Pa,d.manifold_out_dp_friction_Pa,d.manifold_out_dp_local_Pa]/1000,'LineWidth',1.3);
xlabel('Array index (rows 2:end used in loops)'); ylabel('Manifold segment drop (kPa)'); legend('In friction','In local','Out friction','Out local'); grid on
subplot(2,2,4); a=histories{1,2}; plot(a.t_s,[a.source_W;a.cooling_W;a.storage_W]'/1000,'LineWidth',1.3);
xlabel('Constructed time (s)'); ylabel('Thermal power (kW)'); legend('Prescribed source','Cooling','Storage'); grid on
exportgraphics(f,fullfile(out,'pressure_components_and_heat.png'),'Resolution',160);
end
