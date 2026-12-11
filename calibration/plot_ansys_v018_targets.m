function plot_ansys_v018_targets(data_dir)
%PLOT_ANSYS_V018_TARGETS Plot supplied CFD snapshots without fitting a model.
% data_dir: char/string directory containing targets_si.csv. SI data are
% converted to labelled display units only. Missing values remain NaN.
% Writes source_overview.png; no physical model calls or parameter changes.
if nargin<1
    root=fileparts(fileparts(mfilename('fullpath')));
    data_dir=fullfile(root,'calibration_data','ansys_v018_20261210');
end
x=readtable(fullfile(data_dir,'targets_si.csv'),'TextType','string');
j=x.j_saved_A_m2/1e4; sampled=x.review_role=="anchor_candidate";
f=figure('Visible','off','Color','w','Position',[40 40 1150 850]);
tiledlayout(f,2,2,'TileSpacing','compact');
nexttile; hold on;
plot(j(~sampled),x.voltage_V(~sampled),'o','Color',[.15 .45 .65],'MarkerSize',7);
plot(j(sampled),x.voltage_V(sampled),'o','Color',[.15 .45 .65], ...
    'MarkerFaceColor',[.15 .45 .65],'MarkerSize',7);
title('Polarization snapshots'); ylabel('Cell voltage (V)');
legend('Saved/monitor, in progress','Marked as sampled (0.700 V)','Location','best');
nexttile; plot(j,[x.dp_a_Pa,x.dp_c_Pa]/1000,'o','MarkerSize',6);
title('Reported gas inlet-to-outlet pressure drop'); ylabel('Pressure drop (kPa)');
legend('Anode','Cathode','Location','best');
nexttile; plot(j,x.T_mem_mean_K-273.15,'o','MarkerSize',7);
title('Reported membrane mean temperature'); ylabel('Temperature (degC)');
nexttile; plot(j,x.lambda_mem_mean,'o','MarkerSize',7);
title('Reported membrane mean water content'); ylabel('Water content (mol/mol)');
axes_list=findall(f,'Type','axes');
for k=1:numel(axes_list)
    xlabel(axes_list(k),'Saved current density (A/cm^2)'); grid(axes_list(k),'on');
end
sgtitle('Ansys v018 | fixed inlet mass flows | provisional CFD evidence');
exportgraphics(f,fullfile(data_dir,'source_overview.png'),'Resolution',170); close(f);
end
