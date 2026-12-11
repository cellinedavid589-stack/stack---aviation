function r=scan_membrane_thickness_water()
%SCAN_MEMBRANE_THICKNESS_WATER Same-material steady membrane-thickness study.
% No inputs. Reads frozen v018 water boundaries and changes only g.L_m(4)
% in experiment-local copies: 50.8,35,25.4,20,15,10,5 micrometres (SI inside).
% Compares point-specific boundaries with fixed G-point water boundaries.
% r: all states/attempts, fluxes (mol/m2/s), hydration, inventory (mol/m2),
% endpoint summaries and changed-initial-state checks. Failed solves remain
% explicitly flagged; no residual tolerance relaxation or physical edits.
% Outer experiment writes timestamped MAT/CSV/PNG and source snapshots.
root=fileparts(fileparts(mfilename('fullpath'))); addpath(root);
src=fullfile(root,'calibration_results','repaired_polarization_20261210_112303_558','analysis.mat');
d=load(src,'r'); old=d.r;
thickness_um=[50.8 35 25.4 20 15 10 5]; modes=["v018_boundaries","fixed_G_boundary"];
stamp=char(datetime('now','TimeZone','Asia/Shanghai','Format','yyyyMMdd_HHmmss_SSS'));
outdir=fullfile(root,'calibration_results',['membrane_thickness_' stamp]); mkdir(outdir);
r=struct('source',src,'output_dir',outdir,'thickness_um',thickness_um,'modes',modes, ...
    'points',{cell(2,numel(thickness_um),5)},'rows',table(),'endpoints',table(),'restart_rows',table());
for mode=1:2
    for k=1:numel(thickness_um)
        for i=1:5
            p=old.points{i}; b=p.water_boundary; g=p.water_geometry; m=p.water_material;
            if mode==2
                b=old.points{3}.water_boundary; b.j_A_m2=p.water_boundary.j_A_m2;
            end
            g.L_m(4)=thickness_um(k)*1e-6;
            [s,wd]=pemfc_water_steady(b,g,m,struct(),[]);
            attempts={struct('seed',"cold",'state',s,'diagnostics',wd)};
            if ~wd.valid
                initial=p.state; seed="frozen_baseline";
                if k>1 && r.points{mode,k-1,i}.diagnostics.valid
                    initial=r.points{mode,k-1,i}.state; seed="previous_thickness";
                end
                [s,wd]=pemfc_water_steady(b,g,m,struct(),initial);
                attempts{end+1}=struct('seed',seed,'state',s,'diagnostics',wd); %#ok<AGROW>
            end
            r.points{mode,k,i}=struct('boundary',b,'geometry',g,'material',m,'state',s, ...
                'diagnostics',wd,'attempts',{attempts});
            row=metrics(modes(mode),old.targets.source_column(i),b,g,m,s,wd);
            r.rows=[r.rows;row];
        end
        t=r.rows(r.rows.mode==modes(mode) & abs(r.rows.thickness_um-thickness_um(k))<1e-6,:);
        t=sortrows(t,'j_A_cm2'); lo=t(1,:); hi=t(end,:);
        r.endpoints=[r.endpoints;table(modes(mode),thickness_um(k),all(t.valid), ...
            lo.lambda_m,hi.lambda_m,hi.lambda_m-lo.lambda_m,lo.lambda_a,hi.lambda_a, ...
            lo.lambda_c,hi.lambda_c,hi.delta_lambda,hi.drag_a_to_c,hi.diffusion_c_to_a, ...
            hi.hydraulic_c_to_a,hi.net_a_to_c,hi.inventory_mg_cm2, ...
            all(diff(t.lambda_m)>=0),all(diff(t.lambda_m)<=0), ...
            'VariableNames',{'mode','thickness_um','all_valid','lambda_m_low_j','lambda_m_high_j', ...
            'delta_lambda_m','lambda_a_low_j','lambda_a_high_j','lambda_c_low_j','lambda_c_high_j', ...
            'gradient_high_j','drag_high_j','diffusion_high_j','hydraulic_high_j','net_high_j', ...
            'inventory_high_j_mg_cm2','five_points_nondecreasing','five_points_nonincreasing'})];
        fprintf('%s L=%.1f um valid=%d lambda_m %.6f -> %.6f\n',modes(mode),thickness_um(k),all(t.valid),lo.lambda_m,hi.lambda_m);
    end
end
% Baseline must reproduce the stored water states; no calibration is involved.
t=r.rows(r.rows.mode==modes(1) & abs(r.rows.thickness_um-50.8)<1e-6,:);
r.baseline_max_lambda_difference=max(abs(t.lambda_m-old.rows.lambda_m));
% Check changed ionomer seeds for half/thin/extreme thickness at both ends.
r.restart_states={};
for mode=1:2
    for k=[3 5 7]
        for i=[1 5]
            p=r.points{mode,k,i};
            for seed=[6 18]
                initial=p.state; initial.lamda_all=ones(1,4)*seed;
                [s,wd]=pemfc_water_steady(p.boundary,p.geometry,p.material,struct(),initial);
                r.restart_rows=[r.restart_rows;table(modes(mode),thickness_um(k),i,seed,wd.valid, ...
                    wd.scaled_residual_inf,s.lamda(2)-p.state.lamda(2), ...
                    'VariableNames',{'mode','thickness_um','point_index','initial_lambda','valid', ...
                    'residual_inf','delta_lambda_m'})];
                r.restart_states{end+1}=struct('state',s,'diagnostics',wd); 
            end
        end
    end
end
save(fullfile(outdir,'thickness_scan.mat'),'r','-v7.3');
writetable(r.rows,fullfile(outdir,'all_metrics.csv'));
writetable(r.endpoints,fullfile(outdir,'endpoints.csv'));
writetable(r.restart_rows,fullfile(outdir,'restart_checks.csv'));
snapshot=fullfile(outdir,'source_used'); mkdir(snapshot);
for name={'pemfc_water_steady.m','pemfc_water_flux_residual.m','calibration/scan_membrane_thickness_water.m'}
    copyfile(fullfile(root,name{1}),snapshot);
end
fig=figure('Visible','off','Color','w','Position',[100 100 1400 1000]);
tl=tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');
cols=lines(numel(thickness_um));
for mode=1:2
    nexttile; hold on;
    for k=1:numel(thickness_um)
        t=r.rows(r.rows.mode==modes(mode) & abs(r.rows.thickness_um-thickness_um(k))<1e-6 & r.rows.valid,:);
        t=sortrows(t,'j_A_cm2');
        plot(t.j_A_cm2,t.lambda_m,'-o','LineWidth',1.5,'Color',cols(k,:), ...
            'DisplayName',sprintf('%.1f um',thickness_um(k)));
    end
    if mode==1
        [j,ids]=sort(old.rows.j_A_cm2); plot(j,old.rows.lambda_CFD(ids),'k--s','LineWidth',1.3,'DisplayName','Ansys (50.8 um only)');
        title('Point-specific v018 water boundaries');
    else
        title('Fixed G-point water boundaries; only current varies');
    end
    xlabel('Current density (A/cm^2)'); ylabel('Mean membrane water content, lambda');
    grid on; legend('Location','best','NumColumns',2);
end
nexttile; t=sortrows(r.endpoints(r.endpoints.mode==modes(1),:),'thickness_um');
plot(t.thickness_um,[t.lambda_a_high_j t.lambda_m_high_j t.lambda_c_high_j],'-o','LineWidth',1.5);
xlabel('Membrane thickness (um)'); ylabel('Water content, lambda'); grid on;
legend('Anode CL','Membrane','Cathode CL','Location','best'); title('High-current hydration: 1.4415 A/cm^2');
nexttile; hold on;
for i=[1 5]
    t=r.rows(r.rows.mode==modes(1) & r.rows.column==string(old.targets.source_column(i)),:);
    t=sortrows(t,'thickness_um');
    plot(t.thickness_um,t.inventory_mg_cm2,'-o','LineWidth',1.5,'DisplayName',sprintf('j=%.4f A/cm2',t.j_A_cm2(1)));
end
xlabel('Membrane thickness (um)'); ylabel('Membrane water inventory (mg/cm^2)');
grid on; legend('Location','best'); title('Higher hydration does not imply more stored water');
title(tl,'Membrane thickness sensitivity | same material, prescribed temperature | production unchanged');
exportgraphics(fig,fullfile(outdir,'thickness_summary.png'),'Resolution',160); close(fig);
summary=struct('valid_cases',sum(r.rows.valid),'total_cases',height(r.rows), ...
    'max_scaled_residual',max(r.rows.residual_inf),'max_abs_total_balance',max(abs(r.rows.total_balance)), ...
    'baseline_max_lambda_difference',r.baseline_max_lambda_difference, ...
    'restart_valid',sum(r.restart_rows.valid),'restart_total',height(r.restart_rows), ...
    'max_valid_restart_difference',max(abs(r.restart_rows.delta_lambda_m(r.restart_rows.valid))));
fid=fopen(fullfile(outdir,'checks_summary.json'),'w'); fprintf(fid,'%s',jsonencode(summary,PrettyPrint=true)); fclose(fid);
disp(r.endpoints); disp(summary); fprintf('ARTIFACT_DIR=%s\n',outdir);
end

function row=metrics(mode,col,b,g,m,s,d)
T=b.T_K; L=g.L_m(4); beta=m.rho_ionomer_kg_m3/m.EW_kg_mol;
mu=2.414e-5*10^(247.8/(T-140));
f=1e-10*exp(2416*(1/303.15-1/T)); w=s.lamda(2);
if w<2
    D=2.693e-10;
elseif w<3
    D=f*(.87*(3-w)+2.95*(w-2));
elseif w<4
    D=f*(2.95*(4-w)+1.642*(w-3));
else
    D=f*(2.563-.33*w+.0264*w^2-.000671*w^3);
end
nd=2.5*s.lamda(3)/22;
drag=nd*b.j_A_m2/m.F_C_mol;
diff=beta*D/L*(s.lamda_all(2)-s.lamda_all(3));
hyd=m.K_mem_m2/mu*m.rho_l_kg_m3/m.M_water_kg_mol/L*(s.Pl_all(4)-s.Pl_all(5));
net=drag-diff-hyd; inv=beta*L*s.lamda(2);
row=table(mode,string(col),L*1e6,b.j_A_m2/1e4,T,s.lamda(3),s.lamda(2),s.lamda(1), ...
    s.lamda_all(2),s.lamda_all(3),s.lamda_all(2)-s.lamda_all(3),D,nd,drag,diff,hyd,net, ...
    d.audit.S_vm_mol_m3_s(2)*g.L_m(3),inv,inv*m.M_water_kg_mol*100, ...
    s.s_a(3),s.s_c(3),d.valid,d.scaled_residual_inf,d.audit.total_balance_mol_m2_s, ...
    'VariableNames',{'mode','column','thickness_um','j_A_cm2','T_K','lambda_a','lambda_m','lambda_c', ...
    'lambda_c_interface','lambda_a_interface','delta_lambda','D_mem_m2_s','drag_coefficient', ...
    'drag_a_to_c','diffusion_c_to_a','hydraulic_c_to_a','net_a_to_c','sorption_a', ...
    'inventory_mol_m2','inventory_mg_cm2','sat_CL_a','sat_CL_c','valid','residual_inf','total_balance'});
end
