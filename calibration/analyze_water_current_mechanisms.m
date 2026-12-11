function r=analyze_water_current_mechanisms()
%ANALYZE_WATER_CURRENT_MECHANISMS Diagnose current-dependent membrane water.
% No inputs. Reads the frozen repaired v018 five-point analysis. Returns r
% with diagnostic variants, full SI states/flux audits, and summary tables.
% Writes timestamped artifacts and figures in calibration_results (outer
% experiment layer only). Production functions and parameters are unchanged.
% Ablations are explanatory counterfactuals, not approved physical changes.
root=fileparts(fileparts(mfilename('fullpath'))); addpath(root);
src=fullfile(root,'calibration_results','repaired_polarization_20261210_112303_558','analysis.mat');
d=load(src,'r'); old=d.r;
stamp=char(datetime('now','TimeZone','Asia/Shanghai','Format','yyyyMMdd_HHmmss_SSS'));
outdir=fullfile(root,'calibration_results',['water_mechanisms_' stamp]); mkdir(outdir);
shadow=fullfile(outdir,'diagnostic_source'); mkdir(shadow);
make_shadow(root,shadow); addpath(shadow); cleanup=onCleanup(@() rmpath(shadow));
base=struct('name',"baseline",'drag_scale',1,'diffusivity_scale',1, ...
    'hydraulic_scale',1,'film_scale',1,'film_ratio_one',false, ...
    'fixed_boundary',false,'leverett_candidate',false);
v=repmat(base,11,1);
v(2).name="fixed_boundary"; v(2).fixed_boundary=true;
v(3).name="no_drag"; v(3).drag_scale=0;
v(4).name="fixed_boundary_no_drag"; v(4).drag_scale=0; v(4).fixed_boundary=true;
v(5).name="membrane_diffusivity_x2"; v(5).diffusivity_scale=2;
v(6).name="no_hydraulic"; v(6).hydraulic_scale=0;
v(7).name="film_x10"; v(7).film_scale=10;
v(8).name="film_x100"; v(8).film_scale=100;
v(9).name="film_ratio_one"; v(9).film_ratio_one=true;
v(10).name="leverett_candidate"; v(10).leverett_candidate=true;
v(11).name="fixed_boundary_film_ratio_one"; v(11).film_ratio_one=true; v(11).fixed_boundary=true;
r=struct('source',src,'output_dir',outdir,'variants',v,'points',{cell(numel(v),5)},'rows',table());
for z=1:numel(v)
    for i=1:5
        p=old.points{i}; b=p.water_boundary; g=p.water_geometry; m=p.water_material;
        if v(z).fixed_boundary
            b=old.points{3}.water_boundary; b.j_A_m2=p.water_boundary.j_A_m2;
        end
        g.A_in_m2=g.A_in_m2*v(z).film_scale;
        if v(z).film_ratio_one, g.A_in_m2=g.A_act_m2; end
        [s,wd]=water_mechanism_solve(b,g,m,struct(),[],v(z));
        attempts={struct('seed',"cold",'state',s,'diagnostics',wd)};
        if ~wd.valid
            [s,wd]=water_mechanism_solve(b,g,m,struct(),p.state,v(z));
            attempts{end+1}=struct('seed',"frozen_baseline",'state',s,'diagnostics',wd); %#ok<AGROW>
        end
        r.points{z,i}=struct('boundary',b,'geometry',g,'material',m,'state',s,'diagnostics',wd,'attempts',{attempts});
        row=metrics(v(z),old.targets.source_column(i),old.targets.lambda_mem_mean(i),b,g,m,s,wd);
        r.rows=[r.rows;row];
        fprintf('%s %s valid=%d lambda_m=%.6f residual=%.3g\n',v(z).name,string(old.targets.source_column(i)),wd.valid,s.lamda(2),wd.scaled_residual_inf);
    end
end
baseline=r.rows(r.rows.variant=="baseline",:);
assert(max(abs(baseline.lambda_m-old.rows.lambda_m))<1e-9,'Baseline shadow mismatch.');
r.endpoints=table();
for z=1:numel(v)
    t=r.rows(r.rows.variant==v(z).name,:); [~,lo]=min(t.j_A_cm2); [~,hi]=max(t.j_A_cm2);
    a=t(lo,:); b=t(hi,:);
    r.endpoints=[r.endpoints;table(v(z).name,all(t.valid),a.lambda_m,b.lambda_m,b.lambda_m-a.lambda_m, ...
        b.lambda_c_interface-a.lambda_c_interface, ...
        -.5*(b.lambda_interface_gradient-a.lambda_interface_gradient), ...
        max(t.residual_inf),'VariableNames',{'variant','all_valid','lambda_m_low_j','lambda_m_high_j', ...
        'delta_lambda_m','cathode_interface_contribution','gradient_contribution','max_residual'})];
end
save(fullfile(outdir,'mechanisms.mat'),'r','-v7.3');
writetable(r.rows,fullfile(outdir,'all_metrics.csv'));
writetable(r.endpoints,fullfile(outdir,'endpoint_decomposition.csv'));
copyfile([mfilename('fullpath') '.m'],fullfile(shadow,'analyze_water_current_mechanisms.m'));
fig=figure('Visible','off','Color','w','Position',[100 100 1450 1000]);
tl=tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');
nexttile; t=sortrows(baseline,'j_A_cm2');
plot(t.j_A_cm2,[t.lambda_a t.lambda_m t.lambda_c t.lambda_CFD],'-o','LineWidth',1.5);
legend('Anode CL','Membrane','Cathode CL','Ansys membrane','Location','best');
xlabel('Current density (A/cm^2)'); ylabel('Water content, lambda'); grid on; title('Current model: opposite membrane trend');
nexttile; hold on;
tags=["baseline","fixed_boundary","no_drag","fixed_boundary_no_drag"];
for name=tags
    t=sortrows(r.rows(r.rows.variant==name & r.rows.valid,:),'j_A_cm2');
    plot(t.j_A_cm2,t.lambda_m,'-o','LineWidth',1.5,'DisplayName',strrep(name,'_',' '));
end
legend('Location','best'); xlabel('Current density (A/cm^2)'); ylabel('Membrane lambda'); grid on; title('Diagnostic ablations (not new calibration)');
nexttile; t=sortrows(baseline,'j_A_cm2');
plot(t.j_A_cm2,[t.drag_a_to_c t.diffusion_c_to_a t.hydraulic_c_to_a t.net_a_to_c],'-o','LineWidth',1.5);
legend('Drag: anode to cathode','Diffusion: cathode to anode','Hydraulic: cathode to anode','Net: anode to cathode','Location','best');
xlabel('Current density (A/cm^2)'); ylabel('Molar flux (mol/m^2/s)'); grid on; title('Large opposing fluxes, small net transfer');
nexttile; hold on;
tags=["baseline","film_x10","film_x100","film_ratio_one"];
for name=tags
    t=sortrows(r.rows(r.rows.variant==name & r.rows.valid,:),'j_A_cm2');
    plot(t.j_A_cm2,t.lambda_m,'-o','LineWidth',1.5,'DisplayName',strrep(name,'_',' '));
end
legend('Location','best'); xlabel('Current density (A/cm^2)'); ylabel('Membrane lambda'); grid on; title('Diagnostic gas-film area sensitivity');
title(tl,'Water mechanism audit | v018 | production equations unchanged');
exportgraphics(fig,fullfile(outdir,'water_mechanisms.png'),'Resolution',160); close(fig);
disp(r.endpoints); fprintf('ARTIFACT_DIR=%s\n',outdir);
end

function row=metrics(v,col,cfd,b,g,m,s,d)
T=b.T_K; tc=T-273.15;
ps=m.P_ref_Pa*10^(1.4454e-7*tc^3-9.1837e-5*tc^2+.02953*tc-2.1794);
cs=ps/(m.R_J_mol_K*T); mu=2.414e-5*10^(247.8/(T-140));
beta=m.rho_ionomer_kg_m3/m.EW_kg_mol;
rh=s.C_vap([4 8])/cs; act=min(rh,1)+2*[s.s_c(3) s.s_a(3)];
eq=s.lamda([1 3])+d.audit.S_vm_mol_m3_s/(m.k_sorption_s*beta);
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
D=D*v.diffusivity_scale;
drag=v.drag_scale*2.5*s.lamda(3)/22*b.j_A_m2/m.F_C_mol;
diff=beta*D/g.L_m(4)*(s.lamda_all(2)-s.lamda_all(3));
hyd=v.hydraulic_scale*m.K_mem_m2/mu*m.rho_l_kg_m3/m.M_water_kg_mol/g.L_m(4)*(s.Pl_all(4)-s.Pl_all(5));
net=drag-diff-hyd; svm=d.audit.S_vm_mol_m3_s*g.L_m(3);
assert(abs(net-svm(2))<max(1e-10,10*d.scaled_residual_inf*d.audit.flux_scale_mol_m2_s));
dg=[2.982e-5 1.055e-4]*(T/333.15)^1.5./([b.P_c_Pa b.P_a_Pa]/m.P_ref_Pa);
h=dg*m.Sh/g.dh_m*g.A_in_m2/g.A_act_m2;
a=d.audit;
row=table(v.name,string(col),b.j_A_m2/1e4,T-273.15,logical(d.valid),d.scaled_residual_inf, ...
    s.lamda(3),s.lamda(2),s.lamda(1),cfd,s.lamda_all(2),s.lamda_all(3),s.lamda_all(2)-s.lamda_all(3), ...
    b.C_in_a_mol_m3/cs,b.C_in_c_mol_m3/cs,rh(2),rh(1),act(2),act(1),eq(2),eq(1),s.s_a(3),s.s_c(3), ...
    D,drag,diff,hyd,net,svm(2),svm(1),a.generation_mol_m2_s, ...
    a.liquid_out_mol_m2_s(2),a.liquid_out_mol_m2_s(1),a.vapor_out_mol_m2_s(2),a.vapor_out_mol_m2_s(1), ...
    h(2),h(1),g.A_in_m2/g.A_act_m2,a.total_balance_mol_m2_s, ...
    'VariableNames',{'variant','column','j_A_cm2','T_C','valid','residual_inf', ...
    'lambda_a','lambda_m','lambda_c','lambda_CFD','lambda_c_interface','lambda_a_interface','lambda_interface_gradient', ...
    'RH_in_a','RH_in_c','RH_CL_a','RH_CL_c','activity_a','activity_c','lambda_eq_a','lambda_eq_c','sat_CL_a','sat_CL_c', ...
    'D_mem_m2_s','drag_a_to_c','diffusion_c_to_a','hydraulic_c_to_a','net_a_to_c','sorption_a','sorption_c','generation', ...
    'liquid_out_a','liquid_out_c','vapor_out_a','vapor_out_c','h_a_m_s','h_c_m_s','film_area_ratio','total_balance'});
end

function make_shadow(root,folder)
% Persist explicit diagnostic copies; never edit or shadow production names.
body=fileread(fullfile(root,'pemfc_water_flux_residual.m'));
body=replace_once(body,'pemfc_water_flux_residual(x,b,g,m)','water_mechanism_residual(x,b,g,m,probe)');
body=replace_once(body,'D=arrayfun(@(v) diffusivity(v,T),s.lamda);', ...
    'D=arrayfun(@(v) diffusivity(v,T),s.lamda); D(2)=probe.diffusivity_scale*D(2);');
body=replace_once(body,'hyd=m.K_mem_m2','hyd=probe.hydraulic_scale*m.K_mem_m2');
body=replace_once(body,'drag=2.5*s.lamda(3)','drag=probe.drag_scale*2.5*s.lamda(3)');
body=strrep(body,'T,g,m);','T,g,m,probe);');
body=replace_once(body,'function s=saturation(P,Pgas,T,g,m)','function s=saturation(P,Pgas,T,g,m,probe)');
needle=sprintf('        v=0;');
insertion=sprintf(['        if probe.leverett_candidate\n' ...
    '            target=pc/A; lo=0; hi=1;\n' ...
    '            if target>=.56, z(side)=.99; continue; end\n' ...
    '            for k=1:55\n' ...
    '                mid=(lo+hi)/2; J=1.417*mid-2.12*mid^2+1.263*mid^3;\n' ...
    '                if J<target, lo=mid; else, hi=mid; end\n' ...
    '            end\n' ...
    '            z(side)=min((lo+hi)/2,.9); continue;\n' ...
    '        end\n        v=0;']);
body=replace_once(body,needle,insertion);
write_text(fullfile(folder,'water_mechanism_residual.m'),body);
body=fileread(fullfile(root,'pemfc_water_steady.m'));
body=replace_once(body,'pemfc_water_steady(b,g,m,num,initial)','water_mechanism_solve(b,g,m,num,initial,probe)');
body=strrep(body,'pemfc_water_flux_residual(x,b,g,m)','water_mechanism_residual(x,b,g,m,probe)');
write_text(fullfile(folder,'water_mechanism_solve.m'),body);
copyfile(fullfile(root,'pemfc_water_flux_residual.m'),fullfile(folder,'production_residual_snapshot.m'));
copyfile(fullfile(root,'pemfc_water_steady.m'),fullfile(folder,'production_solver_snapshot.m'));
end

function out=replace_once(body,needle,replacement)
assert(isscalar(strfind(body,needle)),'Diagnostic hook not unique: %s',needle);
out=strrep(body,needle,replacement);
end

function write_text(path,body)
fid=fopen(path,'w','n','UTF-8'); assert(fid>0); guard=onCleanup(@() fclose(fid));
fprintf(fid,'%s',body);
end
