function r=run_pemfc_polarization_comparison(j_A_cm2)
%RUN_PEMFC_POLARIZATION_COMPARISON Fixed-boundary steady single-cell curves.
% Optional j_A_cm2: positive increasing double vector, A/cm2, for a probe.
% Output r: experiment settings, point states/traces, table and output folder.
% Core ports convert current to A/m2. No physical state/time advance.
% Defaults 0.01..2.2 A/cm2 with points around existing legacy branches.
% Uses unchanged real Output_V water/electrical equations, then shares its
% settled water with the current local-field model. Each current cold-starts;
% only repeated SAME-point water solves use guesses. No transient heating,
% stack network, degradation advance, parameter fitting or model edits.
% Writes raw MAT, CSV, JSON, plots and source snapshots under potential_results.
% Failed points stay NaN in plotted curves with explicit recorded reasons.
root=fileparts(fileparts(mfilename('fullpath'))); addpath(root);
if nargin<1, j_A_cm2=unique(round([.01 .02 .05 .1:.1:2.2 .49 .5 .51 1.69 1.7 1.71],8)); end
j_A_cm2=j_A_cm2(:);
validateattributes(j_A_cm2,{'numeric'},{'real','finite','positive','vector'});
assert(all(diff(j_A_cm2)>0),'Current grid must strictly increase.');
[c,g,k,tr,fn,area]=pemfc_potential_parameters();
pp=struct('constants',c,'geometry',g,'kinetics',k,'transport',tr,'area',area);
p=struct('n',1,'A_act',.034925,'model','legacy');
wn=struct('mode','cached_fast','verbose_timing',false, ...
    'reuse_s_interface',false,'warm_min_iter',500,'warm_max_iter',1000);
settle=struct('max_polish_calls',60,'voltage_tol_V',1e-4, ...
    'lambda_abs_tol',1e-3,'s_abs_tol',1e-4);
cases(1)=struct('id','project','label','Project boundary', ...
    'T_K',353.15,'Tin_a_K',348.15,'Tin_c_K',348.15, ...
    'Pa_Pa',270e3,'Pc_Pa',250e3,'RHa',1,'RHc',1,'STa',1.6,'STc',1.6);
cases(2)=struct('id','xie_boundary','label','Xie boundary values; project MEA', ...
    'T_K',353.15,'Tin_a_K',353.15,'Tin_c_K',353.15, ...
    'Pa_Pa',1.5*101325,'Pc_Pa',1.5*101325,'RHa',1,'RHc',1,'STa',3,'STc',4);
stamp=char(datetime('now','TimeZone','Asia/Shanghai','Format','yyyyMMdd_HHmmss_SSS'));
outdir=fullfile(root,'potential_results',['polarization_' stamp]); mkdir(outdir);
diary(fullfile(outdir,'run.log')); clean=onCleanup(@() diary('off'));
r=struct('scope','Isothermal representative single-cell steady comparison; BOL; no fitting', ...
    'output_dir',outdir,'cases',cases,'j_A_cm2',j_A_cm2, ...
    'parameters',pp,'field_numerics',fn,'water_numerics',wn,'settle',settle, ...
    'matlab_version',version,'points',{cell(numel(j_A_cm2),numel(cases))}, ...
    'started_at',char(datetime('now','TimeZone','Asia/Shanghai')));
r.sources=source_inventory(root);
writetable(r.sources,fullfile(outdir,'source_manifest.csv'));
for i=1:height(r.sources)
    dest=fullfile(outdir,'source_used',r.sources.Name{i});
    if ~isfolder(fileparts(dest)), mkdir(fileparts(dest)); end
    copyfile(fullfile(root,r.sources.Name{i}),dest);
end
watch=tic; rows=table();
for ic=1:numel(cases)
    for ij=1:numel(j_A_cm2)
        cfg=cases(ic); j=j_A_cm2(ij);
        [in,b]=boundary(cfg,j,c);
        pt=struct('valid',false,'status','not_run','input',in,'boundary',b, ...
            'trace',table(),'elapsed_s',NaN,'error_id','','error_message','');
        pointwatch=tic; cache=[]; guesses=[]; prev=[];
        try
            for pass=0:settle.max_polish_calls
                [old,cache,d,tm]=pemfc_stage1_legacy_performance(in,p,wn,cache);
                w=water_port(cache);
                ft=tic; [new,guesses]=pemfc_potential_batch(b,w,1,pp,fn,guesses);
                field_elapsed=toc(ft);
                if isempty(prev)
                    dv=Inf; dl=Inf; ds=Inf;
                else
                    dv=max(abs([old.V_cell_V,new.V_cell_V]-prev.V));
                    dl=max(abs([w.lambda_a,w.lambda_m,w.lambda_c]-prev.lam));
                    ds=max(abs([w.s_a,w.s_c]-prev.s));
                end
                row=table(pass,d.valid,tm.iterations,tm.total,field_elapsed,dv,dl,ds, ...
                    tm.last_sum_liquid_pressure,tm.last_sum_vapor,tm.last_sum_membrane_water, ...
                    tm.last_sum_temperature,old.V_cell_V,new.V_cell_V,w.lambda_a,w.lambda_m,w.lambda_c, ...
                    'VariableNames',{'pass','water_internal_valid','iterations','old_water_electrical_s', ...
                    'new_field_s','delta_voltage_V','delta_lambda','delta_s', ...
                    'liquid_checks_of_8','vapor_checks_of_8','lambda_checks_of_4', ...
                    'temperature_checks_of_6','V_old_V','V_new_V','lambda_a','lambda_m','lambda_c'});
                pt.trace=[pt.trace;row];
                pt.old=old; pt.new=new; pt.water=w; pt.cache=cache; pt.guesses=guesses;
                legacy=pemfc_potential_legacy_electrical(b,w,1);
                pt.legacy_replay_error_V=abs(legacy.V_cell_V-old.V_cell_V);
                assert(pt.legacy_replay_error_V<1e-9,'Polarization:Replay','Old algebra replay differs.');
                last_checks=isequal([tm.last_sum_liquid_pressure,tm.last_sum_vapor, ...
                    tm.last_sum_membrane_water,tm.last_sum_temperature],[8 8 4 6]);
                if d.valid && last_checks && pass>0 && dv<settle.voltage_tol_V && ...
                        dl<settle.lambda_abs_tol && ds<settle.s_abs_tol
                    pt.valid=true; pt.status='settled'; break;
                end
                prev=struct('V',[old.V_cell_V,new.V_cell_V], ...
                    'lam',[w.lambda_a,w.lambda_m,w.lambda_c],'s',[w.s_a,w.s_c]);
            end
            if ~pt.valid
                pt.status='same_point_not_settled';
                pt.error_message=sprintf(['After %d same-point continuations: internal=%s, ' ...
                    'delta V=%.3g V, delta lambda=%.3g, delta s=%.3g.'], ...
                    pass,d.status,dv,dl,ds);
            end
        catch err
            pt.status='failed'; pt.error_id=err.identifier; pt.error_message=err.message;
        end
        pt.elapsed_s=toc(pointwatch); r.points{ij,ic}=pt;
        rows=[rows;point_row(cfg.id,j,pt)]; %#ok<AGROW>
        % Preserve partial results if an interactive run is interrupted.
        r.rows=rows; save(fullfile(outdir,'polarization.mat'),'r','-v7.3');
        writetable(rows,fullfile(outdir,'polarization.csv'));
        if pt.valid
            fprintf('%s j=%.3f: old %.6f / field %.6f V; polish %d, dV %.3g V; %.2f s\n', ...
                cfg.id,j,pt.old.V_cell_V,pt.new.V_cell_V,height(pt.trace)-1,pt.trace.delta_voltage_V(end),pt.elapsed_s);
        else
            fprintf(2,'%s j=%.3f: %s [%s] %s\n',cfg.id,j,pt.status,pt.error_id,pt.error_message);
        end
    end
end
r.elapsed_before_export_s=toc(watch); r.rows=rows;
r.sources_unchanged=isequal(r.sources,source_inventory(root));
r.summary=summarize(r);
save(fullfile(outdir,'polarization.mat'),'r','-v7.3');
writetable(rows,fullfile(outdir,'polarization.csv'));
fid=fopen(fullfile(outdir,'summary.json'),'w','n','UTF-8'); assert(fid>=0);
fprintf(fid,'%s',jsonencode(r.summary,PrettyPrint=true)); fclose(fid);
plots(r);
fprintf('Completed: %d/%d settled. Folder: %s\n',sum(rows.valid),height(rows),outdir);
end

function [in,b]=boundary(cfg,j,c)
ca=wet_inlet_composition('hyd',cfg.Pa_Pa,cfg.Tin_a_K,cfg.RHa);
cc=wet_inlet_composition('air',cfg.Pc_Pa,cfg.Tin_c_K,cfg.RHc);
ha=struct('P_pre_abs_Pa',cfg.Pa_Pa,'RH_in',cfg.RHa,'stoich_cell',cfg.STa, ...
    'composition',ca,'p_water_Pa',ca.p_water_in_Pa,'p_reactant_Pa',ca.y_reactant*cfg.Pa_Pa);
hc=struct('P_pre_abs_Pa',cfg.Pc_Pa,'RH_in',cfg.RHc,'stoich_cell',cfg.STc, ...
    'composition',cc,'p_water_Pa',cc.p_water_in_Pa,'p_reactant_Pa',cc.y_reactant*cfg.Pc_Pa);
in=struct('j_A_m2',j*1e4,'T_rep_K',cfg.T_K,'ECSA_factor',1,'air',hc,'hyd',ha, ...
    'phase','steady_polarization','t_eval_s',0,'context_label',sprintf('%s j=%g A/cm2',cfg.id,j));
b=struct('J_A_m2',j*1e4,'T_K',cfg.T_K,'P_a_Pa',cfg.Pa_Pa,'P_c_Pa',cfg.Pc_Pa, ...
    'p_H2_inlet_Pa',ha.p_reactant_Pa,'p_O2_inlet_Pa',hc.p_reactant_Pa, ...
    'C_H2_ch',ha.p_reactant_Pa/(c.R*cfg.T_K)*(1-.5/cfg.STa), ...
    'C_O2_ch',hc.p_reactant_Pa/(c.R*cfg.T_K)*(1-.5/cfg.STc));
end

function w=water_port(cache)
w=struct('lambda_a',cache.lamda(:,3),'lambda_c',cache.lamda(:,1), ...
    'lambda_m',cache.lamda(:,2),'s_a',cache.s_a(:,1:3),'s_c',cache.s_c(:,1:3));
end

function row=point_row(id,j,p)
row=table(string(id),j,p.valid,string(p.status),p.elapsed_s, ...
    string(p.error_id),string(p.error_message),'VariableNames', ...
    {'case_id','j_A_cm2','valid','status','elapsed_s','error_id','error_message'});
names={'V_old_V','V_new_V','P_old_W_cm2','P_new_W_cm2','delta_V', ...
    'U_old_rep_V','U_new_mean_V','U_new_min_V','U_new_max_V','U_span_mV', ...
    'E_old_V','E_new_V','eta_a_old_V','eta_a_new_V','eta_c_old_V','eta_c_new_V', ...
    'ohm_old_V','ohm_new_V','lambda_a','lambda_m','lambda_c','s_a_cl','s_c_cl', ...
    'C_Pt_min_mol_m3','C_Pt_max_mol_m3','C_g_min_mol_m3','C_hat_over_Cg_min', ...
    'field_residual','power_residual_W_m2','charge_residual_A_m2', ...
    'legacy_replay_error_V','polish_calls','last_delta_V','last_delta_lambda','last_delta_s'};
v=NaN(1,numel(names));
if p.valid
    a=p.old.ccl; d=p.new.ccl; w=p.water;
    v=[p.old.V_cell_V,p.new.V_cell_V,j*p.old.V_cell_V,j*p.new.V_cell_V, ...
        p.new.V_cell_V-p.old.V_cell_V,a.V_ccl_rhe_V,d.V_ccl_rhe_V, ...
        d.U_c_min_RHE_V,d.U_c_max_RHE_V,1000*d.U_c_span_V, ...
        a.E_thermo_V,d.E_thermo_V,a.eta_a_V,d.eta_a_V,a.eta_c_V,d.eta_c_V, ...
        a.eta_ohm_V,d.eta_ohm_V,w.lambda_a,w.lambda_m,w.lambda_c,w.s_a(3),w.s_c(3), ...
        min(d.C_Pt_layers_mol_m3),max(d.C_Pt_layers_mol_m3),min(d.C_g_layers_mol_m3), ...
        min(d.C_hat_Pt_layers_mol_m3./d.C_g_layers_mol_m3), ...
        d.field_residual_inf,abs(d.power_error_W_m2),d.charge_error_A_m2, ...
        p.legacy_replay_error_V,height(p.trace)-1,p.trace.delta_voltage_V(end), ...
        p.trace.delta_lambda(end),p.trace.delta_s(end)];
end
for i=1:numel(names), row.(names{i})=v(i); end
if ~isempty(p.trace)
    row.polish_calls=height(p.trace)-1;
    row.last_delta_V=p.trace.delta_voltage_V(end);
    row.last_delta_lambda=p.trace.delta_lambda(end);
    row.last_delta_s=p.trace.delta_s(end);
end
end

function s=summarize(r)
s=struct('scope',r.scope,'output_dir',r.output_dir,'points',height(r.rows), ...
    'settled',sum(r.rows.valid),'failed',sum(~r.rows.valid), ...
    'elapsed_s',r.elapsed_before_export_s,'sources_unchanged',r.sources_unchanged);
for i=1:numel(r.cases)
    failed=r.rows(r.rows.case_id==r.cases(i).id & ~r.rows.valid,:);
    x=r.rows(r.rows.case_id==r.cases(i).id & r.rows.valid,:);
    if isempty(x), s.(r.cases(i).id)=struct('settled',0); continue; end
    [po,io]=max(x.P_old_W_cm2); [pn,in]=max(x.P_new_W_cm2);
    s.(r.cases(i).id)=struct('settled',height(x),'j_range',[min(x.j_A_cm2),max(x.j_A_cm2)], ...
        'invalid_j_A_cm2',failed.j_A_cm2', ...
        'delta_voltage_range_V',[min(x.delta_V),max(x.delta_V)], ...
        'new_local_U_range_V',[min(x.U_new_min_V),max(x.U_new_max_V)], ...
        'max_sampled_power_old_W_cm2',po,'max_sampled_power_new_W_cm2',pn, ...
        'j_at_sampled_power_max_old',x.j_A_cm2(io),'j_at_sampled_power_max_new',x.j_A_cm2(in), ...
        'max_field_residual',max(x.field_residual),'max_old_replay_error_V',max(x.legacy_replay_error_V), ...
        'max_power_residual_W_m2',max(abs(x.power_residual_W_m2)), ...
        'max_charge_residual_A_m2',max(abs(x.charge_residual_A_m2)), ...
        'max_polish_calls',max(x.polish_calls));
end
end

function plots(r)
f=figure('Visible','off','Color','w','Position',[30 30 1250 1000]);
tiledlayout(f,3,2,'TileSpacing','compact');
for i=1:2
    x=r.rows(r.rows.case_id==r.cases(i).id,:); j=x.j_A_cm2;
    nexttile(i); plot(j,[x.V_old_V,x.V_new_V],'.-','LineWidth',1.3); grid on;
    title(r.cases(i).label); ylabel('Cell voltage (V)'); xlabel('Current density (A/cm^2)');
    legend('Legacy acosh','Local-field model','Location','best');
    if any(~x.valid)
        hold on; yl=ylim;
        plot(j(~x.valid),repmat(yl(1),sum(~x.valid),1),'rx','DisplayName','Water not settled');
    end
    xline(.5,':','HandleVisibility','off'); xline(1.7,':','HandleVisibility','off');
    nexttile(i+2); plot(j,[x.P_old_W_cm2,x.P_new_W_cm2],'.-','LineWidth',1.3); grid on;
    ylabel('Gross power density (W/cm^2)'); xlabel('Current density (A/cm^2)');
    nexttile(i+4); hold on;
    plot(j,x.U_old_rep_V,'--','LineWidth',1.3);
    plot(j,x.U_new_mean_V,'LineWidth',1.3);
    plot(j,[x.U_new_min_V,x.U_new_max_V],':','Color',[.5 .5 .5],'LineWidth',1);
    grid on; ylabel('Cathode potential (V vs RHE)'); xlabel('Current density (A/cm^2)');
    legend('Legacy E_{rev}-eta_c proxy','Field thickness mean','Field min','Field max','Location','best');
end
sgtitle('Steady single-cell polarization | 80 degC | original parameters, no fitting');
exportgraphics(f,fullfile(r.output_dir,'polarization.png'),'Resolution',160); close(f);
f=figure('Visible','off','Color','w','Position',[30 30 1250 900]);
tiledlayout(f,3,2,'TileSpacing','compact');
for i=1:2
    x=r.rows(r.rows.case_id==r.cases(i).id,:); j=x.j_A_cm2;
    nexttile(i); plot(j,[x.delta_V,x.E_new_V-x.E_old_V, ...
        x.eta_a_old_V-x.eta_a_new_V,x.eta_c_old_V-x.eta_c_new_V, ...
        x.ohm_old_V-x.ohm_new_V]*1000,'LineWidth',1.3); grid on;
    title(r.cases(i).label); ylabel('Contribution to new - old (mV)'); xlabel('Current density (A/cm^2)');
    legend('Total','Equilibrium','Anode loss','Cathode loss','Conduction loss','Location','best');
    nexttile(i+2); plot(j,[x.lambda_a x.lambda_m x.lambda_c],'LineWidth',1.3); grid on;
    ylabel('Layer mean water content'); xlabel('Current density (A/cm^2)'); legend('ACL','Membrane','CCL','Location','best');
    nexttile(i+4); plot(j,[x.s_a_cl x.s_c_cl],'LineWidth',1.3); grid on;
    ylabel('CL liquid saturation'); xlabel('Current density (A/cm^2)'); legend('ACL','CCL','Location','best');
end
sgtitle('Loss definitions differ between models | shared settled water at each point');
exportgraphics(f,fullfile(r.output_dir,'decomposition_water.png'),'Resolution',160); close(f);
end

function t=source_inventory(root)
names={'Output_V.m','pemfc_stage1_legacy_performance.m','get_output_v_ccl_snapshot.m', ...
    'validate_transient_output_v_result.m','compute_nernst_partial_pressures.m', ...
    'wet_inlet_composition.m','pemfc_stage1_saturation_pressure.m','pemfc_stage1_health.m', ...
    'pemfc_potential/pemfc_potential_parameters.m','pemfc_potential/pemfc_potential_solve.m', ...
    'pemfc_potential/pemfc_potential_reaction.m','pemfc_potential/pemfc_potential_batch.m', ...
    'pemfc_potential/pemfc_potential_legacy_electrical.m', ...
    'pemfc_potential/run_pemfc_polarization_comparison.m'};
hashes=cell(numel(names),1);
for i=1:numel(names)
    fid=fopen(fullfile(root,names{i}),'rb'); assert(fid>=0);
    bytes=fread(fid,Inf,'*uint8'); fclose(fid);
    md=java.security.MessageDigest.getInstance('SHA-256'); md.update(typecast(bytes,'int8'));
    digest=typecast(md.digest(),'uint8'); hashes{i}=lower(reshape(dec2hex(digest,2).',1,[]));
end
t=table(names(:),hashes,'VariableNames',{'Name','SHA256'});
end
