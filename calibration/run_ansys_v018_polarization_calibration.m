function r=run_ansys_v018_polarization_calibration(data_dir)
%RUN_ANSYS_V018_POLARIZATION_CALIBRATION First CFD-conditioned kinetic trial.
% data_dir: char/string directory containing the imported targets_si.csv.
% Output r: inputs, baseline parameters, converged water states, one-factor
% fits and diagnostics. All core ports SI; display current density A/cm2.
% Uses saved fields only, with CFD membrane mean T as representative T.
% Fits i0_c at fixed water; never changes shared model defaults or physics.
% Missing/failed states remain explicit and are excluded from optimization.
% Saves MAT/CSV/JSON/source snapshots and plots under calibration_results.
root=fileparts(fileparts(mfilename('fullpath')));
addpath(root,fullfile(root,'pemfc_potential'));
if nargin<1, data_dir=fullfile(root,'calibration_data','ansys_v018_20261210'); end
x=readtable(fullfile(data_dir,'targets_si.csv'),'TextType','string');
x=x(isfinite(x.T_mem_mean_K) & isfinite(x.P_in_a_abs_Pa) & isfinite(x.P_in_c_abs_Pa),:);
assert(height(x)==5 && sum(x.review_role=="anchor_candidate")==1,'Unexpected target set.');
[c,g,k,tr,fn,area]=pemfc_potential_parameters(); fn.N_a=20; fn.N_c=40;
pp=struct('constants',c,'geometry',g,'kinetics',k,'transport',tr,'area',area);
wn=struct('mode','cached_fast','verbose_timing',false, ...
    'water_solver','flux_steady','reuse_s_interface',false,'warm_min_iter',500,'warm_max_iter',1000);
settle=struct('max_polish_calls',60,'voltage_tol_V',1e-4, ...
    'lambda_abs_tol',1e-3,'s_abs_tol',1e-4);
stamp=char(datetime('now','TimeZone','Asia/Shanghai','Format','yyyyMMdd_HHmmss_SSS'));
outdir=fullfile(root,'calibration_results',['ansys_v018_' stamp]); mkdir(outdir);
diary(fullfile(outdir,'run.log')); cleanup=onCleanup(@() diary('off'));
r=struct('scope','Provisional CFD-conditioned i0_c trial; unchanged baseline physics', ...
    'output_dir',outdir,'data_dir',data_dir,'targets',x,'parameters',pp, ...
    'field_numerics',fn,'water_numerics',wn,'settle',settle,'points',{cell(height(x),1)}, ...
    'matlab_version',version,'started_at',char(datetime('now','TimeZone','Asia/Shanghai')));
r.sources=source_inventory(root); writetable(r.sources,fullfile(outdir,'source_manifest.csv'));
for i=1:height(r.sources)
    dest=fullfile(outdir,'source_used',r.sources.Name{i});
    if ~isfolder(fileparts(dest)), mkdir(fileparts(dest)); end
    copyfile(fullfile(root,r.sources.Name{i}),dest);
end
copyfile(fullfile(data_dir,'targets_si.csv'),fullfile(outdir,'targets_si.csv'));
copyfile(fullfile(data_dir,'source_audit.json'),fullfile(outdir,'source_audit.json'));
watch=tic; rows=table();
for i=1:height(x)
    [in,b]=boundary(x(i,:),c);
    pt=settle_point(in,b,pp,fn,wn,settle,x.area_m2(i));
    r.points{i}=pt; rows=[rows;point_row(x(i,:),pt)]; %#ok<AGROW>
    r.rows=rows; save(fullfile(outdir,'calibration.mat'),'r','-v7.3');
    writetable(rows,fullfile(outdir,'baseline.csv'));
    fprintf('%s j=%.8f A/cm2: %s, model %.7f V, target %.3f V; %.1f s\n', ...
        x.source_column(i),x.j_saved_A_m2(i)/1e4,pt.status,rows.V_baseline_V(end),x.voltage_V(i),pt.elapsed_s);
end
valid=find(rows.water_settled); anchor=find(x.review_role=="anchor_candidate");
fits=struct('log_factor_search_bounds',[-log(100),log(100)], ...
    'anchor_factor',NaN,'pooled_factor',NaN,'anchor_status','not_available', ...
    'pooled_status','not_available','baseline_i0_c_A_m2Pt',k.i0_c_A_m2Pt);
rows.factor_for_point=NaN(height(x),1); rows.V_anchor_fit_V=NaN(height(x),1);
rows.V_pooled_fit_V=NaN(height(x),1);
for i=valid'
    [fac,status]=fit_point(r.points{i},x.voltage_V(i),pp,fn,fits.log_factor_search_bounds);
    rows.factor_for_point(i)=fac;
    fprintf('Point %s i0_c factor: %.8g (%s)\n',x.source_column(i),fac,status);
    if i==anchor, fits.anchor_factor=fac; fits.anchor_status=status; end
end
if numel(valid)>=2
    objective=@(z) sum(arrayfun(@(i) ...
        (voltage_at(z,r.points{i},pp,fn)-x.voltage_V(i))^2,valid));
    [z,ss,flag]=fminbnd(objective,fits.log_factor_search_bounds(1), ...
        fits.log_factor_search_bounds(2),optimset('TolX',1e-7,'Display','off'));
    if flag>0
        fits.pooled_factor=exp(z); fits.pooled_status='provisional_equal_weight';
        fits.pooled_SSE_V2=ss;
    end
end
for i=valid'
    if isfinite(fits.anchor_factor)
        rows.V_anchor_fit_V(i)=voltage_at(log(fits.anchor_factor),r.points{i},pp,fn);
    end
    if isfinite(fits.pooled_factor)
        rows.V_pooled_fit_V(i)=voltage_at(log(fits.pooled_factor),r.points{i},pp,fn);
    end
end
fits.anchor_i0_c_A_m2Pt=k.i0_c_A_m2Pt*fits.anchor_factor;
fits.pooled_i0_c_A_m2Pt=k.i0_c_A_m2Pt*fits.pooled_factor;
rows.error_baseline_mV=1e3*(rows.V_baseline_V-x.voltage_V);
rows.error_anchor_mV=1e3*(rows.V_anchor_fit_V-x.voltage_V);
rows.error_pooled_mV=1e3*(rows.V_pooled_fit_V-x.voltage_V);
fits.baseline_RMSE_mV=sqrt(mean(rows.error_baseline_mV(valid).^2));
fits.anchor_RMSE_mV=sqrt(mean(rows.error_anchor_mV(valid).^2));
fits.pooled_RMSE_mV=sqrt(mean(rows.error_pooled_mV(valid).^2));
r.rows=rows; r.fits=fits; r.elapsed_s=toc(watch);
r.sources_unchanged=isequal(r.sources,source_inventory(root));
assert(r.sources_unchanged,'Calibration:SourcesChanged','Source changed during run.');
save(fullfile(outdir,'calibration.mat'),'r','-v7.3');
writetable(rows,fullfile(outdir,'calibration.csv'));
write_json(fullfile(outdir,'candidate_fits.json'),fits);
summary=struct('output_dir',outdir,'water_settled',sum(rows.water_settled), ...
    'point_count',height(x),'sources_unchanged',r.sources_unchanged, ...
    'elapsed_s',r.elapsed_s,'fits',fits);
write_json(fullfile(outdir,'summary.json'),summary);
plot_results(r);
fprintf('Complete: %d/%d water states settled. %s\n',sum(rows.water_settled),height(x),outdir);
end

function [in,b]=boundary(x,c)
% Preserve supplied wet mole fractions exactly. Other composition fields
% follow the existing project molar masses; reactive mass flow defines S.
ca=composition('hyd',x.P_in_a_abs_Pa,x.T_in_a_K,[x.y_H2_in x.y_water_in]);
cc=composition('air',x.P_in_c_abs_Pa,x.T_in_c_K,[x.y_O2_in x.y_N2_in x.y_water_in]);
I=x.j_saved_A_m2*x.area_m2;
Sa=(x.m_H2_in_kg_s/.002)/(I/(2*c.F));
Sc=(x.m_O2_in_kg_s/.032)/(I/(4*c.F));
ha=struct('P_pre_abs_Pa',x.P_in_a_abs_Pa,'RH_in',ca.RH_in,'stoich_cell',Sa, ...
    'composition',ca,'p_water_Pa',ca.p_water_in_Pa,'p_reactant_Pa',ca.y_reactant*x.P_in_a_abs_Pa);
hc=struct('P_pre_abs_Pa',x.P_in_c_abs_Pa,'RH_in',cc.RH_in,'stoich_cell',Sc, ...
    'composition',cc,'p_water_Pa',cc.p_water_in_Pa,'p_reactant_Pa',cc.y_reactant*x.P_in_c_abs_Pa);
in=struct('j_A_m2',x.j_saved_A_m2,'T_rep_K',x.T_mem_mean_K,'ECSA_factor',1, ...
    'air',hc,'hyd',ha,'phase','ansys_v018_calibration','t_eval_s',0, ...
    'context_label',sprintf('v018 %s %.3f V',x.source_column,x.voltage_V));
b=struct('J_A_m2',x.j_saved_A_m2,'T_K',x.T_mem_mean_K, ...
    'P_a_Pa',ha.P_pre_abs_Pa,'P_c_Pa',hc.P_pre_abs_Pa, ...
    'p_H2_inlet_Pa',ha.p_reactant_Pa,'p_O2_inlet_Pa',hc.p_reactant_Pa, ...
    'C_H2_ch',ha.p_reactant_Pa/(c.R*x.T_mem_mean_K)*(1-.5/Sa), ...
    'C_O2_ch',hc.p_reactant_Pa/(c.R*x.T_mem_mean_K)*(1-.5/Sc));
end

function z=composition(side,P,T,y)
z=wet_inlet_composition(side,P,T,y(end)*P/pemfc_stage1_saturation_pressure(T));
assert(abs(sum(y)-1)<1e-12,'Source mole fractions do not sum to one.');
z.y_mol=y; z.Y_mass=y.*z.M_kg_mol/sum(y.*z.M_kg_mol);
z.y_reactant=y(1); z.y_water=y(end); z.Y_reactant=z.Y_mass(1);
z.M_mixture_kg_mol=sum(y.*z.M_kg_mol); z.p_water_in_Pa=y(end)*P;
end

function pt=settle_point(in,b,pp,fn,wn,settle,A) %#ok<INUSD> wn used by evalc
p=struct('n',1,'A_act',A,'model','legacy'); %#ok<NASGU> used by evalc
cache=[]; guesses=[]; prev=[];
pt=struct('valid',false,'status','not_run','input',in,'boundary',b,'trace',table(), ...
    'error_id','','error_message',''); watch=tic;
try
    for pass=0:settle.max_polish_calls
        captured=evalc('[old,cache,d,tm]=pemfc_stage1_legacy_performance(in,p,wn,cache);');
        w=struct('lambda_a',cache.lamda(:,3),'lambda_c',cache.lamda(:,1), ...
            'lambda_m',cache.lamda(:,2),'s_a',cache.s_a(:,1:3),'s_c',cache.s_c(:,1:3));
        [e,guesses]=pemfc_potential_batch(b,w,1,pp,fn,guesses);
        dv=Inf; dl=Inf; ds=Inf;
        now=struct('V',[old.V_cell_V e.V_cell_V], ...
            'lambda',[w.lambda_a w.lambda_m w.lambda_c],'s',[w.s_a w.s_c]);
        if ~isempty(prev)
            dv=max(abs(now.V-prev.V)); dl=max(abs(now.lambda-prev.lambda)); ds=max(abs(now.s-prev.s));
        end
        last_checks=isequal([tm.last_sum_liquid_pressure,tm.last_sum_vapor, ...
            tm.last_sum_membrane_water,tm.last_sum_temperature],[8 8 4 6]);
        pt.trace=[pt.trace;table(pass,d.valid,last_checks,tm.cache_reused,dv,dl,ds, ...
            old.V_cell_V,e.V_cell_V,w.lambda_a,w.lambda_m,w.lambda_c, ...
            count(string(captured),"act is small"), ...
            'VariableNames',{'pass','internal_valid','last_checks','cache_reused', ...
            'delta_voltage_V','delta_lambda','delta_s','V_old_V','V_field_V','lambda_a','lambda_m','lambda_c', ...
            'small_activity_messages'})];
        pt.old=old; pt.baseline=e; pt.water=w; pt.cache=cache; pt.guesses=guesses;
        replay=pemfc_potential_legacy_electrical(b,w,1);
        pt.replay_error_V=abs(replay.V_cell_V-old.V_cell_V);
        assert(pt.replay_error_V<1e-9,'Calibration:LegacyReplay','Legacy replay differs.');
        if d.valid && last_checks && pass>0 && dv<settle.voltage_tol_V && ...
                dl<settle.lambda_abs_tol && ds<settle.s_abs_tol
            pt.valid=true; pt.status='settled'; break;
        end
        prev=now;
    end
    if ~pt.valid, pt.status='water_not_settled'; end
catch err
    pt.status='failed'; pt.error_id=err.identifier; pt.error_message=err.message;
    fprintf(2,'%s: %s\n',err.identifier,err.message);
end
pt.elapsed_s=toc(watch);
end

function row=point_row(x,pt)
row=table(x.source_column,x.source_status,x.voltage_V,x.j_saved_A_m2/1e4, ...
    pt.valid,string(pt.status),string(pt.error_id),string(pt.error_message), ...
    x.T_mem_mean_K,x.lambda_mem_mean,pt.input.hyd.stoich_cell,pt.input.air.stoich_cell, ...
    'VariableNames',{'source_column','source_status','V_target_V','j_A_cm2', ...
    'water_settled','status','error_id','error_message','T_rep_K','lambda_mem_CFD', ...
    'stoich_a','stoich_c'});
for name={'V_baseline_V','V_old_V','lambda_a','lambda_m','lambda_c','s_a_cl','s_c_cl', ...
        'field_residual','charge_error_A_m2','power_error_W_m2','replay_error_V'}
    row.(name{1})=NaN;
end
if pt.valid
    e=pt.baseline; w=pt.water;
    row.V_baseline_V=e.V_cell_V; row.V_old_V=pt.old.V_cell_V;
    row.lambda_a=w.lambda_a; row.lambda_m=w.lambda_m; row.lambda_c=w.lambda_c;
    row.s_a_cl=w.s_a(3); row.s_c_cl=w.s_c(3);
    row.field_residual=e.ccl.field_residual_inf;
    row.charge_error_A_m2=e.ccl.charge_error_A_m2; row.power_error_W_m2=e.ccl.power_error_W_m2;
    row.replay_error_V=pt.replay_error_V;
end
row.polish_calls=height(pt.trace)-1;
end

function V=voltage_at(z,pt,pp,fn)
pp.kinetics.i0_c_A_m2Pt=pp.kinetics.i0_c_A_m2Pt*exp(z);
e=pemfc_potential_batch(pt.boundary,pt.water,1,pp,fn,[]); V=e.V_cell_V;
end

function [factor,status]=fit_point(pt,target,pp,fn,bounds)
f=@(z) voltage_at(z,pt,pp,fn)-target;
lo=f(bounds(1)); hi=f(bounds(2));
factor=NaN; status='target_outside_factor_search';
if lo*hi>0, return; end
[z,~,flag]=fzero(f,bounds,optimset('TolX',1e-8,'Display','off'));
if flag>0, factor=exp(z); status='matched'; else, status='solver_failed'; end
end

function plot_results(r)
x=r.rows; j=x.j_A_cm2;
anchor_label='0.700 V anchor factor';
if ~isfinite(r.fits.anchor_factor), anchor_label='Anchor outside search (no line)'; end
f=figure('Visible','off','Color','w','Position',[40 40 1250 870]);
tiledlayout(f,2,2,'TileSpacing','compact');
nexttile; plot(j,x.V_target_V,'ko',j,x.V_baseline_V,'.-', ...
    j,x.V_anchor_fit_V,'.-',j,x.V_pooled_fit_V,'.-','LineWidth',1.2); grid on;
xlabel('Saved current density (A/cm^2)'); ylabel('Cell voltage (V)');
legend('CFD saved snapshots','Baseline',anchor_label,'Provisional pooled factor','Location','best');
title('Fixed inlet flows; per-point CFD mean membrane T');
nexttile; plot(j,[x.error_baseline_mV x.error_anchor_mV x.error_pooled_mV],'.-','LineWidth',1.2);
yline(0,':','HandleVisibility','off'); grid on; xlabel('Current density (A/cm^2)'); ylabel('Model - CFD (mV)');
legend('Baseline','Anchor factor','Pooled factor','Location','best'); title('Voltage residuals');
nexttile; plot(j,[x.lambda_mem_CFD x.lambda_m x.lambda_a x.lambda_c],'.-','LineWidth',1.2);
grid on; xlabel('Current density (A/cm^2)'); ylabel('Water content (mol/mol)');
legend('CFD membrane mean','Model membrane','Model ACL','Model CCL','Location','best'); title('Water-state comparison');
nexttile; semilogy(j,x.factor_for_point,'o-','LineWidth',1.2); grid on;
yline(r.fits.anchor_factor,'--'); yline(r.fits.pooled_factor,':');
xlabel('Current density (A/cm^2)'); ylabel('Required i_{0,c} multiplier'); title('One factor fitted separately at each point');
sgtitle('Ansys v018 initial calibration | provisional data, no default parameter update');
exportgraphics(f,fullfile(r.output_dir,'calibration.png'),'Resolution',170); close(f);
end

function t=source_inventory(root)
names={'Output_V.m','pemfc_stage1_legacy_performance.m','get_output_v_ccl_snapshot.m', ...
    'pemfc_water_steady.m','pemfc_water_flux_residual.m', ...
    'validate_transient_output_v_result.m','compute_nernst_partial_pressures.m', ...
    'wet_inlet_composition.m','pemfc_stage1_saturation_pressure.m','pemfc_stage1_health.m', ...
    'calibration/run_ansys_v018_polarization_calibration.m', ...
    'calibration/prepare_ansys_v018_targets.py'};
files=dir(fullfile(root,'pemfc_potential','*.m'));
for i=1:numel(files), names{end+1}=fullfile('pemfc_potential',files(i).name); end %#ok<AGROW>
hashes=cell(numel(names),1);
for i=1:numel(names)
    fid=fopen(fullfile(root,names{i}),'rb'); assert(fid>=0);
    bytes=fread(fid,Inf,'*uint8'); fclose(fid);
    md=java.security.MessageDigest.getInstance('SHA-256'); md.update(bytes);
    hashes{i}=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
t=table(names(:),hashes,'VariableNames',{'Name','SHA256'});
end

function write_json(path,value)
fid=fopen(path,'w','n','UTF-8'); assert(fid>=0);
fprintf(fid,'%s',jsonencode(value,PrettyPrint=true)); fclose(fid);
end
