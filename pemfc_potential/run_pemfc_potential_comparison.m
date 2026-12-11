function r=run_pemfc_potential_comparison(reference_mat,time_indices)
%RUN_PEMFC_POTENTIAL_COMPARISON Replay a saved ramp under matched conditions.
% reference_mat: existing single-stack result.mat (default 60 s, 350 cells).
% time_indices: optional explicit subset of saved times for a probe.
% Re-runs unchanged Output_V at saved T/gas ports, then shares its converged
% lambda/s with new electrical BVP. No new gas/thermal/life time integration.
% Saves MAT/CSV/PNG/JSON and logs in a timestamped potential_results folder.
% Timings distinguish old complete water/thermal evaluation, old frozen
% electrical algebra, and new electrical BVP. No full-system speedup claim.
% Throws and saves a failure report if any old/new solve is invalid.
root=fileparts(fileparts(mfilename('fullpath'))); addpath(root);
if nargin<1 || isempty(reference_mat)
    reference_mat=fullfile(root,'single_stack_results','short_ramp_C_20261125_180125_307','result.mat');
end
v=load(reference_mat,'result'); ref=v.result; clear v;
if nargin<2, time_indices=1:numel(ref.hist.t); end
validateattributes(time_indices,{'numeric'},{'vector','integer','positive','<=',numel(ref.hist.t)});
assert(all(diff(time_indices)>0),'Time indices must increase.');
[c,g,k,tr,num,area0]=pemfc_potential_parameters();
nt=numel(time_indices); nc=ref.params.shared.n; nm=num.N_c; nn=nm+1;
stamp=char(datetime('now','TimeZone','Asia/Shanghai','Format','yyyyMMdd_HHmmss_SSS'));
outdir=fullfile(root,'potential_results',['comparison_' stamp]); mkdir(outdir);
diary(fullfile(outdir,'run.log')); cleanup=onCleanup(@() diary('off'));
r=struct('reference_mat',reference_mat,'output_dir',outdir,'completed',false, ...
    'comparison_scope','Matched saved temperature/gas; shared legacy water states; electrical submodels only', ...
    'constants',c,'geometry',g,'kinetics',k,'transport',tr,'numerics',num, ...
    'matlab_version',version,'computer',computer,'processor',getenv('PROCESSOR_IDENTIFIER'));
r.t_s=ref.hist.t(time_indices); r.J_A_m2=ref.j_A_m2(time_indices);
for name={'V_old','V_new','U_old','U_mean','U_min','U_max','T_K','lambda_c','s_c','power_residual','charge_residual','residual_inf','iterations_a','iterations_c'}
    r.(name{1})=NaN(nt,nc);
end
for name={'U_nodes','phi_s_nodes','phi_p_nodes'}
    r.(name{1})=NaN(nt,nc,nn);
end
for name={'C_Pt','C_hat_Pt','C_g_mid','q_c'}
    r.(name{1})=NaN(nt,nc,nm);
end
r.U_life_layers=NaN(nt,nc,nm);
r.timings=zeros(nt,3); r.old_replay_error=zeros(nt,1); r.old_source_history_error=zeros(nt,1);
r.old_internal_converged=false(nt,1); r.inputs=cell(nt,1);
cache=[]; guesses=cell(nc,1); last_time=NaN; watch=tic;
% File I/O and startup are excluded from reported per-kernel durations.
fprintf('Matched-state comparison: %d times x %d cells; folder %s\n',nt,nc,outdir);
try
    for it=1:nt
        ix=time_indices(it); last_time=ref.hist.t(ix);
        x=ref.hist.stage1.exchange_correct{ix};
        in=x; in.ECSA_factor=ref.hist.ccl.ECSA_factor_cell(ix,:)';
        in.air.RH_in=x.air.composition.RH_in; in.hyd.RH_in=x.hyd.composition.RH_in;
        in.context_label='potential comparison matched-state replay';
        in.phase='comparison'; in.t_eval_s=last_time;
        oldnum=ref.numerics.performance;
        % A deliberately sparse probe must cold-start legacy water states;
        % its cached_fast iteration budget assumes small adjacent changes.
        if it>1 && ix~=time_indices(it-1)+1, cache=[]; end
        t0=tic;
        [old,cache,diag,~]=pemfc_stage1_legacy_performance(in,ref.params.performance,oldnum,cache);
        r.timings(it,1)=toc(t0); r.old_internal_converged(it)=diag.valid;
        assert(diag.valid,'Legacy Output_V did not converge for this comparison.');
        b=struct('J_A_m2',x.j_A_m2,'T_K',x.T_rep_K(:), ...
            'P_a_Pa',x.hyd.P_pre_abs_Pa(:),'P_c_Pa',x.air.P_pre_abs_Pa(:), ...
            'p_H2_inlet_Pa',x.hyd.p_reactant_Pa(:),'p_O2_inlet_Pa',x.air.p_reactant_Pa(:));
        b.C_H2_ch=b.p_H2_inlet_Pa./(c.R*b.T_K).*(1-.5./x.hyd.stoich_cell(:));
        b.C_O2_ch=b.p_O2_inlet_Pa./(c.R*b.T_K).*(1-.5./x.air.stoich_cell(:));
        w=struct('lambda_a',cache.lamda(:,3),'lambda_c',cache.lamda(:,1), ...
            'lambda_m',cache.lamda(:,2),'s_a',cache.s_a(:,1:3),'s_c',cache.s_c(:,1:3));
        r.inputs{it}=struct('boundary',b,'water',w,'ECSA',in.ECSA_factor);
        legacy=pemfc_potential_legacy_electrical(b,w,in.ECSA_factor);
        r.old_replay_error(it)=max(abs(legacy.V_cell_V-old.V_cell_V));
        r.old_source_history_error(it)=max(abs(old.V_cell_V-ref.hist.V(ix,:)'));
        assert(r.old_replay_error(it)<1e-9,'Extracted old electrical algebra differs from Output_V.');
        % Repeat only the fast vectorized old kernel to reduce timer noise.
        t0=tic;
        for repeat=1:30, pemfc_potential_legacy_electrical(b,w,in.ECSA_factor); end
        r.timings(it,2)=toc(t0)/30;
        r.V_old(it,:)=old.V_cell_V'; r.U_old(it,:)=old.ccl.V_ccl_rhe_V';
        r.T_K(it,:)=b.T_K'; r.lambda_c(it,:)=w.lambda_c'; r.s_c(it,:)=w.s_c(:,3)';
        for cell_id=1:nc
            bi=struct('J_A_m2',b.J_A_m2,'T_K',b.T_K(cell_id), ...
                'P_a_Pa',b.P_a_Pa(cell_id),'P_c_Pa',b.P_c_Pa(cell_id), ...
                'C_H2_ch',b.C_H2_ch(cell_id),'C_O2_ch',b.C_O2_ch(cell_id));
            wi=struct('lambda_a',w.lambda_a(cell_id),'lambda_c',w.lambda_c(cell_id), ...
                'lambda_m',w.lambda_m(cell_id),'s_a',w.s_a(cell_id,:),'s_c',w.s_c(cell_id,:));
            ar=area0; ar.c=area0.c*in.ECSA_factor(cell_id);
            t0=tic;
            [o,guesses{cell_id}]=pemfc_potential_solve(bi,wi,ar,g,k,tr,c,num,guesses{cell_id});
            r.timings(it,3)=r.timings(it,3)+toc(t0);
            r.V_new(it,cell_id)=o.V_cell_V;
            r.U_mean(it,cell_id)=o.U_c_mean_RHE_V;
            r.U_min(it,cell_id)=o.U_c_min_RHE_V; r.U_max(it,cell_id)=o.U_c_max_RHE_V;
            r.U_nodes(it,cell_id,:)=o.cathode.U_RHE_V;
            r.phi_s_nodes(it,cell_id,:)=o.cathode.phi_s_V;
            r.phi_p_nodes(it,cell_id,:)=o.cathode.phi_p_V;
            r.C_Pt(it,cell_id,:)=o.cathode.C_Pt_mol_m3;
            r.C_hat_Pt(it,cell_id,:)=o.cathode.C_hat_Pt_mol_m3;
            r.C_g_mid(it,cell_id,:)=o.cathode.C_g_mid_mol_m3;
            r.q_c(it,cell_id,:)=o.cathode.q_A_m3;
            r.U_life_layers(it,cell_id,:)=pemfc_potential_layer_mean( ...
                o.cathode.x_m,o.cathode.U_RHE_V,o.cathode.x_m);
            r.power_residual(it,cell_id)=o.diagnostics.power_error_W_m2;
            r.charge_residual(it,cell_id)=o.diagnostics.charge_error_A_m2;
            r.residual_inf(it,cell_id)=o.diagnostics.residual_inf;
            r.iterations_a(it,cell_id)=o.diagnostics.iterations_a;
            r.iterations_c(it,cell_id)=o.diagnostics.iterations_c;
        end
        fprintf('t=%g s: old %.6f / new %.6f V; Uc %.6f..%.6f; field %.3f s\n', ...
            last_time,mean(r.V_old(it,:)),mean(r.V_new(it,:)),min(r.U_min(it,:)),max(r.U_max(it,:)),r.timings(it,3));
    end
    r.x_c_m=o.cathode.x_m; r.x_c_mid_m=o.cathode.x_mid_m;
    r.elapsed_before_export_s=toc(watch); r.completed=true;
    r.summary=make_summary(r,ref.params.shared.A_act);
    save(fullfile(outdir,'comparison.mat'),'r','-v7.3');
    export_results(r,ref.params.shared.A_act);
    fid=fopen(fullfile(outdir,'summary.json'),'w','n','UTF-8');
    filecleanup=onCleanup(@() fclose(fid));
    fprintf(fid,'%s',jsonencode(r.summary,PrettyPrint=true)); clear filecleanup;
    fprintf('Completed. New electrical %.3f s, old electrical %.6f s, old full evaluation %.3f s.\n',sum(r.timings(:,3)),sum(r.timings(:,2)),sum(r.timings(:,1)));
catch e
    r.failure=struct('time_s',last_time,'identifier',e.identifier,'message',e.message, ...
        'report',getReport(e,'extended','hyperlinks','off'));
    save(fullfile(outdir,'failure.mat'),'r','-v7.3');
    fprintf(2,'%s\n',r.failure.report); rethrow(e);
end
end

function s=make_summary(r,A)
s=struct('scope',r.comparison_scope,'completed',r.completed,'time_points',numel(r.t_s), ...
    'cell_count',size(r.V_old,2),'cell_solves',numel(r.V_old), ...
    'old_voltage_range_V',[min(r.V_old,[],'all') max(r.V_old,[],'all')], ...
    'new_voltage_range_V',[min(r.V_new,[],'all') max(r.V_new,[],'all')], ...
    'mean_voltage_change_V',mean(r.V_new-r.V_old,'all'), ...
    'old_representative_potential_range_V',[min(r.U_old,[],'all') max(r.U_old,[],'all')], ...
    'new_local_potential_range_V',[min(r.U_min,[],'all') max(r.U_max,[],'all')], ...
    'mean_potential_change_V',mean(r.U_mean-r.U_old,'all'), ...
    'max_thickness_span_V',max(r.U_max-r.U_min,[],'all'), ...
    'mean_thickness_span_V',mean(r.U_max-r.U_min,'all'), ...
    'old_electrical_seconds',sum(r.timings(:,2)), ...
    'new_electrical_seconds',sum(r.timings(:,3)), ...
    'old_complete_water_thermal_seconds',sum(r.timings(:,1)), ...
    'new_per_cell_milliseconds',sum(r.timings(:,3))/numel(r.V_old)*1e3, ...
    'new_to_old_electrical_ratio',sum(r.timings(:,3))/sum(r.timings(:,2)), ...
    'max_power_residual_W_m2',max(abs(r.power_residual),[],'all'), ...
    'max_charge_residual_A_m2',max(r.charge_residual,[],'all'), ...
    'max_normalized_residual',max(r.residual_inf,[],'all'), ...
    'max_old_algebra_replay_error_V',max(r.old_replay_error), ...
    'max_old_vs_saved_history_difference_V',max(r.old_source_history_error), ...
    'mean_newton_iterations_a',mean(r.iterations_a,'all'), ...
    'mean_newton_iterations_c',mean(r.iterations_c,'all'), ...
    'C_Pt_range_mol_m3',[min(r.C_Pt,[],'all') max(r.C_Pt,[],'all')], ...
    'mean_O2_surface_to_gas_ratio',mean(r.C_hat_Pt./r.C_g_mid,'all'), ...
    'final_old_stack_power_W',r.J_A_m2(end)*A*sum(r.V_old(end,:)), ...
    'final_new_stack_power_W',r.J_A_m2(end)*A*sum(r.V_new(end,:)));
end

function export_results(r,A)
out=r.output_dir; nt=numel(r.t_s); nc=size(r.V_old,2);
summary=table(r.t_s(:),r.J_A_m2(:),mean(r.V_old,2),mean(r.V_new,2), ...
    mean(r.U_old,2),mean(r.U_mean,2),min(r.U_min,[],2),max(r.U_max,[],2), ...
    r.J_A_m2(:)*A.*sum(r.V_old,2),r.J_A_m2(:)*A.*sum(r.V_new,2), ...
    r.timings(:,1),r.timings(:,2),r.timings(:,3), ...
    'VariableNames',{'t_s','J_A_m2','V_old_mean','V_new_mean','U_old_mean', ...
    'U_new_mean','U_new_min','U_new_max','power_old_W','power_new_W', ...
    'old_full_s','old_electrical_s','new_electrical_s'});
writetable(summary,fullfile(out,'timeseries.csv'));
[tt,cc]=ndgrid(r.t_s,1:nc);
cells=table(tt(:),cc(:),r.V_old(:),r.V_new(:),r.U_old(:),r.U_mean(:),r.U_min(:),r.U_max(:), ...
    r.T_K(:),r.lambda_c(:),r.s_c(:), ...
    'VariableNames',{'t_s','cell_id','V_old','V_new','U_old','U_new_mean','U_new_min','U_new_max','T_K','lambda_c','s_c'});
writetable(cells,fullfile(out,'cell_comparison.csv'));
[tt,cc,ll]=ndgrid(r.t_s,1:nc,1:numel(r.x_c_mid_m));
layers=table(tt(:),cc(:),ll(:),r.U_life_layers(:),r.C_Pt(:),r.C_hat_Pt(:),r.C_g_mid(:),r.q_c(:), ...
    'VariableNames',{'t_s','cell_id','layer_id','U_RHE_V','C_Pt_mol_m3','C_hat_Pt_mol_m3','C_g_mol_m3','q_A_m3'});
writetable(layers,fullfile(out,'cathode_layers.csv'));
f=figure('Visible','off','Position',[100 100 1200 780]); tiledlayout(2,2);
nexttile; plot(r.t_s,[mean(r.V_old,2) mean(r.V_new,2)],'LineWidth',1.5);
xlabel('Time / s'); ylabel('Mean cell voltage / V'); legend('Old','New','Location','best'); grid on;
nexttile; plot(r.t_s,[mean(r.U_old,2) mean(r.U_mean,2) min(r.U_min,[],2) max(r.U_max,[],2)],'LineWidth',1.3);
xlabel('Time / s'); ylabel('Cathode / V vs RHE'); legend('Old representative','New mean','New minimum','New maximum','Location','best'); grid on;
nexttile; cid=ceil(nc/2); ids=unique([1 ceil(nt/2) nt]);
plot(r.x_c_m*1e6,squeeze(r.U_nodes(ids,cid,:))','LineWidth',1.5);
xlabel('CCL: membrane to gas / micrometre'); ylabel('Local U_c / V vs RHE');
legend(compose('t = %g s',r.t_s(ids)),'Location','best'); grid on;
nexttile; semilogy(r.t_s,max(r.timings,realmin),'LineWidth',1.3);
xlabel('Time / s'); ylabel('350-cell evaluation / s');
legend('Old with water/thermal','Old electrical only','New electrical field','Location','best'); grid on;
sgtitle('Matched-state electrical comparison; no new thermal/gas integration');
exportgraphics(f,fullfile(out,'comparison.png'),'Resolution',160); close(f);
end
