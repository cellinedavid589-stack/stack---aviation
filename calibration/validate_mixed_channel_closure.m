function report=validate_mixed_channel_closure()
%VALIDATE_MIXED_CHANNEL_CLOSURE Independent coupled balances, ports and cost.
% Saved boundaries define local T/P/j; gas flow for the first 18 scan cases
% uses saved failing-cell stoichiometry. Five polarization cases use their
% explicit performance inlet. Times are measured after warm-up, alternately
% executing 16/18-variable cores, 7 repetitions; no fitting or time advance.
root=fileparts(fileparts(mfilename('fullpath'))); addpath(root,fullfile(root,'pemfc_potential'));
stamp=char(datetime('now','TimeZone','Asia/Shanghai','Format','yyyyMMdd_HHmmss_SSS'));
out=fullfile(root,'calibration_results','water_boundary_revision_20261211',['mixed_' stamp]); mkdir(out);
old=load(fullfile(root,'calibration_results','xie_water_continuity_20261211','review.mat'),'report');
oldp=load(fullfile(root,'calibration_results','water_flux_repair_20261210_105629_628','flux_repair.mat'),'r');
event=load(fullfile(root,'calibration_results','aviation_water_failure_20261210_235155','trajectory_failure.mat'),'failure_event');
x=event.failure_event.diagnostics.performance_exchange; st=[x.air.stoich_cell(334) x.hyd.stoich_cell(334)];
report=struct('output_dir',out,'cases',{cell(0,1)},'rows',table(),'ports',table(),'cost',table(),'stoich_scan',st);
for k=1:23
    pt=old.report.cases{k}; b=pt.boundary;
    b.C_channel_c_mol_m3=b.C_in_c_mol_m3; b.C_channel_a_mol_m3=b.C_in_a_mol_m3;
    b=rmfield(b,{'C_in_c_mol_m3','C_in_a_mol_m3'});
    [g,m]=pemfc_water_parameters(pt.geometry.A_act_m2);
    if k>18
        in=oldp.r.points{k-18,1}.input; air=in.air; hyd=in.hyd;
    else
        ps=pemfc_stage1_saturation_pressure(b.T_K); cs=ps/(m.R_J_mol_K*b.T_K);
        air=struct('P_pre_abs_Pa',b.P_c_Pa,'stoich_cell',st(1),'RH_in',b.C_channel_c_mol_m3/cs);
        hyd=struct('P_pre_abs_Pa',b.P_a_Pa,'stoich_cell',st(2),'RH_in',b.C_channel_a_mol_m3/cs);
    end
    channels=[pemfc_channel_inlet_from_port('air',air,1,b.T_K,b.j_A_m2*g.A_act_m2,m), ...
        pemfc_channel_inlet_from_port('hyd',hyd,1,b.T_K,b.j_A_m2*g.A_act_m2,m)];
    [s,d]=pemfc_water_channel_steady(b,g,m,channels);
    assert(isequal(pemfc_water_channel_residual(d.x,b,g,m,channels), ...
        residual_with_audit(d.x,b,g,m,channels)),'MixedWater:Audit','Audit changes residual.');
    item=struct('case_id',pt.case_id,'boundary',b,'geometry',g,'material',m,'channels',channels,'state',s,'diagnostics',d);
    report.cases{end+1,1}=item;
    rh=[NaN NaN]; liquid=rh; heat=rh;
    if d.valid
        for side=1:2
            q=d.audit.channel{side}; rh(side)=q.RH; liquid(side)=q.n_liquid_out_mol_s; heat(side)=q.Q_phase_W;
            assert(abs(sum(q.gas_y_mol)-1)<1e-14 && q.RH<=1+1e-12);
        end
        assert(abs(d.audit.full_cell_water_balance_mol_s)<1e-10);
    end
    report.rows=[report.rows;table(string(pt.case_id),d.valid,d.scaled_residual_inf,d.optimizer_output.iterations, ...
        d.optimizer_output.funcCount,string(d.optimizer_output.reason),s.lamda(1),s.lamda(2),s.lamda(3), ...
        rh(1),rh(2),liquid(1),liquid(2),heat(1),heat(2),d.audit.full_cell_water_balance_mol_s, ...
        'VariableNames',{'case_id','valid','residual_inf','iterations','evaluations','reason','lambda_c','lambda_m','lambda_a', ...
        'RH_c','RH_a','liquid_c_mol_s','liquid_a_mol_s','phase_c_W','phase_a_W','water_balance_mol_s'})];
    fprintf('MIXED %s valid=%d residual=%.3g iterations=%d RH=[%.6g %.6g]\n',pt.case_id,d.valid,d.scaled_residual_inf,d.optimizer_output.iterations,rh);
    save_report();
end
prior=oldp.r; num=struct('mode','cached_fast','verbose_timing',false,'potential',prior.field_numerics);
for k=1:5
    pt=prior.points{k,1}; in=pt.input; item=report.cases{18+k}; s=item.state; d=item.diagnostics;
    p=struct('n',1,'A_act',item.geometry.A_act_m2,'model','potential_field','potential',prior.parameters, ...
        'water_geometry',item.geometry,'water_material',item.material,'water_channel_model','well_mixed_equilibrium');
    in.health=pemfc_stage1_health(1,1,linspace(0,p.potential.geometry.L_c_m,num.potential.N_c+1).');
    if ~d.valid, continue; end
    eb=pt.electrical_boundary;
    eb.C_O2_ch=d.audit.channel{1}.gas_y_mol(1)*item.boundary.P_c_Pa/(item.material.R_J_mol_K*item.boundary.T_K);
    eb.C_H2_ch=d.audit.channel{2}.gas_y_mol(1)*item.boundary.P_a_Pa/(item.material.R_J_mol_K*item.boundary.T_K);
    w=struct('lambda_a',s.lamda(3),'lambda_c',s.lamda(1),'lambda_m',s.lamda(2),'s_a',s.s_a(1:3),'s_c',s.s_c(1:3));
    e=pemfc_potential_batch(eb,w,in.health,prior.parameters,prior.field_numerics,[]);
    [cold,cache,dc,tc]=pemfc_stage1_performance(in,p,num,[]);
    [warm,~,dw,tw]=pemfc_stage1_performance(in,p,num,cache);
    assert(dc.valid && dw.valid && abs(cold.V_cell_V-e.V_cell_V)<1e-8 && abs(cold.V_cell_V-warm.V_cell_V)<1e-8);
    assert(tc.water_solver_dimension==18 && ~tc.cache_reused && tw.cache_reused);
    cp=p; cp.water_channel_model='prescribed'; [base,~,~,tb]=pemfc_stage1_performance(in,cp,num,cache);
    assert(~tb.cache_reused,'MixedWater:StaleCache','Mode change reused water cache.');
    report.ports=[report.ports;table(string(item.case_id),base.V_cell_V,cold.V_cell_V,abs(cold.V_cell_V-e.V_cell_V), ...
        abs(cold.V_cell_V-warm.V_cell_V),tc.water_function_evaluations,tw.water_function_evaluations, ...
        'VariableNames',{'case_id','prescribed_V','mixed_V','independent_difference_V','warm_difference_V','cold_evaluations','warm_evaluations'})];
    save_report();
end
% A limited numerical budget must fail without publishing a voltage.
bad=num; bad.water_numerics=struct('max_iterations',1); report.failure_rejected=false;
try, pemfc_stage1_performance(in,p,bad,[]);
catch err, report.failure_identifier=err.identifier; report.failure_rejected=strcmp(err.identifier,'OutputV:WaterNotConverged'); end
assert(report.failure_rejected);
% Shared legacy production/Post diagnostic path, including explicit inlet.
legacy=p; legacy.model='legacy';
[prod,legacycache,dp]=pemfc_stage1_performance(in,legacy,num,[]);
global Output_V_cache Output_V_timing
Output_V_cache=[]; Output_V_timing=[];
inlet=struct('mode','unified_composition','air',in.air,'hyd',in.hyd);
if ~isfield(in.air,'composition'), inlet=[]; end
wp=struct('geometry',p.water_geometry,'material',p.water_material,'channel_model',p.water_channel_model);
[vm,~,lm,~,~,~,post]=Post_Output_V(in.T_rep_K,inlet,wp);
report.post_difference_V=abs(vm(1)-prod.V_cell_V); report.post_lambda_difference=max(abs(lm-legacycache.lamda));
assert(dp.valid && report.post_difference_V<1e-10 && report.post_lambda_difference<1e-10 && post.water.valid);
% Alternating timing at identical external conditions. Physics differs, so
% include residual counts and cold/warm starts instead of claiming pure flop cost.
for k=[1 9 19:23]
    item=report.cases{k}; if ~item.diagnostics.valid, continue; end
    b=item.boundary; g=item.geometry; m=item.material; ch=item.channels;
    [s16,d16]=pemfc_water_steady(b,g,m); [s18,d18]=pemfc_water_channel_steady(b,g,m,ch);
    assert(d16.valid && d18.valid);
    for warmflag=[false true]
        i16=[]; i18=[]; if warmflag, i16=s16; i18=s18; end
        bt=b; ct=ch;
        if warmflag, bt.T_K=bt.T_K+.01; ct(1).T_K=bt.T_K; ct(2).T_K=bt.T_K; end
        t16=zeros(7,1); t18=t16;
        for repeat=1:8
            if mod(repeat,2)
                watch=tic; [~,d16]=pemfc_water_steady(bt,g,m,struct(),i16); a=toc(watch);
                watch=tic; [~,d18]=pemfc_water_channel_steady(bt,g,m,ct,struct(),i18); z=toc(watch);
            else
                watch=tic; [~,d18]=pemfc_water_channel_steady(bt,g,m,ct,struct(),i18); z=toc(watch);
                watch=tic; [~,d16]=pemfc_water_steady(bt,g,m,struct(),i16); a=toc(watch);
            end
            assert(d16.valid && d18.valid); if repeat>1, t16(repeat-1)=a; t18(repeat-1)=z; end
        end
        report.cost=[report.cost;table(string(item.case_id),warmflag,median(t16),median(t18),median(t18)/median(t16), ...
            d16.optimizer_output.iterations,d18.optimizer_output.iterations,d16.optimizer_output.funcCount,d18.optimizer_output.funcCount, ...
            'VariableNames',{'case_id','warm_T_step_0p01K','seconds_16','seconds_18','time_ratio','iterations_16','iterations_18','evaluations_16','evaluations_18'})];
        save_report();
    end
end
files={'pemfc_water_parameters','pemfc_water_initial_guess','pemfc_water_newton','pemfc_water_steady','pemfc_water_flux_residual', ...
    'pemfc_water_channel_residual','pemfc_water_channel_steady','pemfc_channel_water_equilibrium','pemfc_channel_inlet_from_port', ...
    'Output_V','Post_Output_V','pemfc_stage1_parameters','pemfc_stage1_legacy_performance','compute_nernst_partial_pressures'};
mkdir(fullfile(out,'source_used')); report.static=struct();
for k=1:numel(files)
    file=[files{k} '.m']; copyfile(fullfile(root,file),fullfile(out,'source_used',file)); report.static.(files{k})=checkcode(file,'-id');
end
copyfile([mfilename('fullpath') '.m'],fullfile(out,'source_used'));
save_report(); disp(report.rows); disp(report.ports); disp(report.cost); fprintf('OUTPUT_DIR=%s\n',out);
    function save_report()
        save(fullfile(out,'validation.mat'),'report'); writetable(report.rows,fullfile(out,'water_cases.csv'));
        if ~isempty(report.ports), writetable(report.ports,fullfile(out,'ports.csv')); end
        if ~isempty(report.cost), writetable(report.cost,fullfile(out,'cost.csv')); end
    end
end
function r=residual_with_audit(x,b,g,m,c)
[r,~,~]=pemfc_water_channel_residual(x,b,g,m,c);
end
