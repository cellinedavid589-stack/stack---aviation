function report=review_xie_water_model(output_dir)
%REVIEW_XIE_WATER_MODEL Independent baseline audit for the Xie water revision.
% output_dir: char/string directory for MAT states, CSV tables and PNG figure.
% Uses captured SI boundaries and the approved lambda=4 endpoint; no coolant, degradation,
% fitting or physical-time advance. Temperature scans hold water partial
% pressure fixed; humidity scans explicitly change that pressure. Failed
% candidates remain invalid and never enter the electrical calculation.
% report: source/version metadata, case table and full candidate/valid states.
% Original snapshot: calibration_results/xie_water_review_20261211/source_before.
% Defaults to a new timestamped directory, preserving the baseline evidence.
root=fileparts(fileparts(mfilename('fullpath')));
addpath(root,fullfile(root,'pemfc_potential'));
if nargin<1
    stamp=char(datetime('now','TimeZone','Asia/Shanghai','Format','yyyyMMdd_HHmmss_SSS'));
    output_dir=fullfile(root,'calibration_results',['xie_water_continuity_' stamp]);
end
if ~isfolder(output_dir), mkdir(output_dir); end
oldpath=path; cleanup=onCleanup(@() path(oldpath));
reference_dir=fullfile(output_dir,'reference_source');
if ~isfolder(reference_dir), mkdir(reference_dir); end
source=fileread(fullfile(root,'calibration_results','xie_water_review_20261211', ...
    'source_before','pemfc_water_flux_residual.m'));
source=strrep(source,'function [res,s,a]=pemfc_water_flux_residual(', ...
    'function [res,s,a]=water_reference_residual(');
fid=fopen(fullfile(reference_dir,'water_reference_residual.m'),'w');
assert(fid>=0); fprintf(fid,'%s',source); fclose(fid); addpath(reference_dir);
% Independent equation-level check: alter only the approved endpoint in
% the frozen baseline. The old residual remains available for comparison.
assert(count(string(source),'1.642')==1);
expected=strrep(source,'water_reference_residual(','water_expected_residual(');
expected=strrep(expected,'1.642','1.622456');
fid=fopen(fullfile(reference_dir,'water_expected_residual.m'),'w'); assert(fid>=0);
fprintf(fid,'%s',expected); fclose(fid);
data=load(fullfile(root,'calibration_results','aviation_water_failure_20261210_235155', ...
    'water_failure_point.mat'),'point'); p=data.point;
event=load(fullfile(root,'calibration_results','aviation_water_failure_20261210_235155', ...
    'trajectory_failure.mat'),'failure_event');
p.boundary.T_K=event.failure_event.diagnostics.heat.T_M_K(p.cell_id);
report=struct('output_dir',output_dir,'model','lambda4_endpoint_1p622456_20261211', ...
    'failure_boundary',p.boundary,'cases',{cell(0,1)},'rows',table());

% Finite one-sided probes of the constitutive relations.
temperatures=[303.15 333.15 353.15 p.boundary.T_K 373.15];
branch_rows=[]; h=1e-9; hd=1e-5;
for T=temperatures
    for v=[2 3 4]
        d=pemfc_water_diffusivity([v-h v+h],T);
        slope=[diff(pemfc_water_diffusivity([v-2*hd v-hd],T)), ...
            diff(pemfc_water_diffusivity([v+hd v+2*hd],T))]/hd;
        branch_rows(end+1,:)=[T v d d(2)-d(1) (d(2)-d(1))/d(1) slope]; %#ok<AGROW>
    end
end
report.branches=array2table(branch_rows,'VariableNames',{'T_K','lambda_boundary', ...
    'D_left_m2_s','D_right_m2_s','jump_m2_s','jump_over_left','slope_left','slope_right'});
report.sorption_one_sided=pemfc_water_sorption([1-h 1 1+h]);
lambda=linspace(0,25,5001);
report.diffusivity_min_m2_s=min(pemfc_water_diffusivity(repmat(lambda,5,1),temperatures.'),[],'all');
writetable(report.branches,fullfile(output_dir,'constitutive_boundaries.csv'));

% Original failed boundary, with independent seeds on both sides of lambda=4.
run_case('failure_warm',p.boundary,p.geometry,p.material,p.initial);
for target=[3.9 4.1]
    initial=p.initial; current=.5*sum(initial.lamda_all(3:4));
    initial.lamda_all(3:4)=initial.lamda_all(3:4)+target-current;
    run_case(sprintf('failure_seed_%.1f',target),p.boundary,p.geometry,p.material,initial);
end
for j=[500 5000 10000 15000 17000]
    b=p.boundary; b.j_A_m2=j;
    run_case(sprintf('fixed_boundary_j_%g',j),b,p.geometry,p.material,[]);
end
for T=[333.15 353.15 363.15 373.15]
    b=p.boundary; b.T_K=T;
    b.C_in_c_mol_m3=p.boundary.C_in_c_mol_m3*p.boundary.T_K/T;
    b.C_in_a_mol_m3=p.boundary.C_in_a_mol_m3*p.boundary.T_K/T;
    run_case(sprintf('fixed_pwater_T_%.2f',T),b,p.geometry,p.material,[]);
end
for rh=[.2 .5 .9 .99 1 1.01]
    b=p.boundary; T=b.T_K; Tc=T-273.15;
    cs=p.material.P_ref_Pa*10^(1.4454e-7*Tc^3-9.1837e-5*Tc^2+.02953*Tc-2.1794)/(p.material.R_J_mol_K*T);
    b.C_in_c_mol_m3=rh*cs; b.C_in_a_mol_m3=rh*cs;
    run_case(sprintf('both_inlet_RH_%.2f',rh),b,p.geometry,p.material,[]);
end

% Five existing experimental boundaries: exercise the independent potential
% entry only after a valid water root. They are not new calibration targets.
data=load(fullfile(root,'calibration_results','water_flux_repair_20261210_105629_628', ...
    'flux_repair.mat'),'r'); prior=data.r;
report.electrical=table(); report.electrical_states=cell(5,1);
for k=1:5
    pt=prior.points{k,1}; label=['polarization_' char(prior.targets.source_column(k))];
    run_case(label,pt.boundary,pt.geometry,pt.material,[]);
    item=report.cases{end}; voltage=NaN; field_residual=NaN;
    if item.diagnostics.valid
        s=item.state;
        w=struct('lambda_a',s.lamda(3),'lambda_c',s.lamda(1),'lambda_m',s.lamda(2), ...
            's_a',s.s_a(1:3),'s_c',s.s_c(1:3));
        e=pemfc_potential_batch(pt.electrical_boundary,w,1,prior.parameters,prior.field_numerics,[]);
        voltage=e.V_cell_V; field_residual=e.diagnostics.max_residual_inf;
        report.electrical_states{k}=e;
    end
    report.electrical=[report.electrical;table(string(label),item.diagnostics.valid,voltage,field_residual, ...
        'VariableNames',{'case_id','water_valid','V_cell_V','field_residual_inf'})];
end

files={'pemfc_water_diffusivity.m','pemfc_water_sorption.m','pemfc_water_flux_residual.m', ...
    'pemfc_water_steady.m','Output_V.m','Post_Output_V.m','calibration/review_xie_water_model.m'};
report.static=struct(); snapshot=fullfile(output_dir,'source_used');
if ~isfolder(snapshot), mkdir(snapshot); end
for k=1:numel(files)
    [~,name,ext]=fileparts(files{k});
    copyfile(fullfile(root,files{k}),fullfile(snapshot,[name ext]));
    report.static.(name)=checkcode(fullfile(root,files{k}),'-id');
end
report.summary=struct('case_count',height(report.rows),'valid_count',sum(report.rows.valid), ...
    'max_reference_residual_difference',max(report.rows.reference_residual_difference,[],'omitnan'), ...
    'max_expected_residual_difference',max(report.rows.expected_residual_difference,[],'omitnan'), ...
    'max_valid_total_water_error_mol_m2_s',max(abs(report.rows.total_balance_mol_m2_s(report.rows.valid))), ...
    'electrical_valid_count',sum(report.electrical.water_valid));
save(fullfile(output_dir,'review.mat'),'report');
writetable(report.electrical,fullfile(output_dir,'electrical.csv'));
fid=fopen(fullfile(output_dir,'summary.json'),'w'); assert(fid>=0);
fprintf(fid,'%s',jsonencode(report.summary,PrettyPrint=true)); fclose(fid);
fig=figure('Visible','off','Position',[100 100 1100 780]);
tiledlayout(2,2);
nexttile; plot(lambda,pemfc_water_diffusivity(lambda,p.boundary.T_K),'LineWidth',1.2);
xline(2,':'); xline(3,':'); xline(4,':'); xlabel('lambda'); ylabel('D [m^2/s]'); title('Current diffusion: continuous at lambda=4'); grid on;
nexttile; act=linspace(.9999,1.0001,1001); plot(act,pemfc_water_sorption(act),'LineWidth',1.2);
xline(1,':'); xlabel('Activity'); ylabel('Equilibrium lambda'); title('Unchanged sorption jump near a=1'); grid on;
nexttile; idx=startsWith(report.rows.case_id,'fixed_boundary_j_') & report.rows.valid;
plot(report.rows.j_A_m2(idx)/1e4,report.rows{idx,{'lambda_c','lambda_m','lambda_a'}},'o-');
xlabel('j [A/cm^2]'); ylabel('lambda'); legend('CCL','PEM','ACL','Location','best'); title('Valid roots: fixed T, P and water partial pressure'); grid on;
nexttile; semilogy(1:height(report.rows),report.rows.residual_inf,'o'); hold on;
idx=~report.rows.valid; semilogy(find(idx),report.rows.residual_inf(idx),'rx','MarkerSize',9);
yline(1e-9,':'); xlabel('Case index'); ylabel('Scaled residual infinity norm'); title('Invalid candidates marked red'); grid on;
exportgraphics(fig,fullfile(output_dir,'water_review.png'),'Resolution',160); close(fig);
disp(report.summary);

    function run_case(label,b,g,m,initial)
        [s,d]=pemfc_water_steady(b,g,m,struct('residual_tol',1e-9),initial);
        [current_residual,~,a]=pemfc_water_flux_residual(d.x,b,g,m);
        residual_only=pemfc_water_flux_residual(d.x,b,g,m);
        assert(isequal(current_residual,residual_only),'WaterReview:AuditSideEffect', ...
            'Requesting audit output changed the residual.');
        reference_residual=water_reference_residual(d.x,b,g,m);
        difference=norm(current_residual-reference_residual,Inf);
        expected_residual=water_expected_residual(d.x,b,g,m);
        expected_difference=norm(current_residual-expected_residual,Inf);
        % Verify only the approved equation edit; not physical validation.
        assert(expected_difference<=100*eps(max(1,norm(expected_residual,Inf))), ...
            'WaterReview:EquationChanged','Equations changed beyond the approved diffusion endpoint.');
        item=struct('case_id',label,'boundary',b,'geometry',g,'material',m, ...
            'initial',initial,'state',s,'diagnostics',d,'is_failed_candidate',~d.valid);
        report.cases{end+1,1}=item;
        row=table(string(label),b.T_K,b.j_A_m2,d.valid,d.scaled_residual_inf,string(d.optimizer_output.reason), ...
            s.lamda(1),s.lamda(2),s.lamda(3),s.s_c(3),s.s_a(3),a.CL_RH(1),a.CL_RH(2), ...
            a.total_balance_mol_m2_s,a.MEA_film_total_balance_mol_m2_s, ...
            sum(a.channel_phase_correction_mol_m2_s),a.membrane_net_a_to_c_mol_m2_s,difference,expected_difference, ...
            'VariableNames',{'case_id','T_K','j_A_m2','valid','residual_inf','reason','lambda_c','lambda_m', ...
            'lambda_a','s_ccl','s_acl','RH_ccl','RH_acl','total_balance_mol_m2_s', ...
            'MEA_film_total_balance_mol_m2_s','channel_phase_correction_mol_m2_s','net_a_to_c_mol_m2_s', ...
            'reference_residual_difference','expected_residual_difference'});
        report.rows=[report.rows;row];
        save(fullfile(output_dir,'review.mat'),'report');
        writetable(report.rows,fullfile(output_dir,'water_cases.csv'));
        fprintf('%s valid=%d residual=%.9g lambda=[%.6g %.6g %.6g]\n',label,d.valid,d.scaled_residual_inf,s.lamda);
    end
end
