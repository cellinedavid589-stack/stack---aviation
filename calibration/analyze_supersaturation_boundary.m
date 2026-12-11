function report=analyze_supersaturation_boundary()
%ANALYZE_SUPERSATURATION_BOUNDARY Isolate the channel correction at 333.15 K.
% No input. Saved SI boundary/materials from the approved lambda=4 study.
% Runs alpha-only and area-only diagnostic interventions with the current
% Newton algorithm/tolerance/domain, writing full MAT states and CSV/PNG.
% Production equations and parameters remain unchanged. No electrical or
% flight solve. Output report contains cases, rows, boundary-equivalence table
% and source paths. Failed candidates are never used for continuation.
root=fileparts(fileparts(mfilename('fullpath'))); oldpath=path;
cleanup=onCleanup(@() path(oldpath));
addpath(root,fullfile(root,'calibration'));
data=load(fullfile(root,'calibration_results','xie_water_continuity_20261211','review.mat'),'report');
prior=data.report; p=prior.cases{9}; warm=prior.cases{10};
stamp=char(datetime('now','TimeZone','Asia/Shanghai','Format','yyyyMMdd_HHmmss_SSS'));
out=fullfile(root,'calibration_results',['water_boundary_isolation_' stamp]); mkdir(out);
kernel=fullfile(out,'diagnostic_kernel'); mkdir(kernel);
source=fileread(fullfile(root,'pemfc_water_steady.m'));
oldheader='function [s,d]=pemfc_water_steady(b,g,m,num,initial)';
newheader='function [s,d]=water_probe_steady(b,g,m,num,initial,channel_factors)';
assert(count(string(source),oldheader)==1);
source=strrep(source,oldheader,newheader);
assert(count(string(source),'pemfc_water_flux_residual(x,b,g,m)')==2);
source=strrep(source,'pemfc_water_flux_residual(x,b,g,m)', ...
    'probe_supersaturation_residual(x,b,g,m,channel_factors)');
fid=fopen(fullfile(kernel,'water_probe_steady.m'),'w'); assert(fid>=0);
fprintf(fid,'%s',source); fclose(fid); addpath(kernel);
files={'pemfc_water_flux_residual.m','pemfc_water_steady.m','pemfc_water_diffusivity.m', ...
    'pemfc_water_sorption.m','calibration/probe_supersaturation_residual.m', ...
    'calibration/analyze_supersaturation_boundary.m'};
snapshot=fullfile(out,'source_used'); mkdir(snapshot);
for k=1:numel(files), copyfile(fullfile(root,files{k}),snapshot); end
report=struct('output_dir',out,'boundary',p.boundary,'geometry',p.geometry, ...
    'material',p.material,'cases',{cell(0,1)},'rows',table());
report.base_equivalence=boundary_equivalence(p.boundary,p.geometry,p.material);
area=p.geometry; area.A_in_m2=.014605;
report.area_equivalence=boundary_equivalence(p.boundary,area,p.material);
writetable(report.base_equivalence,fullfile(out,'base_boundary_equivalence.csv'));
writetable(report.area_equivalence,fullfile(out,'area_boundary_equivalence.csv'));

% Check wrapper at alpha=[1,1] on the saved failed candidate, not just roots.
base=pemfc_water_flux_residual(p.diagnostics.x,p.boundary,p.geometry,p.material);
same=probe_supersaturation_residual(p.diagnostics.x,p.boundary,p.geometry,p.material,[1 1]);
assert(isequal(base,same),'WaterBoundary:WrapperChanged','alpha=1 changed the equations.');
run_case('original_cold',[1 1],p.geometry,[]);
original=report.cases{end};
assert(isequal(original.diagnostics.x,p.diagnostics.x) && ...
    original.diagnostics.scaled_residual_inf==p.diagnostics.scaled_residual_inf, ...
    'WaterBoundary:BaselineChanged','The alpha=1 solve differs from the saved production solve.');
report.production_baseline_reproduced=true;
run_case('no_channel_term_cold',[0 0],p.geometry,[]); no_channel=report.cases{end};
run_case('no_channel_term_warm',[0 0],p.geometry,warm.state);
run_case('remove_cathode_only',[0 1],p.geometry,[]);
run_case('remove_anode_only',[1 0],p.geometry,[]);
if no_channel.diagnostics.valid
    run_case('remove_cathode_only_warm',[0 1],p.geometry,no_channel.state);
    run_case('remove_anode_only_warm',[1 0],p.geometry,no_channel.state);
end
run_case('wall_area_only_cold',[1 1],area,[]);
run_case('wall_area_only_warm',[1 1],area,warm.state);

% Continue the same boundary from no channel term to its full magnitude.
if no_channel.diagnostics.valid
    initial=no_channel.state;
    for factor=[.025 .05 .1 .11 .12 .13 .14 .15 .2 .3 .4 .5 .6 .7 .8 .9 1]
        run_case(sprintf('alpha_path_%.3f',factor),[factor factor],p.geometry,initial);
        if report.cases{end}.diagnostics.valid, initial=report.cases{end}.state; end
    end
end
report.static=struct('runner',checkcode(mfilename('fullpath'),'-id'), ...
    'wrapper',checkcode(fullfile(root,'calibration','probe_supersaturation_residual.m'),'-id'));
save(fullfile(out,'isolation.mat'),'report');
fig=figure('Visible','off','Position',[100 100 1100 760]); tiledlayout(2,2);
nexttile; v=linspace(1,1.16,400); gamma=report.base_equivalence.Gamma.';
plot(v,v.'-(v.'-1).*gamma,'LineWidth',1.2); yline(0,':'); grid on;
xlabel('Actual inlet RH'); ylabel('Algebraic effective RH'); legend('Cathode','Anode','Location','best');
title('Original channel term and transfer area');
nexttile; idx=startsWith(report.rows.case_id,'alpha_path_') | report.rows.case_id=="no_channel_term_cold";
r=report.rows(idx,:); values=r{:,{'lambda_c','lambda_m','lambda_a'}}; values(~r.valid,:)=NaN;
plot(r.alpha_c,values,'o-'); grid on; xlabel('Channel term factor alpha'); ylabel('lambda');
legend('CCL','PEM','ACL','Location','best'); title('Accepted diagnostic roots only');
nexttile; semilogy(1:height(report.rows),report.rows.residual_inf,'o'); hold on;
idx=~report.rows.valid; semilogy(find(idx),report.rows.residual_inf(idx),'rx','MarkerSize',9);
yline(1e-9,':'); grid on; xlabel('Case index'); ylabel('Test-equation residual'); title('Invalid candidates marked red');
nexttile; bar([report.base_equivalence.C_in_mol_m3 report.base_equivalence.C_effective_mol_m3]);
xticklabels({'Cathode','Anode'}); ylabel('Concentration [mol/m^3]'); grid on;
legend('Actual boundary','Algebraic equivalent','Location','best'); title('333.15 K fixed water partial pressure');
exportgraphics(fig,fullfile(out,'boundary_isolation.png'),'Resolution',160); close(fig);
disp(report.base_equivalence); disp(report.rows);
fprintf('OUTPUT_DIR=%s\n',out);

    function run_case(label,alpha,g,initial)
        try
            [s,d]=water_probe_steady(p.boundary,g,p.material,struct('residual_tol',1e-9),initial,alpha);
        catch err
            report.exception=struct('case_id',label,'alpha',alpha,'geometry',g,'initial',initial, ...
                'identifier',err.identifier,'message',err.message);
            save(fullfile(out,'isolation.mat'),'report'); rethrow(err);
        end
        a=d.audit;
        assert(isequal(a.channel_factor_c_a,alpha),'WaterBoundary:FactorChanged', ...
            'The diagnostic factors changed during the solve.');
        independent=probe_supersaturation_residual(d.x,p.boundary,g,p.material,alpha);
        assert(norm(independent,Inf)==d.scaled_residual_inf, ...
            'WaterBoundary:AuditMismatch','Final residual does not match the test equations.');
        item=struct('case_id',label,'boundary',p.boundary,'geometry',g,'material',p.material, ...
            'alpha',alpha,'initial',initial,'state',s,'diagnostics',d);
        report.cases{end+1,1}=item;
        row=table(string(label),alpha(1),alpha(2),g.A_in_m2,d.valid,d.domain_valid,d.scaled_residual_inf, ...
            norm(a.production_residual,Inf),string(d.optimizer_output.reason),s.lamda(1),s.lamda(2),s.lamda(3), ...
            a.CL_RH(1),a.CL_RH(2),s.s_c(3),s.s_a(3),sum(a.channel_phase_correction_mol_m2_s), ...
            a.total_balance_mol_m2_s,a.MEA_film_total_balance_mol_m2_s,a.membrane_net_a_to_c_mol_m2_s, ...
            'VariableNames',{'case_id','alpha_c','alpha_a','transfer_area_m2','valid','domain_valid', ...
            'residual_inf','original_channel_equation_residual_inf','reason','lambda_c','lambda_m','lambda_a', ...
            'CL_RH_c','CL_RH_a','s_ccl','s_acl','channel_term_mol_m2_s','test_total_balance_mol_m2_s', ...
            'MEA_film_balance_mol_m2_s','net_water_a_to_c_mol_m2_s'});
        report.rows=[report.rows;row]; save(fullfile(out,'isolation.mat'),'report');
        writetable(report.rows,fullfile(out,'cases.csv'));
        fprintf('%s valid=%d res=%.6g lambda=[%.6g %.6g %.6g] MEA_balance=%.6g\n', ...
            label,d.valid,d.scaled_residual_inf,s.lamda,a.MEA_film_total_balance_mol_m2_s);
    end
end

function t=boundary_equivalence(b,g,m)
T=b.T_K; Tc=T-273.15;
cs=m.P_ref_Pa*10^(1.4454e-7*Tc^3-9.1837e-5*Tc^2+.02953*Tc-2.1794)/(m.R_J_mol_K*T);
C=[b.C_in_c_mol_m3 b.C_in_a_mol_m3];
D=[2.982e-5 1.055e-4]*(T/333.15)^1.5./([b.P_c_Pa b.P_a_Pa]/m.P_ref_Pa);
h=D*m.Sh*g.A_in_m2/(g.A_act_m2*g.dh_m);
Q=.5*g.dh_m*m.k_cond_s*max(C-cs,0); gamma=.5*g.dh_m*m.k_cond_s./h;
Ceff=C-Q./h; critical=NaN(size(gamma)); critical(gamma>1)=gamma(gamma>1)./(gamma(gamma>1)-1);
t=table(["cathode";"anode"],C.',C.'/cs,repmat(cs,2,1),h.',Q.',gamma.',Ceff.',Ceff.'/cs,critical.', ...
    'VariableNames',{'side','C_in_mol_m3','RH_in','C_sat_mol_m3','h_m_s','Q_channel_mol_m2_s', ...
    'Gamma','C_effective_mol_m3','RH_effective','RH_at_zero_effective_C'});
end
