function report=explain_xie_supersaturation()
%EXPLAIN_XIE_SUPERSATURATION Diagnose the existing 333.15 K failed case.
% No inputs. Loads saved SI cases; leaves all production equations, physical
% parameters, search guards and 1e-9 residual tolerance unchanged. Tests
% independent initial guesses and cooling continuation at fixed water partial
% pressure. Saves all candidates with validity and local residual evidence.
% report: rows/table, full cases/cell, baseline boundary and output_dir.
root=fileparts(fileparts(mfilename('fullpath'))); addpath(root);
data=load(fullfile(root,'calibration_results','xie_water_continuity_20261211','review.mat'),'report');
prior=data.report; failed=prior.cases{9}; warm=prior.cases{10};
stamp=char(datetime('now','TimeZone','Asia/Shanghai','Format','yyyyMMdd_HHmmss_SSS'));
out=fullfile(root,'calibration_results',['xie_supersaturation_' stamp]); mkdir(out);
report=struct('output_dir',out,'boundary',failed.boundary,'rows',table(),'cases',{cell(0,1)});
run_case('default',failed.boundary,[]);
run_case('warm_353K',failed.boundary,warm.state);
run_case('warm_RH099_at_364K',failed.boundary,prior.cases{16}.state);
b=failed.boundary; m=failed.material; cs=csat(b.T_K,m);
for v=[3 8 14 20]
    initial=struct('Pl_all',[repmat(b.P_c_Pa,1,4) repmat(b.P_a_Pa,1,4)], ...
        'C_vap',cs*ones(1,8),'lamda_all',v*ones(1,4));
    run_case(sprintf('uniform_lambda_%g',v),b,initial);
end
initial=warm.state;
for T=[348.15 343.15 338.15 336.15 335.15 334.15 333.15]
    b=failed.boundary; b.T_K=T;
    b.C_in_c_mol_m3=failed.boundary.C_in_c_mol_m3*failed.boundary.T_K/T;
    b.C_in_a_mol_m3=failed.boundary.C_in_a_mol_m3*failed.boundary.T_K/T;
    run_case(sprintf('cooling_%gK',T),b,initial);
    if report.cases{end}.diagnostics.valid, initial=report.cases{end}.state; end
end
report.static=checkcode(mfilename('fullpath'),'-id');
save(fullfile(out,'diagnosis.mat'),'report');
copyfile([mfilename('fullpath') '.m'],out);
disp(report.rows);
fprintf('OUTPUT_DIR=%s\n',out);

    function run_case(label,b,initial)
        [s,d]=pemfc_water_steady(b,failed.geometry,failed.material,struct(),initial);
        [res,~,a]=pemfc_water_flux_residual(d.x,b,failed.geometry,failed.material);
        [peak,index]=max(abs(res)); cs=csat(b.T_K,failed.material);
        row=table(string(label),b.T_K,b.C_in_c_mol_m3/cs,b.C_in_a_mol_m3/cs, ...
            d.valid,d.domain_valid,peak,index,string(d.optimizer_output.reason),d.optimizer_output.iterations, ...
            min(a.reconstructed_vapor_nodes_mol_m3),a.CL_RH(1),s.lamda(1),s.lamda(2),s.lamda(3), ...
            sum(a.channel_phase_correction_mol_m2_s),a.total_balance_mol_m2_s, ...
            'VariableNames',{'case_id','T_K','inlet_RH_c','inlet_RH_a','valid','domain_valid', ...
            'residual_inf','largest_residual_index','reason','iterations','min_vapor_node_mol_m3', ...
            'CL_RH_c','lambda_c','lambda_m','lambda_a','channel_correction_mol_m2_s','total_balance_mol_m2_s'});
        report.rows=[report.rows;row];
        report.cases{end+1,1}=struct('boundary',b,'geometry',failed.geometry,'material',failed.material, ...
            'initial',initial,'state',s,'diagnostics',d,'residual',res);
        save(fullfile(out,'diagnosis.mat'),'report');
        writetable(report.rows,fullfile(out,'cases.csv'));
        fprintf('%s valid=%d res=%.6g min_Cnode=%.6g RH_ccl=%.6g\n',label,d.valid,peak, ...
            row.min_vapor_node_mol_m3,row.CL_RH_c);
    end
end

function cs=csat(T,m)
Tc=T-273.15;
cs=m.P_ref_Pa*10^(1.4454e-7*Tc^3-9.1837e-5*Tc^2+.02953*Tc-2.1794)/(m.R_J_mol_K*T);
end
