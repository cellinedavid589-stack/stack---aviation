function r=compare_hzx_early_output_v()
%COMPARE_HZX_EARLY_OUTPUT_V Run the requested early HZX polarization model.
% No inputs. Uses five frozen v018 points and a fixed-G water-boundary control.
% Preserves original equations and stopping rules. Writes separate MAT/CSV/PNG
% artifacts, exact HZX source snapshot, and observation-only instrumented copy.
% r contains voltage, all water states, legacy stopping diagnostics and audits.
% Legacy globals below are confined to this experiment adapter and copied
% legacy function; no production core, global declarations or parameters edit.
global RH_cathode RH_anode i_current Stoich_hyd Stoich_air n P_inlet_air P_inlet_hyd A_act
global lamda
root=fileparts(fileparts(mfilename('fullpath')));
source_dir='E:/DeskTop/主要科研/tFNM/HZX_stack'; source_file=fullfile(source_dir,'Output_V.m');
source=fileread(source_file);
input_file=fullfile(root,'calibration_results','repaired_polarization_20261210_112303_558','analysis.mat');
d=load(input_file,'r'); old=d.r;
stamp=char(datetime('now','TimeZone','Asia/Shanghai','Format','yyyyMMdd_HHmmss_SSS'));
outdir=fullfile(root,'calibration_results',['hzx_early_compare_' stamp]); mkdir(outdir);
snapshot=fullfile(outdir,'source_used'); mkdir(snapshot); copyfile(source_file,snapshot);
header='function V=Output_V(T_mea)';
newheader='function [V,diag]=hzx_early_output_v_probe(T_mea,probe)';
body=replace_once(source,header,newheader);
init=sprintf(['if nargin<2, probe=struct(); end\n' ...
    'if isfield(probe,''lambda_seed''), lamda(:)=probe.lambda_seed; lamda_all(:)=probe.lambda_seed; end\n' ...
    'probe_trace=NaN(10001,8);\nwhile ~che']);
body=replace_once(body,'while ~che',init);
record=sprintf(['    probe_trace(counter,:)=[counter,lamda(3),lamda(2),lamda(1), ...\n' ...
    '        max(abs(y-lamda_all)./max(abs(lamda_all),1e-12)), ...\n' ...
    '        max(abs(z-C_vap)./max(abs(C_vap),1e-12)), ...\n' ...
    '        min(C_vap),max(abs(lamda-.5*(lamda_all(1:3)+lamda_all(2:4))))];\n' ...
    '    if ((sum_pl == 8)']);
body=replace_once(body,'    if ((sum_pl == 8)',record);
tail=fileread(fullfile(root,'calibration','hzx_early_probe_tail.txt'));
needle=' %   fprintf(''Value of voltage is :';
body=replace_once(body,needle,[tail newline needle]);
cap='            while ~Pc_check_c(s0(m), i, T0(m),Pc(m))';
body=replace_once(body,cap,sprintf(['            probe_cap_iter=0;\n%s\n' ...
    '                probe_cap_iter=probe_cap_iter+1;\n' ...
    '                if probe_cap_iter>1000, error(''HZXProbe:CapillaryLimit'',''Legacy capillary loop did not terminate.''); end'],cap));
fid=fopen(fullfile(outdir,'hzx_early_output_v_probe.m'),'w','n','UTF-8'); fprintf(fid,'%s',body); fclose(fid);
addpath(root,fullfile(root,'pemfc_potential'),outdir);
guard=onCleanup(@() rmpath(outdir));
original_cwd=pwd; cd(source_dir); original_handle=@Output_V; resolved=functions(original_handle); cd(original_cwd);
assert(strcmpi(strrep(resolved.file,'\','/'),strrep(source_file,'\','/')),'Wrong original Output_V path.');
modes=["v018_matched_water_boundary","fixed_G_water_boundary"];
r=struct('output_dir',outdir,'source_file',source_file,'original_resolved',resolved.file, ...
    'modes',modes,'points',{cell(2,5)},'rows',table(),'restart_rows',table(),'restart_points',{{}});
calibrated=readtable(fullfile(fileparts(input_file),'calibrated_profile.csv'));
for mode=1:2
    for i=1:5
        p=old.points{i}; b=p.water_boundary;
        if mode==2, b=old.points{3}.water_boundary; b.j_A_m2=p.water_boundary.j_A_m2; end
        n=1; A_act=old.targets.area_m2(i); i_current=b.j_A_m2;
        T=b.T_K; tc=T-273.15; cs=101325*10^(1.4454e-7*tc^3-9.1837e-5*tc^2+.02953*tc-2.1794)/(8.314*T);
        RH_cathode=b.C_in_c_mol_m3/cs; RH_anode=b.C_in_a_mol_m3/cs;
        Stoich_hyd=p.input.hyd.stoich_cell; Stoich_air=p.input.air.stoich_cell;
        P_inlet_air=b.P_c_Pa; P_inlet_hyd=b.P_a_Pa;
        setup=struct('RH_cathode',RH_cathode,'RH_anode',RH_anode,'Stoich_hyd',Stoich_hyd, ...
            'Stoich_air',Stoich_air,'P_inlet_air',P_inlet_air,'P_inlet_hyd',P_inlet_hyd,'T_K',T,'j_A_m2',i_current);
        watch=tic; captured=evalc('[V,dg]=hzx_early_output_v_probe(T,struct());');
        rawV=NaN; rawdiff=NaN; rawlambda=NaN;
        raw_captured='';
        if mode==1
            raw_captured=evalc('rawV=original_handle(T);'); rawdiff=rawV-V;
            rawlambda=max(abs(lamda-dg.state.lamda));
        end
        [current,cdg]=pemfc_water_steady(b,p.water_geometry,p.water_material,struct(),[]);
        pt=struct('setup',setup,'water_boundary',b,'V',V,'diagnostics',dg,'raw_V',rawV, ...
            'raw_voltage_difference',rawdiff,'raw_lambda_difference',rawlambda, ...
            'current_state',current,'current_diagnostics',cdg,'elapsed_s',toc(watch), ...
            'legacy_console',captured,'original_console',raw_captured);
        r.points{mode,i}=pt;
        cv=NaN; target=NaN; targetlambda=NaN;
        if mode==1, cv=calibrated.calibrated_V(i); target=old.targets.voltage_V(i); targetlambda=old.targets.lambda_mem_mean(i); end
        a=dg.audit;
        r.rows=[r.rows;table(modes(mode),string(old.targets.source_column(i)),i_current/1e4,T, ...
            RH_anode,RH_cathode,V,cv,target,dg.state.lamda(3),dg.state.lamda(2),dg.state.lamda(1), ...
            current.lamda(2),targetlambda,dg.counter,dg.legacy_checks_passed,dg.forced_stop, ...
            dg.fixed_point.lambda_rel,dg.fixed_point.vapor_rel,a.layer_mean_discrepancy, ...
            a.dissolved_balance/a.generation,a.total_balance/a.generation, ...
            rawdiff,rawlambda,pt.elapsed_s,'VariableNames',{'mode','column','j_A_cm2','T_K', ...
            'RH_a_model','RH_c_model','legacy_V','current_calibrated_V','Ansys_V', ...
            'legacy_lambda_a','legacy_lambda_m','legacy_lambda_c','current_lambda_m','Ansys_lambda_m', ...
            'iterations','legacy_checks_passed','forced_stop','lambda_fixed_point_rel', ...
            'vapor_fixed_point_rel','layer_mean_discrepancy','dissolved_balance_over_generation', ...
            'total_balance_over_generation','original_voltage_difference','original_lambda_difference','elapsed_s'})];
        save(fullfile(outdir,'comparison.mat'),'r','-v7.3'); writetable(r.rows,fullfile(outdir,'comparison.csv'));
        fprintf('%s %s j=%.4f V=%.6f lambda=%.6f current=%.6f iter=%d stop=%d rawDiff=%.2g\n', ...
            modes(mode),string(old.targets.source_column(i)),i_current/1e4,V,dg.state.lamda(2),current.lamda(2),dg.counter,dg.legacy_checks_passed,rawdiff);
    end
end
% Initial-state sensitivity of the old algorithm; retain all original rules.
for i=[1 5]
    p=r.points{1,i}; a=p.setup;
    i_current=a.j_A_m2; RH_cathode=a.RH_cathode; RH_anode=a.RH_anode;
    Stoich_air=a.Stoich_air; Stoich_hyd=a.Stoich_hyd;
    P_inlet_air=a.P_inlet_air; P_inlet_hyd=a.P_inlet_hyd;
    for seed=[6 18]
        captured=evalc('[V,dg]=hzx_early_output_v_probe(a.T_K,struct(''lambda_seed'',seed));');
        r.restart_points{end+1}=struct('point_index',i,'lambda_seed',seed,'V',V,'diagnostics',dg,'legacy_console',captured);
        r.restart_rows=[r.restart_rows;table(string(old.targets.source_column(i)),seed,V,dg.state.lamda(2), ...
            dg.state.lamda(2)-p.diagnostics.state.lamda(2),dg.counter,dg.legacy_checks_passed,dg.forced_stop, ...
            'VariableNames',{'column','lambda_seed','V','lambda_m','delta_lambda_m','iterations','legacy_checks_passed','forced_stop'})];
    end
end
r.original_source_unchanged=strcmp(source,fileread(source_file)); assert(r.original_source_unchanged);
save(fullfile(outdir,'comparison.mat'),'r','-v7.3'); writetable(r.restart_rows,fullfile(outdir,'restart_checks.csv'));
copyfile([mfilename('fullpath') '.m'],snapshot); copyfile(fullfile(root,'calibration','hzx_early_probe_tail.txt'),snapshot);
report_hzx_early_output_v(outdir);
disp(r.rows); disp(r.restart_rows); fprintf('ARTIFACT_DIR=%s\n',outdir);
end

function out=replace_once(source,needle,value)
assert(isscalar(strfind(source,needle)),'Diagnostic insertion not unique: %s',needle);
out=strrep(source,needle,value);
end
