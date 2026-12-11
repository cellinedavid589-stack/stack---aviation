function r=validate_hzx_water(out)
%VALIDATE_HZX_WATER Verify roots against untouched legacy local functions.
% out: absolute result directory from recompute_hzx_water. Adds source-based
% fixed-point checks and old voltage evaluated at converged water states.
% Legacy globals are restricted to this adapter and generated source copy.
global RH_cathode RH_anode i_current Stoich_hyd Stoich_air n P_inlet_air P_inlet_hyd A_act
d=load(fullfile(out,'recomputed.mat'),'r'); r=d.r;
sourcefile='E:/DeskTop/主要科研/tFNM/HZX_stack/Output_V.m'; source=fileread(sourcefile);
body=once(source,'function V=Output_V(T_mea)','function [V,audit]=hzx_frozen_probe(T_mea,state)');
hook=sprintf(['counter=3501; che=true;\n' ...
    'Pl_all=state.Pl_all; C_vap=state.C_vap; lamda_all=state.lamda_all;\n' ...
    'lamda=state.lamda; s_a=state.s_a; s_c=state.s_c;\n' ...
    'Sigma_m_all=(.5139*lamda-.326).*exp(1268*(1/303.15-1/T0));\n' ...
    '[Sigma_s,Sigma_m]=Conductivity_eff();\n' ...
    'V_eta_a=Get_eta_a(T0,Sigma_s(4),Sigma_m(:,3));\n' ...
    'V_eta_c=Get_eta_c(T0,Sigma_s(3),Sigma_m(:,1));\nwhile ~che']);
body=once(body,'while ~che',hook);
hook=sprintf(['svl=Get_S_vl();\n' ...
    'audit=struct(''pressure_abs_Pa'',max(abs(Get_Pl(counter,svl)-Pl_all)), ...\n' ...
    '    ''vapor_abs_mol_m3'',max(abs(Get_C_vap(counter,T0,svl)-C_vap)), ...\n' ...
    '    ''interface_lambda_abs'',max(abs(Get_lamda(counter,T0)-lamda_all)), ...\n' ...
    '    ''layer_lambda_abs'',max(abs(Get_lamda_layer(counter,T0)-lamda)));\n' ...
    'sc=[Get_s_cgdl(T0),Get_s_cmpl(T0),Get_s_ccl(T0),Get_s_ccl_pem(T0)];\n' ...
    'sa=[Get_s_agdl(T0),Get_s_ampl(T0),Get_s_acl(T0),Get_s_acl_pem(T0)];\n' ...
    'audit.saturation_abs=max(abs([sc-s_c,sa-s_a]));\n' ...
    'audit.S_vl=svl; audit.S_vm=[Get_S_vm(1,counter,T0),Get_S_vm(2,counter,T0)];\n' ...
    'audit.D=Water_Membrane_Diffusivity(counter,T0);\n' ...
    'audit.losses=[Get_V_thermo(T0),Ohmic_loss,V_eta_a,V_eta_c];\n' ...
    ' %%   fprintf(''Value of voltage is :']);
body=once(body,' %   fprintf(''Value of voltage is :',hook);
fid=fopen(fullfile(out,'hzx_frozen_probe.m'),'w','n','UTF-8'); fprintf(fid,'%s',body); fclose(fid);
addpath(out); guard=onCleanup(@() rmpath(out));
r.source_checks=table(); r.rows.old_electrical_V=NaN(height(r.rows),1);
for k=1:numel(r.points)
    pt=r.points{k}; if ~pt.diagnostics.valid, continue; end
    b=pt.boundary; T=b.T_K; tc=T-273.15;
    cs=101325*10^(1.4454e-7*tc^3-9.1837e-5*tc^2+.02953*tc-2.1794)/(8.314*T);
    n=1; A_act=pt.geometry.A_act_m2; i_current=b.j_A_m2;
    RH_cathode=b.C_in_c_mol_m3/cs; RH_anode=b.C_in_a_mol_m3/cs;
    Stoich_hyd=pt.input.hyd.stoich_cell; Stoich_air=pt.input.air.stoich_cell;
    P_inlet_air=b.P_c_Pa; P_inlet_hyd=b.P_a_Pa;
    captured=evalc('[V,a]=hzx_frozen_probe(T,pt.state);');
    r.points{k}.old_electrical_V=V; r.points{k}.source_check=a; r.points{k}.source_console=captured;
    r.rows.old_electrical_V(k)=V;
    if pt.variant=="legacy"
        delta=max(abs([a.S_vl-pt.diagnostics.audit.S_vl_mol_m3_s,a.S_vm-pt.diagnostics.audit.S_vm_mol_m3_s]));
        r.source_checks=[r.source_checks; table(k,a.pressure_abs_Pa,a.vapor_abs_mol_m3,a.interface_lambda_abs, ...
            a.layer_lambda_abs,a.saturation_abs,delta,'VariableNames',{'id','pressure_abs_Pa', ...
            'vapor_abs_mol_m3','interface_lambda_abs','layer_lambda_abs','saturation_abs','source_abs_mol_m3_s'})];
    end
end
r.path_evaluations=table();
if isfile(fullfile(out,'continuation.mat'))
    dc=load(fullfile(out,'continuation.mat'),'c'); c=dc.c;
    for k=1:numel(c.points)
        cp=c.points{k};
        if cp.branch~=2 || cp.direction~=1 || ~(cp.weight==0 || cp.weight==1), continue; end
        idx=cp.from_index; if cp.weight==1, idx=cp.to_index; end
        ids=find(r.rows.boundary_mode==cp.boundary_mode & r.rows.column==string(r.targets.source_column(idx)),1);
        pt=r.points{ids}; b=cp.boundary; T=b.T_K; tc=T-273.15;
        cs=101325*10^(1.4454e-7*tc^3-9.1837e-5*tc^2+.02953*tc-2.1794)/(8.314*T);
        n=1; A_act=pt.geometry.A_act_m2; i_current=b.j_A_m2;
        RH_cathode=b.C_in_c_mol_m3/cs; RH_anode=b.C_in_a_mol_m3/cs;
        Stoich_hyd=pt.input.hyd.stoich_cell; Stoich_air=pt.input.air.stoich_cell;
        P_inlet_air=b.P_c_Pa; P_inlet_hyd=b.P_a_Pa;
        captured=evalc('[V,a]=hzx_frozen_probe(T,cp.state);'); %#ok<NASGU>
        r.path_evaluations=[r.path_evaluations; table(k,cp.boundary_mode,string(r.targets.source_column(idx)), ...
            V,cp.state.lamda(3),cp.state.lamda(2),cp.state.lamda(1), ...
            cp.diagnostics.audit.dissolved_balance_mol_m2_s/cp.diagnostics.audit.generation_mol_m2_s, ...
            a.pressure_abs_Pa,a.vapor_abs_mol_m3,a.interface_lambda_abs, ...
            'VariableNames',{'path_id','boundary_mode','column','V','lambda_a','lambda_m','lambda_c', ...
            'dissolved_balance_over_generation','pressure_abs_Pa','vapor_abs_mol_m3','interface_lambda_abs'})];
    end
    writetable(r.path_evaluations,fullfile(out,'wet_path_source_checks.csv'));
end
r.source_unchanged=strcmp(source,fileread(sourcefile)); assert(r.source_unchanged);
save(fullfile(out,'validated.mat'),'r','-v7.3'); writetable(r.rows,fullfile(out,'multistart_with_voltage.csv'));
writetable(r.source_checks,fullfile(out,'original_source_checks.csv'));
copyfile([mfilename('fullpath') '.m'],fullfile(out,'source_used'));
disp(varfun(@max,r.source_checks));
end

function body=once(body,needle,replacement)
assert(isscalar(strfind(body,needle)),'Nonunique insertion: %s',needle);
body=strrep(body,needle,replacement);
end
