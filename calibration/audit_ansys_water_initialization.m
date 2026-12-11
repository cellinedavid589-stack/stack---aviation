function audit=audit_ansys_water_initialization(result_mat)
%AUDIT_ANSYS_WATER_INITIALIZATION Replay frozen water equations for diagnosis.
% result_mat: absolute/project-relative v018 calibration.mat path.
% audit: raw update residuals, dissolved-water source balance and voltage
% decomposition for cold and alternate guesses. Uses SI values throughout.
% Generates a byte-preserving copy of Output_V with only a renamed entry and
% a read-only diagnostic return inserted before its iterative loop. The
% original local functions/formulas remain unchanged. No core edits.
% Saves the generated kernel, source hashes, MAT, CSV and JSON in a new
% directory beside the calibration results. Does not accept a water branch.
global n A_act i_current RH_cathode RH_anode Stoich_air Stoich_hyd
global P_inlet_air P_inlet_hyd P_in_c P_in_a ECSA_factor_cell
global Output_V_options Output_V_cache Output_V_timing Output_V_timing_verbose
root=fileparts(fileparts(mfilename('fullpath'))); addpath(root,fullfile(root,'pemfc_potential'));
d=load(result_mat,'r'); r=d.r;
d=load(fullfile(r.output_dir,'water_mesh_checks.mat'),'q'); q=d.q;
stamp=char(datetime('now','TimeZone','Asia/Shanghai','Format','yyyyMMdd_HHmmss_SSS'));
outdir=fullfile(r.output_dir,['water_equation_audit_' stamp]); mkdir(outdir);
source=fileread(fullfile(root,'Output_V.m'));
kernel=strrep(source,'function V=Output_V(T_mea,inlet,electrical_solver)', ...
    'function V=Output_V_audit_kernel(T_mea,inlet,electrical_solver,audit_request)');
assert(~strcmp(kernel,source),'Entry signature not found.');
insert=fileread(fullfile(root,'calibration','water_audit_insertion.txt'));
assert(count(string(kernel),'while ~che')==1,'Expected one top-level iteration loop.');
kernel=strrep(kernel,'while ~che',[insert newline 'while ~che']);
fid=fopen(fullfile(outdir,'Output_V_audit_kernel.m'),'w','n','UTF-8'); assert(fid>=0);
fprintf(fid,'%s',kernel); fclose(fid);
copyfile(fullfile(root,'calibration','water_audit_insertion.txt'),outdir);
copyfile([mfilename('fullpath') '.m'],outdir);
addpath(outdir); cleanup=onCleanup(@() rmpath(outdir));
audit=struct('output_dir',outdir,'source_mat',char(result_mat), ...
    'original_source_SHA256',sha256(fullfile(root,'Output_V.m')), ...
    'insertion_SHA256',sha256(fullfile(root,'calibration','water_audit_insertion.txt')), ...
    'rows',table(),'details',{cell(5,2)});
for family=1:2
    if family==1, pts=r.points; label='cold'; else, pts=q.points; label='alternate_guess'; end
    for i=1:numel(pts)
        pt=pts{i}; in=pt.input;
        % Existing legacy globals are initialized exactly as its adapter;
        % this diagnostic is an outer experiment, not a new core interface.
        n=1; A_act=r.targets.area_m2(i); i_current=in.j_A_m2;
        RH_cathode=in.air.RH_in; RH_anode=in.hyd.RH_in;
        Stoich_air=in.air.stoich_cell; Stoich_hyd=in.hyd.stoich_cell;
        P_inlet_air=in.air.P_pre_abs_Pa; P_inlet_hyd=in.hyd.P_pre_abs_Pa;
        P_in_c=P_inlet_air/101325; P_in_a=P_inlet_hyd/101325;
        ECSA_factor_cell=1; Output_V_options=r.water_numerics;
        Output_V_cache=[]; Output_V_timing=[]; Output_V_timing_verbose=false;
        inlet=struct('mode','unified_composition','air',in.air,'hyd',in.hyd);
        request=struct('state',pt.cache,'counter',3501);
        z=Output_V_audit_kernel(in.T_rep_K,inlet,[],request);
        audit.details{i,family}=z;
        kappa=(.5139*pt.water.lambda_m-.326)*exp(1268*(1/303.15-1/in.T_rep_K));
        Rmem=r.parameters.geometry.L_mem_m/kappa;
        row=table(string(label),r.targets.source_column(i),r.targets.j_saved_A_m2(i)/1e4, ...
            pt.valid,pt.baseline.V_cell_V,pt.water.lambda_m,kappa,Rmem, ...
            in.j_A_m2*Rmem,z.update_pressure_rel,z.update_vapor_rel,z.update_interface_lambda_rel, ...
            z.update_layer_lambda_rel,z.update_saturation_abs, ...
            z.S_vm_c_mol_m3_s,z.S_vm_a_mol_m3_s,z.source_sum_mol_m2_s, ...
            z.generation_mol_m2_s,z.source_sum_mol_m2_s/z.generation_mol_m2_s, ...
            z.interface_c_flux_residual_mol_m2_s,z.interface_c_impl_residual_mol_m2_s, ...
            z.diffusion_c_m2_s,z.diffusion_m_m2_s, ...
            'VariableNames',{'initialization','source_column','j_A_cm2','previously_settled', ...
            'V_baseline_V','lambda_mem','kappa_mem_S_m','R_mem_ohm_m2','membrane_drop_V', ...
            'pressure_update_rel','vapor_update_rel','interface_lambda_update_rel', ...
            'layer_lambda_update_rel','saturation_update_abs','S_vm_c_mol_m3_s','S_vm_a_mol_m3_s', ...
            'dissolved_source_sum_mol_m2_s','water_generation_mol_m2_s','source_sum_over_generation', ...
            'interface_c_flux_residual_mol_m2_s','interface_c_impl_residual_mol_m2_s', ...
            'D_c_m2_s','D_m_m2_s'});
        audit.rows=[audit.rows;row];
    end
end
audit.original_source_unchanged=strcmp(audit.original_source_SHA256,sha256(fullfile(root,'Output_V.m')));
assert(audit.original_source_unchanged);
writetable(audit.rows,fullfile(outdir,'equation_audit.csv'));
save(fullfile(outdir,'equation_audit.mat'),'audit');
summary=rmfield(audit,{'rows','details'}); summary.rows=table2struct(audit.rows);
fid=fopen(fullfile(outdir,'equation_audit.json'),'w','n','UTF-8'); assert(fid>=0);
fprintf(fid,'%s',jsonencode(summary,PrettyPrint=true)); fclose(fid);
fprintf('Water equation audit: %s\n',outdir);
end

function value=sha256(path)
fid=fopen(path,'rb'); assert(fid>=0); bytes=fread(fid,Inf,'*uint8'); fclose(fid);
md=java.security.MessageDigest.getInstance('SHA-256'); md.update(bytes);
value=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
