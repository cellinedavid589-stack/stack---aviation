function r=run_water_flux_repair()
%RUN_WATER_FLUX_REPAIR Independent 5-boundary x 5-initial-state water check.
% Reuses saved SI boundaries; writes state/flux/electrical evidence and exact
% source copies. Compares explicit residuals with frozen original functions.
% No parameter fit or change to the supplied Ansys spreadsheet.
global n A_act i_current RH_cathode RH_anode Stoich_air Stoich_hyd
global P_inlet_air P_inlet_hyd P_in_c P_in_a ECSA_factor_cell
global Output_V_options Output_V_cache Output_V_timing Output_V_timing_verbose
root=fileparts(fileparts(mfilename('fullpath'))); addpath(root,fullfile(root,'pemfc_potential'));
previous=fullfile(root,'calibration_results','ansys_v018_20261210_091229_259');
d=load(fullfile(previous,'calibration.mat'),'r'); old=d.r;
d=load(fullfile(previous,'water_mesh_checks.mat'),'q'); alt=d.q;
stamp=char(datetime('now','TimeZone','Asia/Shanghai','Format','yyyyMMdd_HHmmss_SSS'));
outdir=fullfile(root,'calibration_results',['water_flux_repair_' stamp]); mkdir(outdir);
source=fileread(fullfile(root,'Output_V.m')); ins=fileread(fullfile(root,'calibration','water_balance_insertion.txt'));
oldheader='function V=Output_V(T_mea,inlet,electrical_solver)';
newheader='function V=Output_V_repaired_audit(T_mea,inlet,electrical_solver,audit_request)';
kernel=strrep(source,oldheader,newheader); assert(count(string(kernel),'while ~che')==1);
kernel=strrep(kernel,'while ~che',[ins newline 'while ~che']);
assert(strcmp(strrep(strrep(kernel,[ins newline 'while ~che'],'while ~che'),newheader,oldheader),source));
fid=fopen(fullfile(outdir,'Output_V_repaired_audit.m'),'w','n','UTF-8'); assert(fid>=0); fprintf(fid,'%s',kernel); fclose(fid);
files={'Output_V.m','Post_Output_V.m','pemfc_water_steady.m','pemfc_water_flux_residual.m', ...
    'calibration/run_water_flux_repair.m','calibration/water_balance_insertion.txt'};
for j=1:numel(files), copyfile(fullfile(root,files{j}),outdir); end
addpath(outdir); cleanup=onCleanup(@() rmpath(outdir));
labels={'cold','old_cold','old_alternate','uniform_dry','uniform_wet'};
r=struct('output_dir',outdir,'targets',old.targets,'parameters',old.parameters, ...
    'field_numerics',old.field_numerics,'labels',{labels},'points',{cell(5,5)},'rows',table());
watch=tic;
for i=1:5
    in=old.points{i}.input; eb=old.points{i}.boundary;
    n=1; A_act=old.targets.area_m2(i); i_current=in.j_A_m2;
    RH_cathode=in.air.RH_in; RH_anode=in.hyd.RH_in; Stoich_air=in.air.stoich_cell; Stoich_hyd=in.hyd.stoich_cell;
    P_inlet_air=in.air.P_pre_abs_Pa; P_inlet_hyd=in.hyd.P_pre_abs_Pa;
    P_in_c=P_inlet_air/101325; P_in_a=P_inlet_hyd/101325; ECSA_factor_cell=1;
    Output_V_options=old.water_numerics; Output_V_options.reuse_s_interface=false;
    Output_V_cache=[]; Output_V_timing=[]; Output_V_timing_verbose=false;
    inlet=struct('mode','unified_composition','air',in.air,'hyd',in.hyd);
    request=struct('state',old.points{i}.cache,'counter',3501);
    setup=Output_V_repaired_audit(in.T_rep_K,inlet,[],request);
    g=setup.geometry; m=setup.material;
    b=struct('T_K',in.T_rep_K,'j_A_m2',in.j_A_m2,'P_c_Pa',in.air.P_pre_abs_Pa, ...
        'P_a_Pa',in.hyd.P_pre_abs_Pa,'C_in_c_mol_m3',in.air.p_water_Pa/(m.R_J_mol_K*in.T_rep_K), ...
        'C_in_a_mol_m3',in.hyd.p_water_Pa/(m.R_J_mol_K*in.T_rep_K));
    for k=1:5
        initial=old.points{i}.cache;
        if k==1, initial=[]; end
        if k==3, initial=alt.points{i}.cache; end
        if k>=4
            if k==4, value=3; else, value=16; end
            initial.lamda_all(:)=value;
            initial.Pl_all=[repmat(b.P_c_Pa,1,4),repmat(b.P_a_Pa,1,4)];
            initial.C_vap=[repmat(b.C_in_c_mol_m3,1,4),repmat(b.C_in_a_mol_m3,1,4)];
        end
        pointwatch=tic; [state,dg]=pemfc_water_steady(b,g,m,struct(),initial);
        request.state=state; audit=Output_V_repaired_audit(b.T_K,inlet,[],request);
        fields={'liquid_gradient_residual_mol_m2_s','vapor_gradient_residual_mol_m2_s', ...
            'vapor_balance_mol_m2_s','dissolved_interface_residual_mol_m2_s','total_balance_mol_m2_s', ...
            'S_vl_mol_m3_s','S_vm_mol_m3_s'};
        cross=0;
        for j=1:numel(fields), cross=max(cross,max(abs(dg.audit.(fields{j})-audit.(fields{j})),[],'all')); end
        w=struct('lambda_a',state.lamda(3),'lambda_m',state.lamda(2),'lambda_c',state.lamda(1), ...
            's_a',state.s_a(1:3),'s_c',state.s_c(1:3));
        e=pemfc_potential_batch(eb,w,1,old.parameters,old.field_numerics,[]);
        pt=struct('state',state,'initial',initial,'boundary',b,'electrical_boundary',eb,'input',in, ...
            'geometry',g,'material',m,'diagnostics',dg,'legacy_audit',audit,'water',w,'electrical',e, ...
            'crosscheck_max_abs',cross,'elapsed_s',toc(pointwatch));
        r.points{i,k}=pt;
        a=dg.audit; gen=a.generation_mol_m2_s;
        row=table(old.targets.source_column(i),string(labels{k}),dg.valid,dg.scaled_residual_inf, ...
            e.V_cell_V,w.lambda_a,w.lambda_m,w.lambda_c,a.total_balance_mol_m2_s/gen, ...
            sum(a.liquid_balance_mol_m2_s)/gen,sum(a.vapor_balance_mol_m2_s)/gen, ...
            a.dissolved_balance_mol_m2_s/gen,cross,dg.optimizer_output.funcCount,pt.elapsed_s, ...
            'VariableNames',{'source_column','initialization','valid','residual_inf','V_V','lambda_a','lambda_m','lambda_c', ...
            'total_relative','liquid_relative','vapor_relative','dissolved_relative','legacy_crosscheck', ...
            'function_evaluations','elapsed_s'});
        r.rows=[r.rows;row]; save(fullfile(outdir,'flux_repair.mat'),'r','-v7.3');
        writetable(r.rows,fullfile(outdir,'flux_repair.csv'));
        fprintf('%s %-13s valid=%d res=%.3g V=%.8f lambda_m=%.8f total=%.3g cross=%.3g %.2fs\n', ...
            old.targets.source_column(i),labels{k},dg.valid,dg.scaled_residual_inf,e.V_cell_V,w.lambda_m, ...
            a.total_balance_mol_m2_s/gen,cross,pt.elapsed_s);
    end
end
r.elapsed_s=toc(watch); r.spread=table();
for i=1:5
    z=r.rows(r.rows.source_column==old.targets.source_column(i)&r.rows.valid,:);
    if height(z)<2, dv=NaN; dl=NaN; else, dv=range(z.V_V); dl=range(z.lambda_m); end
    r.spread=[r.spread;table(old.targets.source_column(i),height(z),dv,dl, ...
        'VariableNames',{'source_column','valid_guesses','voltage_spread_V','lambda_spread'})];
end
r.source_unchanged=strcmp(source,fileread(fullfile(root,'Output_V.m'))); assert(r.source_unchanged);
save(fullfile(outdir,'flux_repair.mat'),'r','-v7.3'); writetable(r.spread,fullfile(outdir,'spread.csv'));
fprintf('Complete: %d/%d roots in %.1fs. %s\n',sum(r.rows.valid),height(r.rows),r.elapsed_s,outdir);
end
