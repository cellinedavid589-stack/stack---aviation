function r=solve_water_flux_equations(original_mat)
%SOLVE_WATER_SAME_EQUATIONS Reduced solve of corrected water flux equations.
% original_mat: v018 calibration.mat supplying unchanged SI boundaries.
% r: five boundaries x five initial states, residuals, state and phase audit.
% Solves 16 flux residuals; saturation and layer lambda are eliminated.
% Uses the current source-index and generation repairs, without fitting.
% Bounds enforce positive vapor/water, original layer-water cap and s<1.
% Numerical success requires small raw scaled residual, not optimizer exit
% alone. This does not certify total conservation or global uniqueness.
global n A_act i_current RH_cathode RH_anode Stoich_air Stoich_hyd
global P_inlet_air P_inlet_hyd P_in_c P_in_a ECSA_factor_cell
global Output_V_options Output_V_cache Output_V_timing Output_V_timing_verbose
root=fileparts(fileparts(mfilename('fullpath'))); addpath(root,fullfile(root,'pemfc_potential'));
if nargin<1, original_mat=fullfile(root,'calibration_results','ansys_v018_20261210_091229_259','calibration.mat'); end
d=load(original_mat,'r'); old=d.r; d=load(fullfile(old.output_dir,'water_mesh_checks.mat'),'q'); alt=d.q;
stamp=char(datetime('now','TimeZone','Asia/Shanghai','Format','yyyyMMdd_HHmmss_SSS'));
outdir=fullfile(root,'calibration_results',['water_flux_solve_' stamp]); mkdir(outdir);
src=fileread(fullfile(root,'Output_V.m')); ins=fileread(fullfile(root,'calibration','water_balance_insertion.txt'));
kernel=strrep(src,'function V=Output_V(T_mea,inlet,electrical_solver)', ...
    'function V=Output_V_flux_kernel(T_mea,inlet,electrical_solver,audit_request)');
assert(count(string(kernel),'while ~che')==1);
kernel=strrep(kernel,'while ~che',[ins newline 'while ~che']);
restored=strrep(kernel,[ins newline 'while ~che'],'while ~che');
restored=strrep(restored,'function V=Output_V_flux_kernel(T_mea,inlet,electrical_solver,audit_request)', ...
    'function V=Output_V(T_mea,inlet,electrical_solver)');
assert(strcmp(restored,src),'Original water functions changed in diagnostic copy.');
fid=fopen(fullfile(outdir,'Output_V_flux_kernel.m'),'w','n','UTF-8'); assert(fid>=0); fprintf(fid,'%s',kernel); fclose(fid);
copyfile(fullfile(root,'Output_V.m'),outdir); copyfile([mfilename('fullpath') '.m'],outdir);
copyfile(fullfile(root,'calibration','water_balance_insertion.txt'),outdir);
addpath(outdir); cleanup=onCleanup(@() rmpath(outdir));
labels={'cold','old_cold','old_alternate','uniform_dry','uniform_wet'};
opts=optimoptions('lsqnonlin','Display','off','MaxFunctionEvaluations',15000, ...
    'MaxIterations',500,'FunctionTolerance',1e-14,'StepTolerance',1e-13, ...
    'OptimalityTolerance',1e-11,'FiniteDifferenceType','central');
r=struct('output_dir',outdir,'original_mat',char(original_mat),'labels',{labels}, ...
    'targets',old.targets,'parameters',old.parameters,'field_numerics',old.field_numerics, ...
    'options',opts,'numerical_residual_tol',1e-8,'points',{cell(5,5)},'rows',table());
watch=tic;
for i=1:5
    in=old.points{i}.input; b=old.points{i}.boundary;
    n=1; A_act=old.targets.area_m2(i); i_current=in.j_A_m2;
    RH_cathode=in.air.RH_in; RH_anode=in.hyd.RH_in; Stoich_air=in.air.stoich_cell; Stoich_hyd=in.hyd.stoich_cell;
    P_inlet_air=in.air.P_pre_abs_Pa; P_inlet_hyd=in.hyd.P_pre_abs_Pa;
    P_in_c=P_inlet_air/101325; P_in_a=P_inlet_hyd/101325; ECSA_factor_cell=1;
    Output_V_options=old.water_numerics; Output_V_options.reuse_s_interface=false; Output_V_cache=[]; Output_V_timing=[]; Output_V_timing_verbose=false;
    inlet=struct('mode','unified_composition','air',in.air,'hyd',in.hyd);
    scale=struct('P',1e4,'C',pemfc_stage1_saturation_pressure(in.T_rep_K)/(8.314*in.T_rep_K), ...
        'pbase',[repmat(in.air.P_pre_abs_Pa,1,4) repmat(in.hyd.P_pre_abs_Pa,1,4)]);
    lb=[(1-scale.pbase(2:7))/scale.P,ones(1,6)*1e-10,ones(1,4)*.1].';
    ub=[(1e7-scale.pbase(2:7))/scale.P,ones(1,6)*Inf,ones(1,4)*2.5].';
    for k=1:5
        st=old.points{i}.cache;
        if k==3, st=alt.points{i}.cache; end
        if k==1 || k>=4
            st.Pl_all=scale.pbase; st.T_all(:)=in.T_rep_K;
            if k==1
                st.lamda=[12 10 8]; st.lamda_all=[15 11 10 8]; st.s_a(:)=.001; st.s_c(:)=.1;
                st.C_vap(:)=scale.C;
            else
                if k==4, value=3; sat=.001; else, value=16; sat=.1; end
                st.lamda(:)=value; st.lamda_all(:)=value; st.s_a(:)=sat; st.s_c(:)=sat;
                st.C_vap(:,1:4)=in.air.p_water_Pa/(8.314*in.T_rep_K);
                st.C_vap(:,5:8)=in.hyd.p_water_Pa/(8.314*in.T_rep_K);
            end
        end
        st.C_vap([1 5])=[in.air.p_water_Pa in.hyd.p_water_Pa]/(8.314*in.T_rep_K);
        x0=pack(st,scale); pointwatch=tic;
        fun=@(x) residual(x,st,scale,in.T_rep_K,inlet);
        [x,~,res,flag,output]=lsqnonlin(fun,x0,lb,ub,opts);
        [~,audit,state]=residual(x,st,scale,in.T_rep_K,inlet);
        w=struct('lambda_a',state.lamda(3),'lambda_m',state.lamda(2),'lambda_c',state.lamda(1), ...
            's_a',state.s_a(1:3),'s_c',state.s_c(1:3));
        valid=flag>0 && norm(res,Inf)<r.numerical_residual_tol;
        e=pemfc_potential_batch(b,w,1,old.parameters,old.field_numerics,[]);
        pt=struct('valid',valid,'initialization',labels{k},'state',state,'water',w,'audit',audit, ...
            'input',in,'boundary',b,'electrical',e,'scaled_residual_inf',norm(res,Inf), ...
            'exitflag',flag,'optimizer_output',output,'elapsed_s',toc(pointwatch));
        r.points{i,k}=pt;
        row=table(old.targets.source_column(i),string(labels{k}),valid,norm(res,Inf),flag, ...
            output.iterations,output.funcCount,e.V_cell_V,w.lambda_a,w.lambda_m,w.lambda_c, ...
            audit.dissolved_balance_mol_m2_s/audit.generation_mol_m2_s, ...
            sum(audit.liquid_balance_mol_m2_s)/audit.generation_mol_m2_s, ...
            sum(audit.vapor_balance_mol_m2_s)/audit.generation_mol_m2_s, ...
            audit.total_balance_mol_m2_s/audit.generation_mol_m2_s,audit.balance_identity_error,pt.elapsed_s, ...
            'VariableNames',{'source_column','initialization','numerical_root','scaled_residual_inf','exitflag', ...
            'iterations','function_evaluations','V_V','lambda_a','lambda_m','lambda_c', ...
            'dissolved_relative_to_generation','liquid_relative_to_generation','vapor_relative_to_generation', ...
            'total_relative_to_generation','balance_identity_error','elapsed_s'});
        r.rows=[r.rows;row];
        save(fullfile(outdir,'joint_solve.mat'),'r','-v7.3'); writetable(r.rows,fullfile(outdir,'joint_solve.csv'));
        fprintf('%s %-13s root=%d res=%.3g V=%.7f lambda_m=%.7f evals=%d %.1fs\n', ...
            old.targets.source_column(i),labels{k},valid,norm(res,Inf),e.V_cell_V,w.lambda_m,output.funcCount,pt.elapsed_s);
    end
end
r.elapsed_s=toc(watch); r.source_unchanged=strcmp(src,fileread(fullfile(root,'Output_V.m'))); assert(r.source_unchanged);
spread=table();
for i=1:5
    z=r.rows(r.rows.source_column==old.targets.source_column(i) & r.rows.numerical_root,:);
    if isempty(z), dv=NaN; dl=NaN; else, dv=max(z.V_V)-min(z.V_V); dl=max(z.lambda_m)-min(z.lambda_m); end
    spread=[spread;table(old.targets.source_column(i),height(z),dv,dl, ...
        'VariableNames',{'source_column','roots','voltage_spread_V','membrane_lambda_spread'})]; %#ok<AGROW>
end
r.spread=spread; save(fullfile(outdir,'joint_solve.mat'),'r','-v7.3'); writetable(spread,fullfile(outdir,'initialization_spread.csv'));
summary=struct('output_dir',outdir,'numerical_roots',sum(r.rows.numerical_root),'total',height(r.rows), ...
    'source_unchanged',r.source_unchanged,'elapsed_s',r.elapsed_s,'spread',table2struct(spread));
fid=fopen(fullfile(outdir,'summary.json'),'w','n','UTF-8'); assert(fid>=0); fprintf(fid,'%s',jsonencode(summary,PrettyPrint=true)); fclose(fid);
fprintf('Joint solve completed: %s\n',outdir);
end

function x=pack(s,z)
x=[(s.Pl_all(2:7)-z.pbase(2:7))/z.P,s.C_vap([2 3 4 6 7 8])/z.C,s.lamda_all/10].';
end

function s=unpack(x,s,z)
x=x(:).'; s.Pl_all(2:7)=z.pbase(2:7)+z.P*x(1:6);
s.C_vap([2 3 4 6 7 8])=z.C*x(7:12); s.lamda_all=10*x(13:16);
s.lamda=.5*(s.lamda_all(1:3)+s.lamda_all(2:4));
end

function [res,a,state]=residual(x,base,scale,T,inlet)
state=unpack(x,base,scale); request=struct('state',state,'counter',3501);
a=Output_V_flux_kernel(T,inlet,[],request);
state.s_a=a.target.s_a; state.s_c=a.target.s_c;
request.state=state; a=Output_V_flux_kernel(T,inlet,[],request);
res=[a.liquid_gradient_residual_mol_m2_s, ...
    a.vapor_gradient_residual_mol_m2_s([1 2 4 5]),a.vapor_balance_mol_m2_s, ...
    a.dissolved_interface_residual_mol_m2_s].'/a.generation_mol_m2_s;
end
