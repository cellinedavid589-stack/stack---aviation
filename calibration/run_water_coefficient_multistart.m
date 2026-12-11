function r=run_water_coefficient_multistart(original_mat)
%RUN_WATER_COEFFICIENT_MULTISTART Fixed-boundary water repair experiment.
% original_mat: v018 calibration.mat, contains exact saved SI boundaries.
% r: five cases x five initial guesses, traces and three-phase audits.
% Initial guesses: cold, original cold/alternate saved states, uniform
% lambda=3 and 16. All solve the current corrected Output_V equations.
% No fitting, change to physical parameters or state interpolation. Failures
% remain explicit. Writes MAT/CSV/JSON and source copies to a new folder.
root=fileparts(fileparts(mfilename('fullpath'))); addpath(root,fullfile(root,'pemfc_potential'));
if nargin<1
    original_mat=fullfile(root,'calibration_results','ansys_v018_20261210_091229_259','calibration.mat');
end
d=load(original_mat,'r'); old=d.r; d=load(fullfile(old.output_dir,'water_mesh_checks.mat'),'q'); alt=d.q;
stamp=char(datetime('now','TimeZone','Asia/Shanghai','Format','yyyyMMdd_HHmmss_SSS'));
outdir=fullfile(root,'calibration_results',['water_repair_' stamp]); mkdir(outdir);
source=fileread(fullfile(root,'Output_V.m'));
kernel=strrep(source,'function V=Output_V(T_mea,inlet,electrical_solver)', ...
    'function V=Output_V_balance_kernel(T_mea,inlet,electrical_solver,audit_request)');
insert=fileread(fullfile(root,'calibration','water_balance_insertion.txt'));
assert(count(string(kernel),'while ~che')==1);
kernel=strrep(kernel,'while ~che',[insert newline 'while ~che']);
restored=strrep(kernel,[insert newline 'while ~che'],'while ~che');
restored=strrep(restored,'function V=Output_V_balance_kernel(T_mea,inlet,electrical_solver,audit_request)', ...
    'function V=Output_V(T_mea,inlet,electrical_solver)');
assert(strcmp(restored,source),'Audit changed original formulas.');
fid=fopen(fullfile(outdir,'Output_V_balance_kernel.m'),'w','n','UTF-8'); assert(fid>=0);
fprintf(fid,'%s',kernel); fclose(fid);
copyfile(fullfile(root,'Output_V.m'),outdir);
copyfile(fullfile(root,'calibration','water_balance_insertion.txt'),outdir);
copyfile([mfilename('fullpath') '.m'],outdir);
addpath(outdir); cleanup=onCleanup(@() rmpath(outdir));
labels={'cold','old_cold','old_alternate','uniform_dry','uniform_wet'};
r=struct('output_dir',outdir,'original_mat',char(original_mat),'targets',old.targets, ...
    'labels',{labels},'points',{cell(5,5)},'rows',table(), ...
    'water_numerics',old.water_numerics,'field_numerics',old.field_numerics, ...
    'parameters',old.parameters,'settle',old.settle,'source_sha256',sha256(fullfile(root,'Output_V.m')));
watch=tic;
for i=1:5
    template=old.points{i}; in=template.input; p=struct('n',1,'A_act',old.targets.area_m2(i));
    for k=1:5
        cache=template.cache;
        switch k
            case 1, cache=[];
            case 3
                cache=alt.points{i}.cache;
            case {4,5}
                if k==4, lam=3; sat=.001; else, lam=16; sat=.1; end
                cache.lamda(:)=lam; cache.lamda_all(:)=lam;
                cache.s_a(:)=sat; cache.s_c(:)=sat;
                cache.C_vap(:,1:4)=in.air.p_water_Pa/(8.314*in.T_rep_K);
                cache.C_vap(:,5:8)=in.hyd.p_water_Pa/(8.314*in.T_rep_K);
                cache.Pl_all(:,1:4)=in.air.P_pre_abs_Pa;
                cache.Pl_all(:,5:8)=in.hyd.P_pre_abs_Pa;
                cache.T_all(:)=in.T_rep_K;
        end
        pt=solve_point(in,template.boundary,p,cache,r);
        pt.initialization=labels{k};
        if isfield(pt,'cache')
            inlet=struct('mode','unified_composition','air',in.air,'hyd',in.hyd); %#ok<NASGU> used by evalc
            request=struct('state',pt.cache,'counter',3501); %#ok<NASGU> used by evalc
            % The preceding real adapter call initialized the legacy globals.
            captured=evalc('pt.audit=Output_V_balance_kernel(in.T_rep_K,inlet,[],request);');
            pt.audit_message_count=count(string(captured),'act is small');
        end
        r.points{i,k}=pt; r.rows=[r.rows;point_row(old.targets(i,:),pt)];
        save(fullfile(outdir,'multistart.mat'),'r','-v7.3');
        writetable(r.rows,fullfile(outdir,'multistart.csv'));
        fprintf('%s %-13s: %s V=%.7f lambda_m=%.6f calls=%d time=%.1fs\n', ...
            old.targets.source_column(i),labels{k},pt.status,r.rows.V_V(end),r.rows.lambda_m(end),height(pt.trace),pt.elapsed_s);
    end
end
r.elapsed_s=toc(watch); r.source_unchanged=strcmp(r.source_sha256,sha256(fullfile(root,'Output_V.m')));
assert(r.source_unchanged);
spread=table();
for i=1:5
    z=r.rows(r.rows.source_column==old.targets.source_column(i),:); v=z(z.settled,:);
    if height(v)<2, dv=NaN; dl=NaN; else, dv=max(v.V_V)-min(v.V_V); dl=max(v.lambda_m)-min(v.lambda_m); end
    spread=[spread;table(old.targets.source_column(i),sum(z.settled),dv,dl, ...
        'VariableNames',{'source_column','settled_guesses','voltage_spread_V','membrane_lambda_spread'})]; %#ok<AGROW>
end
r.spread=spread; save(fullfile(outdir,'multistart.mat'),'r','-v7.3');
writetable(spread,fullfile(outdir,'initialization_spread.csv'));
summary=struct('output_dir',outdir,'settled',sum(r.rows.settled),'total',height(r.rows), ...
    'source_unchanged',r.source_unchanged,'elapsed_s',r.elapsed_s,'spread',table2struct(spread));
fid=fopen(fullfile(outdir,'summary.json'),'w','n','UTF-8'); assert(fid>=0);
fprintf(fid,'%s',jsonencode(summary,PrettyPrint=true)); fclose(fid);
fprintf('Completed: %s\n',outdir);
end

function pt=solve_point(in,b,p,cache,r) %#ok<INUSD> adapter arguments used by evalc
pt=struct('input',in,'boundary',b,'valid',false,'status','not_run','trace',table(), ...
    'error_id','','error_message',''); prev=[]; guesses=[]; watch=tic;
try
    for pass=0:r.settle.max_polish_calls
        captured=evalc('[legacy,cache,d,tm]=pemfc_stage1_legacy_performance(in,p,r.water_numerics,cache);');
        w=struct('lambda_a',cache.lamda(:,3),'lambda_c',cache.lamda(:,1), ...
            'lambda_m',cache.lamda(:,2),'s_a',cache.s_a(:,1:3),'s_c',cache.s_c(:,1:3));
        [e,guesses]=pemfc_potential_batch(b,w,1,r.parameters,r.field_numerics,guesses);
        state=[legacy.V_cell_V e.V_cell_V w.lambda_a w.lambda_m w.lambda_c w.s_a w.s_c];
        dv=Inf; dl=Inf; ds=Inf;
        if ~isempty(prev), de=abs(state-prev); dv=max(de(1:2)); dl=max(de(3:5)); ds=max(de(6:end)); end
        internal=d.valid && isequal([tm.last_sum_liquid_pressure,tm.last_sum_vapor, ...
            tm.last_sum_membrane_water,tm.last_sum_temperature],[8 8 4 6]);
        pt.trace=[pt.trace;table(pass,internal,tm.cache_reused,tm.iterations,dv,dl,ds, ...
            e.V_cell_V,w.lambda_m,count(string(captured),'act is small'), ...
            'VariableNames',{'pass','internal_valid','cache_reused','iterations','delta_V', ...
            'delta_lambda','delta_s','V_V','lambda_m','small_activity_messages'})];
        pt.cache=cache; pt.water=w; pt.electrical=e;
        if internal && pass>0 && dv<r.settle.voltage_tol_V && dl<r.settle.lambda_abs_tol && ds<r.settle.s_abs_tol
            pt.valid=true; pt.status='settled'; break;
        end
        prev=state;
    end
    if ~pt.valid, pt.status='not_settled'; end
catch err
    pt.status='failed'; pt.error_id=err.identifier; pt.error_message=err.message;
end
pt.elapsed_s=toc(watch);
end

function row=point_row(x,p)
row=table(x.source_column,string(p.initialization),x.j_saved_A_m2/1e4,x.voltage_V, ...
    p.valid,string(p.status),string(p.error_message), ...
    'VariableNames',{'source_column','initialization','j_A_cm2','CFD_V','settled','status','error'});
names={'V_V','lambda_a','lambda_m','lambda_c','lambda_CFD', ...
    'pressure_update_rel','vapor_update_rel','lambda_update_rel','layer_average_error', ...
    'dissolved_max_interface_residual','dissolved_balance','liquid_max_gradient_residual', ...
    'liquid_balance','vapor_max_gradient_residual','vapor_balance','total_balance', ...
    'dissolved_relative_to_generation','liquid_relative_to_generation','vapor_relative_to_generation', ...
    'total_relative_to_generation','min_vapor_node','balance_identity_error'};
for t=1:numel(names), row.(names{t})=NaN; end
row.lambda_CFD=x.lambda_mem_mean;
if isfield(p,'water')
    row.V_V=p.electrical.V_cell_V; row.lambda_a=p.water.lambda_a;
    row.lambda_m=p.water.lambda_m; row.lambda_c=p.water.lambda_c;
end
if isfield(p,'audit')
    a=p.audit;
    for name={'pressure_update_rel','vapor_update_rel','lambda_update_rel','layer_average_error','balance_identity_error'}
        row.(name{1})=a.(name{1});
    end
    row.dissolved_max_interface_residual=max(abs(a.dissolved_interface_residual_mol_m2_s));
    row.dissolved_balance=a.dissolved_balance_mol_m2_s;
    row.liquid_max_gradient_residual=max(abs(a.liquid_gradient_residual_mol_m2_s));
    row.liquid_balance=sum(a.liquid_balance_mol_m2_s);
    row.vapor_max_gradient_residual=max(abs(a.vapor_gradient_residual_mol_m2_s));
    row.vapor_balance=sum(a.vapor_balance_mol_m2_s);
    row.total_balance=a.total_balance_mol_m2_s;
    row.min_vapor_node=min(a.reconstructed_vapor_nodes_mol_m3);
    for name={'dissolved','liquid','vapor','total'}
        row.([name{1} '_relative_to_generation'])=row.([name{1} '_balance'])/a.generation_mol_m2_s;
    end
end
end

function v=sha256(path)
fid=fopen(path,'rb'); assert(fid>=0); bytes=fread(fid,Inf,'*uint8'); fclose(fid);
md=java.security.MessageDigest.getInstance('SHA-256'); md.update(bytes);
v=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
