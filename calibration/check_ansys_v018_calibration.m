function q=check_ansys_v018_calibration(result_mat)
%CHECK_ANSYS_V018_CALIBRATION Water-guess and field-mesh diagnostics.
% result_mat: calibration.mat from the independent v018 trial.
% q: saved diagnostic rows, traces and numerical checks. No core changes.
% Reuses the original target boundary/signature while replacing only initial
% guesses by the settled 0.750 V water state. Every target solves its own
% equations. Does not select a physical branch merely because it fits CFD.
% Writes diagnostic MAT/CSV/JSON/PNG alongside the original result.
root=fileparts(fileparts(mfilename('fullpath'))); addpath(root,fullfile(root,'pemfc_potential'));
d=load(result_mat,'r'); r=d.r; x=r.targets;
assert(r.sources_unchanged,'Source-changed baseline is not auditable.');
seed=find(x.source_column=="F"); assert(r.points{seed}.valid,'Missing settled seed.');
q=struct('source_mat',char(result_mat),'seed_column','F','seed_voltage_V',.75, ...
    'points',{cell(height(x),1)},'rows',table());
watch=tic;
for i=1:height(x)
    pt=r.points{i}; cache=pt.cache;
    for name={'s_a','s_c','Pl_all','C_vap','lamda','lamda_all','T_all'}
        cache.(name{1})=r.points{seed}.cache.(name{1});
    end
    p=struct('n',1,'A_act',x.area_m2(i),'model','legacy'); %#ok<NASGU> used by evalc
    trace=table(); previous=[]; settled=false; guesses=[];
    for pass=1:r.settle.max_polish_calls
        % Capture repetitive legacy prints locally; diagnostics and counts
        % remain recorded. The old physical kernel itself is unchanged.
        captured=evalc('[old,cache,diag,tm]=pemfc_stage1_legacy_performance(pt.input,p,r.water_numerics,cache);');
        w=struct('lambda_a',cache.lamda(:,3),'lambda_c',cache.lamda(:,1), ...
            'lambda_m',cache.lamda(:,2),'s_a',cache.s_a(:,1:3),'s_c',cache.s_c(:,1:3));
        [e,guesses]=pemfc_potential_batch(pt.boundary,w,1,r.parameters,r.field_numerics,guesses);
        now=[old.V_cell_V e.V_cell_V w.lambda_a w.lambda_m w.lambda_c w.s_a w.s_c];
        dv=Inf; dl=Inf; ds=Inf;
        if ~isempty(previous)
            delta=abs(now-previous); dv=max(delta(1:2)); dl=max(delta(3:5)); ds=max(delta(6:end));
        end
        checks=diag.valid && isequal([tm.last_sum_liquid_pressure,tm.last_sum_vapor, ...
            tm.last_sum_membrane_water,tm.last_sum_temperature],[8 8 4 6]);
        trace=[trace;table(pass,tm.cache_reused,checks,dv,dl,ds,e.V_cell_V,w.lambda_m, ...
            count(string(captured),"act is small"),'VariableNames',{'pass','cache_reused', ...
            'internal_checks','delta_V','delta_lambda','delta_s','V_baseline_V','lambda_m','small_activity_messages'})]; %#ok<AGROW>
        if checks && dv<r.settle.voltage_tol_V && dl<r.settle.lambda_abs_tol && ds<r.settle.s_abs_tol
            settled=true; break;
        end
        previous=now;
    end
    q.points{i}=struct('valid',settled,'trace',trace,'input',pt.input,'boundary',pt.boundary, ...
        'water',w,'cache',cache,'baseline',e);
    vc=NaN; vf=NaN; v40=NaN; delta_extra=NaN; extra_valid=false;
    if settled
        if isfinite(r.fits.anchor_factor)
            pfit=r.parameters; pfit.kinetics.i0_c_A_m2Pt=pfit.kinetics.i0_c_A_m2Pt*r.fits.anchor_factor;
            ef=pemfc_potential_batch(pt.boundary,w,1,pfit,r.field_numerics,[]); vf=ef.V_cell_V;
        end
        vc=e.V_cell_V;
        finer=r.field_numerics; finer.N_a=40; finer.N_c=80;
        fine=pemfc_potential_batch(pt.boundary,w,1,r.parameters,finer,[]); v40=fine.V_cell_V;
        extra_cache=cache;
        for extra_pass=1:5
            captured=evalc('[~,extra_cache,ed,et]=pemfc_stage1_legacy_performance(pt.input,p,r.water_numerics,extra_cache);'); %#ok<NASGU>
        end
        ew=struct('lambda_a',extra_cache.lamda(:,3),'lambda_c',extra_cache.lamda(:,1), ...
            'lambda_m',extra_cache.lamda(:,2),'s_a',extra_cache.s_a(:,1:3),'s_c',extra_cache.s_c(:,1:3));
        ee=pemfc_potential_batch(pt.boundary,ew,1,r.parameters,r.field_numerics,[]);
        delta_extra=ee.V_cell_V-vc;
        extra_valid=ed.valid && isequal([et.last_sum_liquid_pressure,et.last_sum_vapor, ...
            et.last_sum_membrane_water,et.last_sum_temperature],[8 8 4 6]);
    end
    row=table(x.source_column(i),x.voltage_V(i),x.j_saved_A_m2(i)/1e4,settled, ...
        r.rows.V_baseline_V(i),vc,vf,w.lambda_a,w.lambda_m,w.lambda_c, ...
        x.lambda_mem_mean(i),v40-vc,delta_extra,extra_valid,pass, ...
        'VariableNames',{'source_column','V_target_V','j_A_cm2','seeded_water_settled', ...
        'V_cold_baseline_V','V_seeded_baseline_V','V_seeded_anchor_V','lambda_a', ...
        'lambda_m','lambda_c','lambda_mem_CFD','mesh_delta_V','extra_water_delta_V', ...
        'extra_water_valid','polish_calls'});
    q.rows=[q.rows;row];
    save(fullfile(r.output_dir,'water_mesh_checks.mat'),'q','-v7.3');
    writetable(q.rows,fullfile(r.output_dir,'water_mesh_checks.csv'));
    fprintf('Seeded %s: settled=%d, baseline %.7f V, lambda_m %.6f (CFD %.2f)\n', ...
        x.source_column(i),settled,vc,w.lambda_m,x.lambda_mem_mean(i));
end
q.elapsed_s=toc(watch);
q.summary=struct('seed_column','F','settled',sum(q.rows.seeded_water_settled), ...
    'max_mesh_delta_V',max(abs(q.rows.mesh_delta_V),[],'omitnan'), ...
    'max_extra_water_delta_V',max(abs(q.rows.extra_water_delta_V),[],'omitnan'), ...
    'elapsed_s',q.elapsed_s);
save(fullfile(r.output_dir,'water_mesh_checks.mat'),'q','-v7.3');
fid=fopen(fullfile(r.output_dir,'water_mesh_checks.json'),'w','n','UTF-8'); assert(fid>=0);
fprintf(fid,'%s',jsonencode(q.summary,PrettyPrint=true)); fclose(fid);
copyfile([mfilename('fullpath') '.m'],fullfile(r.output_dir,'check_ansys_v018_calibration.m'));
f=figure('Visible','off','Color','w','Position',[40 40 1150 480]); tiledlayout(f,1,2,'TileSpacing','compact');
z=q.rows; z.lambda_m(~z.seeded_water_settled)=NaN;
nexttile; plot(z.j_A_cm2,[z.V_target_V z.V_cold_baseline_V z.V_seeded_baseline_V],'.-','LineWidth',1.3);
grid on; xlabel('Current density (A/cm^2)'); ylabel('Cell voltage (V)');
legend('CFD snapshots','Cold water start','Water guess from 0.750 V','Location','best');
nexttile; plot(z.j_A_cm2,[z.lambda_mem_CFD r.rows.lambda_m z.lambda_m],'.-','LineWidth',1.3);
grid on; xlabel('Current density (A/cm^2)'); ylabel('Membrane water content');
legend('CFD snapshots','Cold water start','Water guess from 0.750 V','Location','best');
sgtitle('Different water guesses | unsettled model points omitted | no physical branch selected');
exportgraphics(f,fullfile(r.output_dir,'water_initial_guess.png'),'Resolution',170); close(f);
end
