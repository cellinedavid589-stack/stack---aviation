function checks=continue_water_balance_checks(multistart_mat)
%CONTINUE_WATER_BALANCE_CHECKS Continue one settled state per case 20 times.
% Input multistart_mat from the coefficient-repair experiment. Outputs raw
% states and a table of changes/residuals; core and boundary stay unchanged.
% Separates finite iteration error from persistent three-phase bookkeeping.
root=fileparts(fileparts(mfilename('fullpath'))); addpath(root,fullfile(root,'pemfc_potential'));
d=load(multistart_mat,'r'); r=d.r; addpath(r.output_dir);
cleanup=onCleanup(@() rmpath(r.output_dir));
checks=struct('source',char(multistart_mat),'extra_calls',20,'rows',table(),'points',{cell(5,1)});
for i=1:5
    k=find(cellfun(@(p) p.valid,r.points(i,:)),1);
    if isempty(k), continue; end
    pt=r.points{i,k}; in=pt.input; cache=pt.cache;
    p=struct('n',1,'A_act',r.targets.area_m2(i)); %#ok<NASGU> used by evalc
    for pass=1:checks.extra_calls
        captured=evalc('[~,cache,diag,tm]=pemfc_stage1_legacy_performance(in,p,r.water_numerics,cache);'); %#ok<NASGU>
    end
    w=struct('lambda_a',cache.lamda(:,3),'lambda_m',cache.lamda(:,2),'lambda_c',cache.lamda(:,1), ...
        's_a',cache.s_a(:,1:3),'s_c',cache.s_c(:,1:3));
    e=pemfc_potential_batch(pt.boundary,w,1,r.parameters,r.field_numerics,[]);
    inlet=struct('mode','unified_composition','air',in.air,'hyd',in.hyd);
    audit=Output_V_balance_kernel(in.T_rep_K,inlet,[],struct('state',cache,'counter',3501));
    internal=diag.valid && isequal([tm.last_sum_liquid_pressure,tm.last_sum_vapor, ...
        tm.last_sum_membrane_water,tm.last_sum_temperature],[8 8 4 6]);
    checks.points{i}=struct('cache',cache,'water',w,'electrical',e,'audit',audit);
    row=table(r.targets.source_column(i),string(r.labels{k}),internal,e.V_cell_V, ...
        e.V_cell_V-pt.electrical.V_cell_V,w.lambda_m,w.lambda_m-pt.water.lambda_m, ...
        audit.dissolved_balance_mol_m2_s/audit.generation_mol_m2_s, ...
        sum(audit.vapor_balance_mol_m2_s)/audit.generation_mol_m2_s, ...
        sum(audit.liquid_balance_mol_m2_s)/audit.generation_mol_m2_s, ...
        audit.total_balance_mol_m2_s/audit.generation_mol_m2_s, ...
        'VariableNames',{'source_column','seed','internal_checks','V_V','delta_V','lambda_m','delta_lambda_m', ...
        'dissolved_relative','vapor_relative','liquid_relative','total_relative'});
    checks.rows=[checks.rows;row];
    fprintf('Extra %s: dV=%.5g mV; dissolved %.5g%%; total %.5g%%\n', ...
        r.targets.source_column(i),1000*row.delta_V,100*row.dissolved_relative,100*row.total_relative);
end
save(fullfile(r.output_dir,'extra_water_checks.mat'),'checks');
writetable(checks.rows,fullfile(r.output_dir,'extra_water_checks.csv'));
copyfile([mfilename('fullpath') '.m'],r.output_dir);
end
