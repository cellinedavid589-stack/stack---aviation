function report = compare_pemfc_stage1_short_ramp_v1(old_mat,new_mat,output_dir)
%COMPARE_PEMFC_STAGE1_SHORT_RAMP_V1 Inspect all legacy state/history leaves.
% Inputs: old/new baseline.mat paths; output_dir for MAT/CSV/JSON report.
% No model solve and no numerical acceptance threshold. Exact equality and
% actual max absolute differences are recorded, including NaN/Inf patterns.
% Timing durations are labelled separately; iteration/cache/convergence
% fields within timing structs remain diagnostic comparisons. Profile
% handles are evaluated on the actual saved time grid, not compared by ID.
old = load(old_mat,'result'); new = load(new_mat,'result');
old = old.result; new = new.result;
if ~exist(output_dir,'dir'), mkdir(output_dir); end
rows = cell(0,7); grid = old.hist.t;
walk(old.hist,new.hist,'hist'); walk(old.state,new.state,'state');
leaves = cell2table(rows,'VariableNames',{'Path','Category','OldSize','NewSize', ...
    'Equal','MaxAbsDifference','Detail'});
writetable(leaves,fullfile(output_dir,'all_legacy_field_comparisons.csv'));
report = struct('old_mat',old_mat,'new_mat',new_mat, ...
    'old_solver_elapsed_s',old.runtime.solver_elapsed_s, ...
    'new_solver_elapsed_s',new.runtime.solver_elapsed_s, ...
    'time_points',numel(new.hist.t),'ccl_rows',numel(new.hist.t)*numel(new.hist.ccl.cell_ids), ...
    'leaf_count',height(leaves),'equal_leaves',sum(leaves.Equal), ...
    'non_timing_unequal_leaves',sum(~leaves.Equal & ~strcmp(leaves.Category,'timing_duration')), ...
    'new_completed',new.state.stage1.final.run.completed, ...
    'new_cumulative_diagnostics_valid',new.state.diagnostics.valid);
report.non_timing_differences = table2struct(leaves(~leaves.Equal & ~strcmp(leaves.Category,'timing_duration'),:));
save(fullfile(output_dir,'comparison.mat'),'report','leaves');
fid = fopen(fullfile(output_dir,'comparison.json'),'w','n','UTF-8');
fprintf(fid,'%s',jsonencode(report,PrettyPrint=true)); fclose(fid);
fprintf('Compared %d legacy leaves; %d non-duration differences.\n', ...
    report.leaf_count,report.non_timing_unequal_leaves);

    function walk(a,b,path)
        if isstruct(a) && isstruct(b) && isequal(size(a),size(b))
            names = fieldnames(a);
            for ii = 1:numel(a)
                for jj = 1:numel(names)
                    name = names{jj}; label = [path '.' name];
                    if numel(a)>1, label = sprintf('%s(%d).%s',path,ii,name); end
                    if isfield(b,name), walk(a(ii).(name),b(ii).(name),label);
                    else, add(a(ii).(name),[],label,false,NaN,'missing_field'); end
                end
            end
        elseif iscell(a) && iscell(b) && isequal(size(a),size(b))
            for ii = 1:numel(a), walk(a{ii},b{ii},sprintf('%s{%d}',path,ii)); end
        elseif isa(a,'function_handle') && isa(b,'function_handle')
            try
                av = arrayfun(a,grid); bv = arrayfun(b,grid);
                add(av,bv,path,isequaln(av,bv),max(abs(av(:)-bv(:))),'profile_on_time_grid');
            catch e
                add(a,b,path,false,NaN,['profile_evaluation_error:' e.identifier]);
            end
        elseif (isnumeric(a)||islogical(a)) && (isnumeric(b)||islogical(b))
            delta = NaN; detail = '';
            if isequal(size(a),size(b))
                finite = isfinite(a(:)) & isfinite(b(:));
                if any(finite), delta = full(max(abs(double(a(finite))-double(b(finite))))); end
                if isempty(a), delta = 0; end
                if ~isequal(isnan(a),isnan(b)) || ~isequal(isinf(a),isinf(b))
                    detail = 'nonfinite_pattern_differs';
                end
            else
                detail = 'size_mismatch';
            end
            add(a,b,path,isequaln(a,b),delta,detail);
        else
            add(a,b,path,isequaln(a,b),NaN,'text_or_other');
        end
    end

    function add(a,b,path,equal,delta,detail)
        category = 'state_or_diagnostic';
        if contains(path,'.timing')
            name = regexp(path,'[^.]+$','match','once');
            diagnostic = ~isempty(regexp(name, ...
                '^(iterations|mode|cache_reused|min_iter|max_iter|counter_offset|first_|last_sum_|s_interface_cache_)','once'));
            if ~diagnostic && ~contains(path,'diagnostics') && (isnumeric(a)||islogical(a))
                category = 'timing_duration';
            end
        end
        rows(end+1,:) = {path,category,mat2str(size(a)),mat2str(size(b)),equal,delta,detail};
    end
end
