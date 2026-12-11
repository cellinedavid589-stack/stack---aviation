function report=collect_ccl_openloop_results_v1(run_dir)
%COLLECT_CCL_OPENLOOP_RESULTS_V1 Read committed histories without a barrier.
% run_dir char experiment path. Returns/saves group progress, per-cell
% endpoint histories, SI layer arrays and same-cell four-case comparisons.
% Missing data remain NaN/zero coverage, never imputed as completed cells.
% Each collector writes a new aggregate directory; worker files are read-only.
openloop_setup(); manifest=openloop_manifest(run_dir);
parts=cell(28,1); groups=struct([]); layers=cell(4,1);
for c=1:4
    layer=struct('case_alias',manifest.cases(c).alias,'cell_ids',1:350, ...
        'mission_index',(0:manifest.n_missions).','layer_order','membrane_to_gas', ...
        'area_retention',nan(manifest.n_missions+1,350,10), ...
        'cPt_mol_m3',nan(manifest.n_missions+1,350,10));
    ready=isfile(fullfile(run_dir,'inputs',manifest.cases(c).alias,'input_manifest.mat'));
    if ready, [bundle,input_manifest]=openloop_load_input(run_dir,c,manifest); end
    for g=1:7
        task=(g-1)*4+c-1;
        row=struct('case_alias',manifest.cases(c).alias,'group_index',g,'task_id',task, ...
            'status','waiting_input','completed_missions',0,'target_missions',manifest.n_missions, ...
            'current_mission',NaN,'current_time_s',NaN,'n_cells',50);
        if ready
            [identity,folder]=openloop_shard_identity(run_dir,task,manifest,input_manifest);
            cp=openloop_read_checkpoint(folder,identity,bundle.life_parameters,bundle.initial_state);
            row.status='not_started';
            if ~isempty(cp)
                row.completed_missions=cp.completed_mission; row.status='partial';
                row.current_mission=cp.completed_mission;
                row.current_time_s=cp.endpoints(end).mission_time_s;
                if cp.completed_mission==manifest.n_missions, row.status='complete'; end
                parts{task+1}=openloop_endpoint_table(identity,cp.endpoints);
                for s=cp.endpoints
                    layer.area_retention(s.mission_index+1,s.cell_ids,:)=reshape(s.area_retention_layers,1,50,10);
                    layer.cPt_mol_m3(s.mission_index+1,s.cell_ids,:)=reshape(s.cPt_layers_mol_m3,1,50,10);
                end
            end
            path=fullfile(folder,'progress.mat');
            if isfile(path)
                data=load(path,'progress'); progress=data.progress;
                assert(isequaln(progress.identity,identity),'OpenLoop:ProgressIdentity','Wrong progress identity.');
                if row.completed_missions<manifest.n_missions && ...
                        progress.completed_mission>=row.completed_missions
                    row.status=progress.status;
                    row.current_mission=progress.snapshot.mission_index;
                    row.current_time_s=progress.snapshot.mission_time_s;
                end
            end
        end
        if isempty(groups), groups=row; else, groups(end+1)=row; end %#ok<AGROW>
    end
    layers{c}=layer;
end
present=~cellfun(@isempty,parts); history=table();
if any(present)
    history=vertcat(parts{present}); history=sortrows(history,{'case_alias','mission','cell_id'});
    keys=history(:,{'case_alias','mission','cell_id'});
    assert(height(unique(keys))==height(keys),'OpenLoop:Duplicate','Duplicate global cell/mission records.');
end
summary=struct([]); comparison=table((0:manifest.n_missions).','VariableNames',{'mission'});
comparison.n_common_cells=zeros(height(comparison),1);
for c=1:4
    comparison.([manifest.cases(c).alias,'_mean_ECSA'])=nan(height(comparison),1);
    comparison.([manifest.cases(c).alias,'_mean_Pt_mass_retention'])=nan(height(comparison),1);
end
for mission=0:manifest.n_missions
    per_case=cell(4,1); common=1:350;
    for c=1:4
        rows=table();
        if ~isempty(history)
            rows=history(history.case_alias==string(manifest.cases(c).alias)&history.mission==mission,:);
        end
        per_case{c}=rows; n=height(rows);
        if n==0, common=[]; else, common=intersect(common,rows.cell_id); end
        row=struct('case_alias',manifest.cases(c).alias,'mission',mission,'n_cells',n, ...
            'coverage_fraction',n/350,'full_stack',n==350,'mean_ECSA',NaN,'min_ECSA',NaN, ...
            'max_ECSA',NaN,'GSA_weighted_retention',NaN,'mean_Pt_mass_retention',NaN);
        if n>0
            row.mean_ECSA=mean(rows.ECSA_retention); row.min_ECSA=min(rows.ECSA_retention);
            row.max_ECSA=max(rows.ECSA_retention); row.GSA_weighted_retention=sum(rows.GSA)/sum(rows.GSA0);
            row.mean_Pt_mass_retention=mean(rows.Pt_mass_retention);
        end
        if isempty(summary), summary=row; else, summary(end+1)=row; end %#ok<AGROW>
    end
    comparison.n_common_cells(mission+1)=numel(common);
    if ~isempty(common)
        for c=1:4
            rows=per_case{c}; rows=rows(ismember(rows.cell_id,common),:);
            comparison.([manifest.cases(c).alias,'_mean_ECSA'])(mission+1)=mean(rows.ECSA_retention);
            comparison.([manifest.cases(c).alias,'_mean_Pt_mass_retention'])(mission+1)=mean(rows.Pt_mass_retention);
        end
    end
end
id=char(java.util.UUID.randomUUID());
out=fullfile(run_dir,'aggregate',['summary_',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS')),'_',id(1:8)]);
mkdir(out);
report=struct('schema_version','ccl_openloop_aggregate_v1','run_id',manifest.run_id, ...
    'mode',manifest.mode,'feedback_enabled',false,'created_utc',char(datetime('now','TimeZone','UTC')), ...
    'all_complete',all([groups.completed_missions]==manifest.n_missions), ...
    'group_status',struct2table(groups),'cell_history',history,'case_summary',struct2table(summary), ...
    'comparison',comparison,'layer_history',{layers},'output_dir',out);
openloop_atomic_save(fullfile(out,'aggregate.mat'),struct('report',report),'-v7.3');
writetable(report.group_status,fullfile(out,'group_status.csv'));
writetable(report.case_summary,fullfile(out,'case_summary.csv'));
writetable(report.comparison,fullfile(out,'matched_case_comparison.csv'));
if ~isempty(history), writetable(history,fullfile(out,'cell_mission_history.csv')); end
fprintf('OPENLOOP_AGGREGATE %s complete=%d\n',out,report.all_complete);
disp(report.group_status);
end
