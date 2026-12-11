function save_thermal_reduction_stage4(b,figs,output_dir)
%SAVE_THERMAL_REDUCTION_STAGE4 外围保存MAT、CSV、JSON及PNG/可编辑FIG。
% b为完整bundle，figs为figure句柄数组，output_dir字符目录。
% 不推进温度状态，不在保存时重新计算算例；IO失败直接抛错。
if ~exist(output_dir,'dir'), mkdir(output_dir); end
save(fullfile(output_dir,'thermal_reduction_results.mat'),'b','-v7.3');
names = fieldnames(b.verification);
summary=struct('matlab_version',b.matlab_version,'computed_at',b.computed_at, ...
    'setup_s',b.setup_s,'modal_setup_s',b.modal_setup_s);
for k=1:numel(names)
    x=b.verification.(names{k});
    if istable(x)
        writetable(x,fullfile(output_dir,[names{k} '.csv']));
    elseif isstruct(x)
        summary.(names{k})=x;
    end
end
for j=1:size(b.pairs,1)
    for k=1:size(b.pairs,2)
        r=b.pairs{j,k};
        h=table(r.t_s,r.Q_input_W,r.T_internal_mean_K,r.T_CCL_mean_K, ...
            r.T_plate_K(:,1),r.T_plate_K(:,2),r.Q_to_plate_W(:,1),r.Q_to_plate_W(:,2), ...
            r.Q_cool_W(:,1),r.Q_cool_W(:,2),r.T_cool_in_K(:,1),r.T_cool_in_K(:,2), ...
            r.T_cool_out_K(:,1),r.T_cool_out_K(:,2),r.E_input_J,r.E_cool_J, ...
            r.delta_E_solid_J,r.energy_residual_J,r.input_integral_error_J, ...
            'VariableNames',{'t_s','Q_input_W','Tmean_K','TCCL_K','TplateL_K','TplateR_K', ...
            'QL_W','QR_W','QcoolL_W','QcoolR_W','TinL_K','TinR_K','ToutL_K','ToutR_K', ...
            'Einput_J','Ecool_J','Storage_J','Residual_J','Input_integral_error_J'});
        writetable(h,fullfile(output_dir,[r.name '_' r.kind '.csv']));
    end
end
fid=fopen(fullfile(output_dir,'summary.json'),'w','n','UTF-8');
if fid<0, error('Thermal4:Write','Cannot open summary.json.'); end
guard=onCleanup(@() fclose(fid));
fprintf(fid,'%s',jsonencode(summary,PrettyPrint=true));
clear guard
for j=1:numel(figs)
    name=get(figs(j),'Tag');
    exportgraphics(figs(j),fullfile(output_dir,[name '.png']),'Resolution',180);
    savefig(figs(j),fullfile(output_dir,[name '.fig']));
end
end
