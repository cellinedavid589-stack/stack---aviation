function exports = export_shared_mean3(result)
%EXPORT_SHARED_MEAN3 Peripheral full-cell/board CSVs and five figure groups.
% result: completed independent run; all calculations use accepted thermal
% observations. Units in column names. Initial unapplied source/rates NaN;
% initial cumulative energies zero. No solver calls or state changes.
h=result.hist; p=result.params.thermal; out=result.output_dir;
t=h.t(:); nt=numel(t); n=p.n; nb=n+1;
cell_fields={'T_M_K','T_CCL_reconstructed_K','Q_source_W','Q_corrected_W', ...
    'Q_correction_difference_W','Q_left_W','Q_right_W','storage_M_W', ...
    'E_source_J','E_left_J','E_right_J','delta_E_M_J','residual_M_J', ...
    'rate_residual_M_W','interval_source_J','interval_left_J','interval_right_J','interval_residual_M_J'};
board_fields={'T_B_K','m_dot_kg_s','G_W_K','Q_board_from_left_W','Q_board_from_right_W', ...
    'Q_cool_W','T_out_K','storage_B_W','E_board_from_left_J','E_board_from_right_J', ...
    'E_cool_J','delta_E_B_J','residual_B_J','rate_residual_B_W','enthalpy_residual_W', ...
    'interval_cool_J','interval_residual_B_J','integral_T_out_K_s','interval_enthalpy_residual_J'};
cells=table(repelem(t,n),repmat((1:n)',nt,1),'VariableNames',{'t_s','cell_id'});
boards=table(repelem(t,nb),repmat((0:n)',nt,1),'VariableNames',{'t_s','board_id'});
data=struct();
for k=1:numel(cell_fields)
    f=cell_fields{k}; data.(f)=collect(h,f,n); cells.(f)=long(data.(f));
end
cells.V_predict_V=long(h.stage1.V_predict_V); cells.V_corrected_V=long(h.V);
cells.V_heat_input_V=cells.V_predict_V;
cells.V_performance_V=cells.V_corrected_V;
cells.Q_applied_W=cells.Q_source_W;
cells.Q_from_performance_W=cells.Q_corrected_W;
cells.Q_gap_W=cells.Q_correction_difference_W;
cells.T_CCL_performance_K=long(h.ccl.T_ccl_K);
for k=1:numel(board_fields)
    f=board_fields{k}; data.(f)=collect(h,f,nb); boards.(f)=long(data.(f));
end
assert(isequal(size(data.T_M_K),[61 350]) && isequal(size(data.T_B_K),[61 351]));
assert(isequal(data.T_M_K,h.T_mea),'Performance feedback differs from internal state.');
en=table(t,sum(data.E_source_J,2),sum(data.E_cool_J,2), ...
    sum(data.delta_E_M_J,2)+sum(data.delta_E_B_J,2), ...
    collect(h,'residual_stack_J',1),max(abs(data.residual_M_J),[],2), ...
    max(abs(data.residual_B_J),[],2),collect(h,'interval_residual_stack_J',1), ...
    'VariableNames',{'t_s','E_source_J','E_cool_J','delta_E_solid_J', ...
    'residual_stack_J','max_internal_residual_J','max_board_residual_J','interval_residual_stack_J'});
en.Q_source_W=sum(data.Q_source_W,2); en.Q_corrected_W=sum(data.Q_corrected_W,2);
en.Q_correction_difference_W=sum(data.Q_correction_difference_W,2);
en.Q_cool_W=sum(data.Q_cool_W,2);
en.source_converged=collect(h,'source_converged',1);
en.source_hard_valid=collect(h,'source_hard_valid',1);
en.corrector_converged=collect(h,'corrector_converged',1);
en.thermal_cache_hit=collect(h,'propagator_cache_hit',1);
en.T_in_K=zeros(nt,1); en.cp_J_kgK=zeros(nt,1); en.rho_kg_m3=zeros(nt,1);
en.k_W_mK=zeros(nt,1); en.mu_Pa_s=zeros(nt,1);
for k=1:nt
    b=h.shared_mean3{k}.coolant_boundary;
    en.T_in_K(k)=b.T_in_K; en.cp_J_kgK(k)=b.cp_J_kgK;
    en.rho_kg_m3(k)=b.rho_kg_m3; en.k_W_mK(k)=b.k_W_mK; en.mu_Pa_s(k)=b.mu_Pa_s;
end
if isfield(result.config,'Q_two_stack_shared_L_min')
    en.two_stack_shared_L_min=repmat(result.config.Q_two_stack_shared_L_min,nt,1);
else
    en.network_inlet_L_min=repmat(result.config.Q_network_inlet_L_min,nt,1);
end
en.current_stack_nominal_L_min=repmat(result.config.Q_current_stack_nominal_L_min,nt,1);
en.current_stack_from_branches_L_min=sum(data.m_dot_kg_s,2)./en.rho_kg_m3*60000;
en.source_status=strings(nt,1);
for k=1:nt, en.source_status(k)=string(h.shared_mean3{k}.source_status); end
writetable(cells,fullfile(out,'thermal_all_cells.csv'));
writetable(boards,fullfile(out,'thermal_all_boards.csv'));
writetable(en,fullfile(out,'thermal_energy_and_diagnostics.csv'));

last=h.shared_mean3{end};
s.n_temperature_states=p.n_state;
s.C_M_J_K=p.C_M_J_K; s.C_B_J_K=p.C_B_J_K; s.C_stack_J_K=sum(p.C_J_K);
s.C_attributed_cells_J_K=sum(p.cell_attributed_C_J_K);
s.final_internal_range_K=[min(last.T_M_K) max(last.T_M_K)];
s.final_board_range_K=[min(last.T_B_K) max(last.T_B_K)];
s.final_mean_internal_K=mean(last.T_M_K); s.final_mean_board_K=mean(last.T_B_K);
s.final_max_abs_dT_dt_K_s=max(abs(last.dT_dt_K_s));
s.final_mean_internal_dT_dt_K_s=mean(last.dT_dt_K_s(2:2:end));
s.final_heat_minus_cooling_W=en.Q_source_W(end)-en.Q_cool_W(end);
s.final_source_J=en.E_source_J(end); s.final_cooling_J=en.E_cool_J(end);
s.final_storage_J=en.delta_E_solid_J(end);
s.max_stack_energy_residual_J=max(abs(en.residual_stack_J));
s.max_local_energy_residual_J=max(abs([data.residual_M_J(:);data.residual_B_J(:)]));
s.max_interval_energy_residual_J=max(abs(en.interval_residual_stack_J(2:end)));
s.max_local_rate_residual_W=max(abs([reshape(data.rate_residual_M_W(2:end,:),[],1); ...
    reshape(data.rate_residual_B_W(2:end,:),[],1)]));
s.max_branch_enthalpy_residual_W=max(abs(data.enthalpy_residual_W),[],'all');
s.max_branch_integrated_enthalpy_residual_J=max(abs(data.interval_enthalpy_residual_J(2:end,:)),[],'all');
s.final_current_stack_L_min=en.current_stack_from_branches_L_min(end);
s.thermal_cache_hits=sum(en.thermal_cache_hit(2:end)==1);
s.thermal_cache_builds=sum(en.thermal_cache_hit(2:end)==0);
s.accepted_step_thermal_cache_hits=s.thermal_cache_hits;
s.accepted_step_thermal_cache_builds=s.thermal_cache_builds;
s.thermal_calls=numel(t)-1;
if isfield(h,'coupling') && any(cellfun(@(c) ~isempty(c.iterations),h.coupling))
    trials=vertcat(h.coupling{2:end});
    iterations=vertcat(trials.iterations);
    s.thermal_calls=numel(iterations);
    s.thermal_cache_hits=sum(cellfun(@(a) a.thermal_cache_hit,iterations));
    s.thermal_cache_builds=s.thermal_calls-s.thermal_cache_hits;
end
s.unconverged_predictor_steps=sum(en.source_converged(2:end)==0);
if all(en.source_status(2:end)=="outer_voltage_guess")
    s.unconverged_predictor_steps=NaN; % No predictor solves in this mode.
end
s.max_per_cell_source_correction_W=max(abs(data.Q_correction_difference_W(2:end,:)),[],'all');
s.max_stack_source_correction_W=max(abs(en.Q_correction_difference_W(2:end)));
s.correction_counterfactual_integral_J=sum(en.Q_correction_difference_W(2:end))*result.config.dt_s;
s.minimum_endpoint_interface_W=min([reshape(data.Q_left_W(2:end,:),[],1);reshape(data.Q_right_W(2:end,:),[],1)]);
s.minimum_endpoint_cooling_W=min(data.Q_cool_W,[],'all');
s.source_formula=result.config.thermal_source;
s.energy_basis='Actual applied heat; independent flux integrals and C*dT storage';
s.final_state_note='Rates reported without a new steady-state acceptance threshold';
paths=plots(result,data,en);
fid=fopen(fullfile(out,'thermal_summary.json'),'w','n','UTF-8'); assert(fid>=0);
clean=onCleanup(@() fclose(fid)); fprintf(fid,'%s\n',jsonencode(s,PrettyPrint=true));
exports=struct('summary',s,'energy_table',en,'paths',{paths});
fprintf('Thermal energy: source %.9g J, cooling %.9g J, storage %.9g J; max residual %.9g J\n', ...
    s.final_source_J,s.final_cooling_J,s.final_storage_J,s.max_stack_energy_residual_J);
end

function a=collect(h,f,n)
a=nan(numel(h.t),n);
for k=1:numel(h.t)
    if isfield(h.shared_mean3{k},f), a(k,:)=h.shared_mean3{k}.(f)(:)'; end
end
end
function a=long(a)
a=reshape(a.',[],1);
end

function paths=plots(r,d,e)
out=r.output_dir; t=r.hist.t(:); n=r.params.thermal.n; ids=[1 175 n];
paths=cell(5,1);
f=newfig(); tiledlayout(f,3,1,'TileSpacing','compact');
nexttile; plot(t,r.j_A_m2/1e4,'k','LineWidth',1.4); ylabel('j (A/cm^2)'); grid on;
nexttile; stats(t,r.hist.V); ylabel('Cell voltage (V)');
nexttile; stats(t,d.T_M_K); ylabel('Internal T_M (K)'); xlabel('Time (s)');
sgtitle('Specified 60 s ramp | performance uses internal T_M');
paths{1}=savefigpng(f,out,'10_load_voltage_internal.png');
f=newfig(); tiledlayout(f,2,2,'TileSpacing','compact');
nexttile; stats(t,d.T_B_K); ylabel('Board temperature (K)'); xlabel('Time (s)'); title('351 physical boards');
for i=ids
    nexttile; plot(t,[d.T_B_K(:,i) d.T_M_K(:,i) d.T_B_K(:,i+1)],'LineWidth',1.2);
    legend(sprintf('B%d',i-1),sprintf('M%d',i),sprintf('B%d',i),'Location','best');
    ylabel('Temperature (K)'); xlabel('Time (s)'); title(sprintf('Cell %d and adjacent boards',i)); grid on;
end
sgtitle('Shared-board response | uniform 353.15 K is specified, not equilibrated');
paths{2}=savefigpng(f,out,'11_boards_and_neighbors.png');
f=newfig(); tiledlayout(f,3,1,'TileSpacing','compact'); bi=0:n; sel=[1 11 41 61];
nexttile; plot(bi,d.m_dot_kg_s(end,:),'LineWidth',1.2); ylabel('Branch flow (kg/s)'); grid on;
title(sprintf('Modeled stack coolant: %.6f L/min',e.current_stack_from_branches_L_min(end)));
nexttile; plot(bi,d.Q_cool_W(sel,:)','LineWidth',1.1); ylabel('Cooling heat (W)'); grid on;
legend('0 s','10 s','40 s','60 s','Location','best');
nexttile; plot(bi,d.T_out_K(sel,:)','LineWidth',1.1); ylabel('Outlet T (K)'); xlabel('Physical board / branch ID'); grid on;
sgtitle('Parallel coolant branches | common inlet 348.15 K');
paths{3}=savefigpng(f,out,'12_coolant_distributions.png');
f=newfig(); tiledlayout(f,2,2,'TileSpacing','compact');
nexttile; plot(t,[e.E_source_J e.E_cool_J e.delta_E_solid_J]/1e6,'LineWidth',1.3);
legend('Applied heat','Coolant heat','Solid storage','Location','best'); ylabel('Cumulative energy (MJ)'); xlabel('Time (s)'); grid on;
nexttile; plot(t,e.residual_stack_J,'LineWidth',1.2); ylabel('Stack residual (J)'); xlabel('Time (s)'); grid on;
nexttile; plot(t,[e.max_internal_residual_J e.max_board_residual_J],'LineWidth',1.2);
legend('Internal','Board','Location','best'); ylabel('Max local |residual| (J)'); xlabel('Time (s)'); grid on;
nexttile; plot(t(2:end),[e.Q_source_W(2:end) e.Q_cool_W(2:end)]/1000,'LineWidth',1.2);
legend('Applied heat','Cooling','Location','best'); ylabel('Power (kW)'); xlabel('Time (s)'); grid on;
sgtitle('Independent source / flux integrals and capacity-based solid storage');
paths{4}=savefigpng(f,out,'13_energy_and_residuals.png');
f=newfig(); tiledlayout(f,2,2,'TileSpacing','compact');
nexttile; plot(t(2:end),e.Q_correction_difference_W(2:end),'LineWidth',1.2); ylabel('Corrected - applied heat (W)'); xlabel('Time (s)'); grid on;
nexttile; stats(t(2:end),d.Q_correction_difference_W(2:end,:)); ylabel('Per-cell difference (W)'); xlabel('Time (s)');
nexttile; stairs(t(2:end),[e.source_converged(2:end) e.corrector_converged(2:end)],'LineWidth',1.1);
legend('Source solve (NaN for outer guess)','Final performance','Location','best'); ylim([-.1 1.1]); ylabel('Converged'); xlabel('Time (s)'); grid on;
nexttile; stairs(t(2:end),e.thermal_cache_hit(2:end),'LineWidth',1.1); hold on;
flow=r.exports.flow_table; stairs(t,flow.coolant_reused,'--','LineWidth',1.1);
legend('Thermal propagator','Flow solution','Location','best'); ylim([-.1 1.1]); ylabel('Cache reused'); xlabel('Time (s)'); grid on;
sgtitle('Single V-T-V pass | corrected source is recorded, never reintegrated');
paths{5}=savefigpng(f,out,'14_source_difference_diagnostics.png');
end
function f=newfig()
f=figure('Visible','off','Color','white','Position',[60 60 1250 850]);
end
function stats(t,y)
plot(t,[mean(y,2) min(y,[],2) max(y,[],2)],'LineWidth',1.2);
legend('Mean','Min','Max','Location','best'); grid on;
end
function path=savefigpng(f,out,name)
path=fullfile(out,name); exportgraphics(f,path,'Resolution',160); close(f);
end
