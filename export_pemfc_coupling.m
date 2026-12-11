function exports = export_pemfc_coupling(r)
%EXPORT_PEMFC_COUPLING Peripheral SI inlet/coupling/warning CSV and PNG output.
% r completed run: only saved accepted histories and trial records are read.
% One row per call is distinct from one row per physical step. No solve.
h=r.hist; nt=numel(h.t); n=r.params.shared.n; out=r.output_dir;
ports=table(); steps=table(); iterations=table(); trial_cells=table();
calls=call_row(0,0,'initial',h.diagnostics_init.output_v,h.timing_init.initial_output_v_detail);
for k=1:nt
    t=h.t(k); x=h.stage1.exchange_correct{k}; c=h.coupling{k};
    row=table(t,c.accepted,c.coupling_voltage_converged,c.performance_internal_converged, ...
        c.gas_converged,c.coolant_converged,c.hard_valid,c.warnings_seen,c.outer_iterations, ...
        c.max_voltage_residual_V,c.max_residual_cell,string(c.acceptance_reason), ...
        'VariableNames',{'t_s','accepted','coupling_voltage_converged', ...
        'performance_internal_converged','gas_converged','coolant_converged','hard_valid', ...
        'warnings_seen','outer_iterations','max_voltage_residual_V','max_residual_cell','acceptance_reason'});
    steps=[steps;row]; %#ok<AGROW>
    for side={'air','hyd'}
        s=side{1}; v=x.(s); comp=v.composition; boundary=h.boundary.(s)(k);
        z=table(repmat(t,n,1),(1:n)',repmat(string(s),n,1), ...
            v.P_pre_abs_Pa,v.m_dot_entry_kg_s,v.stoich_cell,v.p_water_Pa,v.p_reactant_Pa, ...
            v.C_water_mol_m3,v.C_reactant_mol_m3,v.RH_local,v.supersaturated, ...
            repmat(comp.RH_in,n,1),repmat(comp.T_in_K,n,1),repmat(comp.P_in_abs_Pa,n,1), ...
            repmat(comp.y_water,n,1),repmat(comp.y_reactant,n,1),repmat(comp.Y_reactant,n,1), ...
            repmat(boundary.target_inlet_mass_flow_kg_s,n,1),repmat(boundary.actual_inlet_mass_flow_kg_s,n,1), ...
            repmat(comp.network_cell_multiplier,n,1), ...
            'VariableNames',{'t_s','cell_id','side','P_pre_abs_Pa','m_entry_kg_s','stoich_cell', ...
            'p_water_Pa','p_reactant_Pa','C_water_mol_m3','C_reactant_mol_m3','RH_local', ...
            'supersaturated','RH_boundary','T_boundary_K','P_boundary_Pa','y_water', ...
            'y_reactant','Y_reactant','target_inlet_kg_s','actual_inlet_kg_s','network_cell_multiplier'});
        z.y_inert=repmat(1-comp.y_water-comp.y_reactant,n,1);
        z.Y_water=repmat(comp.Y_mass(end),n,1);
        z.Y_inert=repmat(1-comp.Y_mass(end)-comp.Y_reactant,n,1);
        ports=[ports;z]; %#ok<AGROW>
    end
    for j=1:numel(c.iterations)
        a=c.iterations{j}; d=a.performance_check; tm=a.performance_timing;
        z=table(t,j,a.max_voltage_residual_V,a.max_residual_cell,a.max_temperature_change_K, ...
            max(abs(a.Q_gap_W)),d.valid,d.hard_valid,tm.iterations,tm.cache_reused, ...
            a.thermal_cache_hit,a.thermal_elapsed_s,tm.total,a.elapsed_s, ...
            string(d.warning_id),string(d.warning_message),string(a.voltage_source),a.voltage_source_iteration, ...
            'VariableNames',{'t_s','iteration','max_voltage_residual_V','max_residual_cell', ...
            'max_temperature_change_K','max_abs_Q_gap_W','performance_internal_converged', ...
            'hard_valid','internal_iterations','performance_cache_hit','thermal_cache_hit', ...
            'thermal_elapsed_s','performance_elapsed_s','elapsed_s','warning_id','warning_message', ...
            'voltage_source','voltage_source_iteration'});
        iterations=[iterations;z]; %#ok<AGROW>
        z=table(repmat(t,n,1),repmat(j,n,1),(1:n)',a.V_heat_input_V,a.V_performance_V, ...
            a.Q_applied_W,a.Q_from_performance_W,a.Q_gap_W,a.residual_vector_V,a.T_K(2:2:end), ...
            'VariableNames',{'t_s','iteration','cell_id','V_heat_input_V','V_performance_V', ...
            'Q_applied_W','Q_from_performance_W','Q_gap_W','residual_V','T_M_K'});
        trial_cells=[trial_cells;z]; %#ok<AGROW>
        calls=[calls;call_row(t,j,'outer',d,tm)]; %#ok<AGROW>
    end
    if k>1 && isempty(c.iterations)
        tm=h.timing_step{k-1}; d=h.diagnostics_step{k-1};
        calls=[calls;call_row(t,0,'predictor',d.output_v_predict,tm.output_v_predict_detail); ...
            call_row(t,0,'corrector',d.output_v_correct,tm.output_v_correct_detail)]; %#ok<AGROW>
    end
end
calls.call_id=(1:height(calls))';
warnings=calls(strlength(calls.warning_id)>0,:);
writetable(ports,fullfile(out,'inlet_all_cells.csv'));
writetable(steps,fullfile(out,'coupling_steps.csv'));
writetable(calls,fullfile(out,'performance_calls.csv'));
writetable(warnings,fullfile(out,'warnings_raw.csv'));
if ~isempty(iterations)
    writetable(iterations,fullfile(out,'coupling_iterations.csv'));
    writetable(trial_cells,fullfile(out,'coupling_iteration_cells.csv'));
end
s=struct();
s.path_mode=r.config.path_mode; s.accepted_times=nt; s.physical_steps=nt-1;
s.performance_calls=height(calls); s.warning_calls=height(warnings);
s.final_internal_unconverged_steps=sum(~steps.performance_internal_converged(2:end));
s.steps_with_warnings=sum(steps.warnings_seen(2:end));
s.max_outer_iterations=max(steps.outer_iterations);
s.max_accepted_voltage_residual_V=max(steps.max_voltage_residual_V,[],'omitnan');
s.supersaturated_port_rows=sum(ports.supersaturated);
s.performance_cache_hits=sum(calls.cache_hit);
if isempty(iterations)
    s.thermal_calls=nt-1;
    s.thermal_cache_hits=sum(cellfun(@(a) a.propagator_cache_hit,h.shared_mean3(2:end)));
else
    s.thermal_calls=height(iterations);
    s.thermal_cache_hits=sum(iterations.thermal_cache_hit);
end
s.thermal_cache_builds=s.thermal_calls-s.thermal_cache_hits;
s.solver_elapsed_s=r.runtime.solver_elapsed_s;
s.final_mean_voltage_V=mean(h.V(end,:)); s.final_mean_internal_K=mean(h.T_mea(end,:));
s.final_mean_board_K=mean(h.shared_mean3{end}.T_B_K);
s.max_stack_energy_residual_J=max(cellfun(@(a) abs(a.residual_stack_J),h.shared_mean3));
s.max_cell_Q_gap_W=max(cellfun(@(a) max(abs(a.Q_correction_difference_W)),h.shared_mean3(2:end)));
s.final_source_J=sum(h.shared_mean3{end}.E_source_J);
s.final_cool_J=sum(h.shared_mean3{end}.E_cool_J);
s.final_storage_J=h.shared_mean3{end}.delta_E_solid_J;
s.all_final_gas_converged=all(steps.gas_converged);
s.all_final_coolant_converged=all(steps.coolant_converged);
fid=fopen(fullfile(out,'coupling_summary.json'),'w','n','UTF-8'); assert(fid>=0);
cleanup=onCleanup(@() fclose(fid)); fprintf(fid,'%s\n',jsonencode(s,PrettyPrint=true));
f=figure('Visible','off','Color','w','Position',[50 50 1200 850]);
tiledlayout(f,3,2,'TileSpacing','compact');
nexttile; plot(steps.t_s,steps.max_voltage_residual_V*1000,'o-'); hold on;
if isfield(r.numerics.coupling,'voltage_tol_V'), yline(r.numerics.coupling.voltage_tol_V*1000,'--'); end
ylabel('Max voltage residual (mV)'); title('Final accepted trial; V-T-V has no outer test'); grid on;
nexttile; stairs(steps.t_s,steps.outer_iterations,'LineWidth',1.2); ylabel('Outer trials per physical step'); grid on;
nexttile; plot(calls.call_id,calls.internal_iterations,'.-'); ylabel('Internal iterations per call'); xlabel('Performance call ID'); grid on;
nexttile; plot(calls.call_id,[calls.internal_converged calls.cache_hit],'.');
legend('Internal converged','Cache reused','Location','best'); ylim([-.1 1.2]); xlabel('Performance call ID'); grid on;
nexttile; stairs(steps.t_s,[steps.performance_internal_converged steps.warnings_seen]);
legend('Final internal converged','Any warning this step','Location','best'); ylim([-.1 1.2]); xlabel('Time (s)'); grid on;
nexttile; plot(ports.t_s(ports.cell_id==1 & ports.side=="air"),ports.RH_local(ports.cell_id==1 & ports.side=="air")); hold on;
plot(ports.t_s(ports.cell_id==1 & ports.side=="hyd"),ports.RH_local(ports.cell_id==1 & ports.side=="hyd"));
legend('Air cell 1','Hydrogen cell 1','Location','best'); ylabel('Local RH from preserved composition'); xlabel('Time (s)'); grid on;
sgtitle(['Unified inlet path ' r.config.path_mode ' | layered status and call history']);
exportgraphics(f,fullfile(out,'20_coupling_and_inlet.png'),'Resolution',150); close(f);
exports=struct('summary',s,'step_table',steps,'call_table',calls,'iteration_table',iterations);
end

function z=call_row(t,k,phase,d,tm)
z=table(t,k,string(phase),d.valid,d.hard_valid,tm.iterations,tm.cache_reused,tm.total, ...
    string(d.warning_id),string(d.warning_message),'VariableNames',{'t_s','iteration','phase', ...
    'internal_converged','hard_valid','internal_iterations','cache_hit','elapsed_s','warning_id','warning_message'});
end
