function exports = export_pemfc_short_ramp_baseline_v1(result)
%EXPORT_PEMFC_SHORT_RAMP_BASELINE_V1 Export an existing baseline without solving.
% Input: scalar result from run_pemfc_short_ramp_baseline_v1, containing
% config, state, hist, j_A_m2 [Nt,1], runtime and output_dir (existing folder).
% Output: exports with summary, stack/cell/flow/performance tables and paths.
% Saves CSV and four PNG groups only in result.output_dir. Re-exporting the
% same result replaces only these derived files; raw MAT remains untouched.
% Units are in column names; flags are dimensionless. Missing/inapplicable
% diagnostics remain NaN, never silently become success. No state updates,
% model equations or new numerical/physical acceptance thresholds are used.

h = result.hist;
cfg = result.config;
t = h.t(:);
nt = numel(t);
nc = cfg.n_cell;
assert(isequal(t,(0:cfg.dt_s:cfg.t_end_s).'),'Unexpected time grid.');
assert(isequal(size(h.V),[nt nc]) && isequal(size(h.T_mea),[nt nc]), ...
    'Unexpected voltage/temperature dimensions.');
assert(isequal(h.ccl.cell_ids,1:nc),'Unexpected CCL cell ordering.');

stack = table(t,result.j_A_m2(:)/1e4, ...
    mean(h.V,2),min(h.V,[],2),max(h.V,[],2), ...
    mean(h.T_mea,2),min(h.T_mea,[],2),max(h.T_mea,[],2), ...
    'VariableNames',{'t_s','j_A_cm2','V_mean_V','V_min_V','V_max_V', ...
    'T_mean_K','T_min_K','T_max_K'});
for side = {'air','hyd'}
    s = side{1};
    for field = {'target_inlet_mass_flow_kg_s','actual_inlet_mass_flow_kg_s', ...
            'inlet_flow_constraint_residual_kg_s','target_excess_ratio', ...
            'actual_excess_ratio','outlet_pressure_Pa'}
        f = field{1};
        stack.([s '_' f]) = arrayfun(@(x) x.(f),h.boundary.(s)(:));
    end
end

% Time-major, then cell ID; all 17 existing CCL observables are retained.
cells = table(repelem(t,nc),repmat((1:nc).',nt,1), ...
    repelem(stack.j_A_cm2,nc),long(h.V),long(h.T_mea), ...
    'VariableNames',{'t_s','cell_id','j_A_cm2','V_cell_V','T_mea_K'});
fields = setdiff(fieldnames(h.ccl),{'cell_ids'},'stable');
for k = 1:numel(fields)
    f = fields{k};
    if ndims(h.ccl.(f))==3
        % Full local fields remain in MAT; the field comparison exporter
        % writes node/layer tables separately instead of flattening cells.
        assert(size(h.ccl.(f),1)==nt && size(h.ccl.(f),2)==nc,'Unexpected field dimensions.');
        continue;
    end
    assert(isequal(size(h.ccl.(f)),[nt nc]),'Unexpected CCL dimensions.');
    cells.(f) = long(h.ccl.(f));
end
% Reuse existing mapping functions to expose both old reaction-side nodes.
for side = {'air','hyd'}
    s = side{1};
    mapped = struct();
    names = {'P_pre','P_post','Q_entry','Q_mid','Q_exit'};
    units = {'Pa','Pa','kg_s','kg_s','kg_s'};
    for k = 1:nt
        if strcmp(s,'air')
            m = map_air_step3_to_cell(h.air.P_nodes(k,:), ...
                h.air.Q_edges(k,:),result.state.air.net);
        else
            m = map_hyd_out_step3_to_cell(h.hyd.P_nodes(k,:), ...
                h.hyd.Q_edges(k,:),result.state.hyd.net);
        end
        for j = 1:numel(names)
            mapped.(names{j})(k,:) = m.(names{j})(:).';
        end
    end
    for j = 1:numel(names)
        cells.([s '_' names{j} '_' units{j}]) = long(mapped.(names{j}));
    end
end
assert(height(cells)==nt*nc,'Unexpected long-table row count.');

flow = table(t,'VariableNames',{'t_s'});
common_fields = {'iterations','converged','steady_residual_warning', ...
    'steady_pressure_residual_Pa'};
for side = {'air','hyd','coolant'}
    s = side{1};
    if ~strcmp(s,'coolant')
        numeric_fields = [common_fields {'err_P_Pa','err_Q_kg_s', ...
            'continuity_residual_kg_s','edge_residual_Pa','boundary_valid'}];
    else
        numeric_fields = [common_fields {'reused','source_iteration'}];
        flow.coolant_reuse_reason = strings(nt,1);
    end
    for j = 1:numel(numeric_fields)
        flow.([s '_' numeric_fields{j}]) = nan(nt,1);
    end
    for k = 1:nt
        if k == 1
            if strcmp(s,'coolant')
                info = h.diagnostics_init.coolant_flow;
            else
                info = h.diagnostics_init.([s '_steady_flow']);
            end
        else
            info = h.solver(k).(s);
        end
        if k == 1 || strcmp(s,'coolant')
            iterations = number(info,'iterations');
        else
            iterations = number(info,'max_iter_used');
        end
        flow.([s '_iterations'])(k,1) = iterations;
        flow.([s '_converged'])(k,1) = number(info,'converged');
        flow.([s '_steady_residual_warning'])(k,1) = number(info,'residual_warning');
        flow.([s '_steady_pressure_residual_Pa'])(k,1) = number(info,'final_residual');
        if ~strcmp(s,'coolant')
            flow.([s '_err_P_Pa'])(k,1) = number(info,'err_P_hist');
            flow.([s '_err_Q_kg_s'])(k,1) = number(info,'err_Q_hist');
            flow.([s '_continuity_residual_kg_s'])(k,1) = number(info,'max_continuity_residual_inf');
            flow.([s '_edge_residual_Pa'])(k,1) = number(info,'max_edge_residual_inf');
            flow.([s '_boundary_valid'])(k,1) = h.boundary.(s)(k).valid;
        else
            flow.coolant_reused(k,1) = number(info,'reused');
            flow.coolant_source_iteration(k,1) = number(info,'source_iteration');
            flow.coolant_reuse_reason(k,1) = string(info.reuse_reason);
        end
    end
end

% Preserve legacy fully_converged and independently expose final check counts.
perf = performance_row(0,'initial',h.timing_init.initial_output_v_detail, ...
    h.diagnostics_init.output_v);
for k = 2:nt
    tm = h.timing_step{k-1};
    dg = h.diagnostics_step{k-1};
    if isfield(h,'coupling') && ~isempty(h.coupling{k}.iterations)
        trials=h.coupling{k}.iterations;
        for j=1:numel(trials)
            r=trials{j};
            perf=[perf;performance_row(t(k),sprintf('outer_%d',j), ...
                r.performance_timing,r.performance_check)]; %#ok<AGROW>
        end
        continue
    end
    perf = [perf; ...
        performance_row(t(k),'predictor',tm.output_v_predict_detail,dg.output_v_predict); ...
        performance_row(t(k),'corrector',tm.output_v_correct_detail,dg.output_v_correct)]; %#ok<AGROW>
end

summary.n_time = nt;
summary.n_cell = nc;
summary.n_ccl_rows = height(cells);
summary.n_performance_calls = height(perf);
summary.solver_elapsed_s = result.runtime.solver_elapsed_s;
summary.air_unconverged_steps = sum(flow.air_converged(2:end)==0);
summary.hyd_unconverged_steps = sum(flow.hyd_converged(2:end)==0);
summary.performance_unconverged_calls = sum(perf.fully_converged==0);
summary.performance_final_checks_failed_calls = sum(~perf.final_checks_all_passed);
summary.performance_cache_hits = sum(perf.cache_reused==1);
summary.coolant_reused_steps = sum(flow.coolant_reused(2:end)==1);
summary.cumulative_diagnostics_valid = result.state.diagnostics.valid;
finite_fields=cells.Properties.VariableNames(4:end);
summary.inapplicable_cell_fields={};
if isfield(cfg,'performance_model') && strcmp(cfg.performance_model,'potential_field')
    summary.inapplicable_cell_fields={'V_ccl_identity_residual_V'};
    finite_fields=setdiff(finite_fields,summary.inapplicable_cell_fields,'stable');
end
summary.all_cell_values_real_finite = isreal(cells{:,finite_fields}) ...
    && all(isfinite(cells{:,finite_fields}),'all');
summary.ECSA_unchanged = all(h.ccl.ECSA_factor_cell==1,'all');
summary.voltage_range_V = [min(h.V,[],'all') max(h.V,[],'all')];
summary.representative_temperature_range_K = [min(h.T_mea,[],'all') max(h.T_mea,[],'all')];

out = result.output_dir;
paths.stack_csv = fullfile(out,'stack.csv');
paths.cells_csv = fullfile(out,'all_cells_ccl.csv');
paths.flow_csv = fullfile(out,'flow_diagnostics.csv');
paths.performance_csv = fullfile(out,'performance_diagnostics.csv');
writetable(stack,paths.stack_csv);
writetable(cells,paths.cells_csv);
writetable(flow,paths.flow_csv);
writetable(perf,paths.performance_csv);
paths.png = plot_results(stack,flow,perf,out);
fid = fopen(fullfile(out,'summary.json'),'w','n','UTF-8');
assert(fid>=0,'Cannot write summary.');
file_cleanup = onCleanup(@() fclose(fid));
fprintf(fid,'%s\n',jsonencode(summary,PrettyPrint=true));
exports = struct('summary',summary,'stack_table',stack,'cell_table',cells, ...
    'flow_table',flow,'performance_table',perf,'paths',paths);
fprintf('Dimensions: %d times, %d cells, %d CCL rows (size checks only).\n', ...
    nt,nc,height(cells));
fprintf('Unconverged: air %d/60, hydrogen %d/60, performance %d/%d.\n', ...
    summary.air_unconverged_steps,summary.hyd_unconverged_steps, ...
    summary.performance_unconverged_calls,height(perf));
end

function x = long(x)
x = reshape(x.',[],1);
end

function x = number(s,f)
x = NaN;
if isfield(s,f) && (isnumeric(s.(f)) || islogical(s.(f))) && isscalar(s.(f))
    x = double(s.(f));
end
end

function row = performance_row(t,stage,tm,dg)
row = table(t,string(stage),'VariableNames',{'t_s','stage'});
fields = {'iterations','min_iter','max_iter','counter_offset','cache_reused', ...
        'first_all_converged','last_sum_liquid_pressure','last_sum_vapor', ...
        'last_sum_membrane_water','last_sum_temperature','s_interface_cache_enabled', ...
        's_interface_cache_hits','s_interface_cache_misses','s_interface_cache_calls','total'};
for k = 1:numel(fields)
    f = fields{k};
    row.(f) = number(tm,f);
end
row = renamevars(row,'total','elapsed_s');
row.fully_converged = dg.fully_converged;
row.hit_iteration_limit = dg.hit_iteration_limit;
row.hard_valid = dg.hard_valid;
row.status = string(dg.status);
row.final_checks_all_passed = row.last_sum_liquid_pressure==8 ...
    & row.last_sum_vapor==8 & row.last_sum_membrane_water==4 ...
    & row.last_sum_temperature==6;
end

function paths = plot_results(s,f,p,out)
% English labels avoid font-dependent missing glyphs in exported PNG files.
paths = strings(4,1);
fig = figure('Visible','off','Color','w','Position',[100 100 1150 850]);
cleanup = onCleanup(@() close(fig));
tiledlayout(3,1,'TileSpacing','compact');
nexttile; plot(s.t_s,s.j_A_cm2,'LineWidth',1.7); ylabel('j (A/cm^2)');
title('Short ramp | 350 cells | dt = 1 s'); decorate;
for side = {'air','hyd'}
    name = side{1};
    nexttile;
    plot(s.t_s,s.([name '_target_inlet_mass_flow_kg_s']),'LineWidth',1.8); hold on;
    plot(s.t_s,s.([name '_actual_inlet_mass_flow_kg_s']),'--','LineWidth',1.2);
    ylabel([name ' inlet (kg/s)']); legend('Target','Actual','Location','best'); decorate;
end
xlabel('Time (s)');
paths(1) = fullfile(out,'01_load_and_inlet_flows.png');
exportgraphics(fig,paths(1),'Resolution',160);

clf(fig); tiledlayout(1,1); nexttile;
plot(s.t_s,[s.V_mean_V s.V_min_V s.V_max_V],'LineWidth',1.7);
legend('Mean','Minimum','Maximum','Location','best');
ylabel('Cell voltage (V)'); xlabel('Time (s)');
title('Corrected cell voltage | extrema over 350 cells'); decorate;
paths(2) = fullfile(out,'02_cell_voltage.png');
exportgraphics(fig,paths(2),'Resolution',160);

clf(fig); tiledlayout(1,1); nexttile;
plot(s.t_s,[s.T_mean_K s.T_min_K s.T_max_K],'LineWidth',1.7);
legend('Mean','Minimum','Maximum','Location','best');
ylabel('Representative temperature (K)'); xlabel('Time (s)');
title({'Representative cell temperature | extrema over 350 cells', ...
    't=0 is prescribed, not thermal equilibrium'}); decorate;
paths(3) = fullfile(out,'03_cell_temperature.png');
exportgraphics(fig,paths(3),'Resolution',160);

clf(fig); set(fig,'Position',[100 50 1450 1000]);
tiledlayout(4,2,'TileSpacing','compact');
pred = p(p.stage=="predictor",:); corr = p(p.stage=="corrector",:);
first_label='Predictor'; final_label='Corrector';
if isempty(pred)
    outer=p(startsWith(p.stage,"outer_"),:);
    [~,first]=unique(outer.t_s,'first'); [~,last]=unique(outer.t_s,'last');
    pred=outer(first,:); corr=outer(last,:);
    first_label='First outer call'; final_label='Final outer call';
end
nexttile; plot(f.t_s(2:end),[f.air_iterations(2:end) f.hyd_iterations(2:end)],'LineWidth',1.2);
ylabel('Gas iterations'); legend('Air','Hydrogen','Location','best');
title(sprintf('Initial steady iterations: air %g, H2 %g',f.air_iterations(1),f.hyd_iterations(1))); decorate;
nexttile; semilogy(pred.t_s,pred.iterations,'LineWidth',1.2); hold on;
semilogy(corr.t_s,corr.iterations,'LineWidth',1.2); semilogy(0,p.iterations(1),'ko','MarkerFaceColor','k');
ylabel('Performance iterations (log)'); legend(first_label,final_label,'Initial','Location','best'); decorate;
nexttile; stairs(f.t_s,[f.air_converged f.hyd_converged],'LineWidth',1.2);
ylabel('Gas converged'); legend('Air','Hydrogen','Location','best'); flags;
nexttile; stairs(pred.t_s,double(pred.fully_converged),'LineWidth',1.2); hold on;
stairs(corr.t_s,double(corr.fully_converged),'--','LineWidth',1.2);
plot(0,double(p.fully_converged(1)),'ko');
ylabel('Legacy fully converged'); legend(first_label,final_label,'Initial','Location','best'); flags;
nexttile; stairs(f.t_s,[f.air_boundary_valid f.hyd_boundary_valid],'LineWidth',1.2);
ylabel('Gas boundary valid'); legend('Air','Hydrogen','Location','best'); flags;
nexttile; stairs(pred.t_s,pred.cache_reused,'LineWidth',1.2); hold on;
stairs(corr.t_s,corr.cache_reused,'--','LineWidth',1.2); stairs(f.t_s,f.coolant_reused,':','LineWidth',1.5);
plot(0,p.cache_reused(1),'ko');
ylabel('Cache reused'); legend(first_label,final_label,'Coolant','Initial','Location','best'); flags;
nexttile; plot(pred.t_s,pred.s_interface_cache_hits,'LineWidth',1.2); hold on;
plot(corr.t_s,corr.s_interface_cache_hits,'LineWidth',1.2);
ylabel('Saturation cache hits'); legend(first_label,final_label,'Location','best'); decorate; xlabel('Time (s)');
nexttile; stairs(pred.t_s,double(pred.final_checks_all_passed),'LineWidth',1.2); hold on;
stairs(corr.t_s,double(corr.final_checks_all_passed),'--','LineWidth',1.2);
plot(0,double(p.final_checks_all_passed(1)),'ko');
ylabel('Final internal checks passed'); legend(first_label,final_label,'Initial','Location','best'); flags; xlabel('Time (s)');
sgtitle('Solver diagnostics | 0 = false, 1 = true | cache reuse is not convergence');
paths(4) = fullfile(out,'04_solver_and_cache.png');
exportgraphics(fig,paths(4),'Resolution',160);
end

function decorate
grid on; xlim([0 60]); xline(10,':','HandleVisibility','off');
xline(40,':','HandleVisibility','off');
end

function flags
decorate; ylim([-0.15 1.3]); yticks([0 1]);
end
