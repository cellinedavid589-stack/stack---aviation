function outputs = plot_aviation_ccl_three_conditions_v1( ...
    processed_dir,output_dir)
%PLOT_AVIATION_CCL_THREE_CONDITIONS_V1 Create publication-ready figures.
%
%   outputs = plot_aviation_ccl_three_conditions_v1(processed_dir)
%
% Required processed tables are produced by:
%   process_aviation_ccl_three_conditions_v1
%
% The available cell-resolved data contain coupling missions
% 0/10/20/30/40. Therefore, the heatmap is explicitly a cell-by-coupling-
% mission heatmap and does not interpolate unavailable mission states.

if nargin < 1 || isempty(processed_dir)
    error('AviationCCLPlot:ProcessedDirectoryRequired', ...
        'Provide the processed_v1 directory.');
end
processed_dir = path_text(processed_dir,'processed_dir');
if nargin < 2 || isempty(output_dir)
    output_dir = fullfile(processed_dir,'figures_v1');
else
    output_dir = path_text(output_dir,'output_dir');
end
if ~isfolder(processed_dir)
    error('AviationCCLPlot:ProcessedDirectoryNotFound', ...
        'Processed directory does not exist: %s',processed_dir);
end

mission_file = fullfile(processed_dir, ...
    'mission_degradation_processed.csv');
coupling_file = fullfile(processed_dir, ...
    'coupling_performance_processed.csv');
cell_file = fullfile(processed_dir,'coupling_cell_processed.csv');
profile_file = fullfile(fileparts(processed_dir), ...
    'condition_coupling_stack_time.csv');
assert_files({mission_file,coupling_file,cell_file,profile_file});
csv_options = {'Delimiter',',','TextType','string', ...
    'VariableNamingRule','preserve'};
mission = readtable(mission_file,csv_options{:});
coupling = readtable(coupling_file,csv_options{:});
cells = readtable(cell_file,csv_options{:});
profile = readtable(profile_file,csv_options{:});
validate_plot_data(mission,coupling,cells,profile);
prepare_fresh_directory(output_dir);

style = chart_style();
conditions = condition_catalog(unique(mission.operating_condition_id));
selected_missions = [10,20,30,40];
manifest = empty_manifest();

for i = 1:height(conditions)
    condition_id = conditions.operating_condition_id(i);
    condition_label = conditions.condition_label(i);
    color = conditions.color{i};
    paths = distribution_figure(cells,condition_id,condition_label, ...
        color,selected_missions,output_dir,style);
    manifest = append_manifest(manifest,figure_manifest_row( ...
        "ecsa_distribution_"+lower(condition_label), ...
        "ECSA retention by cell ID at missions 10, 20, 30, and 40", ...
        "cell within coupling mission",paths, ...
        "Each panel includes the population mean as a dashed line."));
end

paths = cv_figure(mission,conditions,output_dir,style);
manifest = append_manifest(manifest,figure_manifest_row( ...
    "cv_ecsa_vs_mission", ...
    "Population CV of ECSA across 350 cells over missions 0-40", ...
    "operating condition by mission",paths, ...
    "CV uses population standard deviation divided by mean ECSA."));

profile_power_limits = shared_power_limits(profile,coupling);
for i = 1:height(conditions)
    condition_id = conditions.operating_condition_id(i);
    condition_label = conditions.condition_label(i);
    paths = gross_power_profile_figure(profile,coupling,condition_id, ...
        condition_label,profile_power_limits,output_dir,style);
    manifest = append_manifest(manifest,figure_manifest_row( ...
        "mission40_gross_power_profile_"+lower(condition_label), ...
        "Mission-0 and mission-40 gross stack power over the flight profile", ...
        "time within flight profile",paths, ...
        "Mission 40 uses the extracted cell-resolved ECSA degradation run."));
end

paths = heatmap_figure(cells,conditions,output_dir,style);
manifest = append_manifest(manifest,figure_manifest_row( ...
    "ecsa_cell_by_coupling_mission_heatmap", ...
    "ECSA retention matrix across cells and saved coupling missions", ...
    "operating condition by coupling mission by cell",paths, ...
    "Only measured coupling missions 0, 10, 20, 30, and 40 are shown."));

manifest_path = fullfile(output_dir,'figure_manifest.csv');
writetable(manifest,manifest_path);
outputs = struct();
outputs.output_dir = output_dir;
outputs.figure_manifest = manifest;
outputs.figure_manifest_csv = manifest_path;
outputs.n_figures = height(manifest);
fprintf('Created %d figures in %s\n',height(manifest),output_dir);
end

function paths = distribution_figure(cells,condition_id,condition_label, ...
    color,selected_missions,output_dir,style)
condition_rows = cells.operating_condition_id == condition_id ...
    & ismember(cells.coupling_point_mission,selected_missions);
values = 100*cells.ECSA_after(condition_rows);
span = max(values)-min(values);
padding = max(0.5,0.06*span);
y_limits = [max(0,min(values)-padding),min(100,max(values)+padding)];

fig = new_figure([80,60,1420,900]);
layout = tiledlayout(fig,2,2,'TileSpacing','compact', ...
    'Padding','compact');
for j = 1:numel(selected_missions)
    mission = selected_missions(j);
    rows = cells.operating_condition_id == condition_id ...
        & cells.coupling_point_mission == mission;
    item = sortrows(cells(rows,:), 'cell_id');
    mean_ecsa = mean(item.ECSA_after)*100;
    ax = nexttile(layout);
    main_line = plot(ax,item.cell_id,100*item.ECSA_after, ...
        'Color',color,'LineWidth',style.line_width);
    hold(ax,'on');
    mean_line = yline(ax,mean_ecsa,'--', ...
        sprintf('Mean %.2f%%',mean_ecsa), ...
        'Color',style.ink,'LineWidth',style.reference_width, ...
        'LabelHorizontalAlignment','left', ...
        'LabelVerticalAlignment','bottom');
    hold(ax,'off');
    format_axes(ax,style);
    xlim(ax,[1,350]);
    ylim(ax,y_limits);
    xticks(ax,[1,50:50:350]);
    xlabel(ax,'Cell ID');
    ylabel(ax,'ECSA retention (%)');
    title(ax,sprintf('Mission %d',mission),'FontWeight','bold');
    if j == 1
        legend(ax,[main_line,mean_line],{'Cell ECSA','Population mean'}, ...
            'Location','southwest','Box','off');
    end
end
title(layout,sprintf('%s: ECSA retention distribution by cell ID', ...
    condition_label),'FontSize',style.title_size,'FontWeight','bold');
subtitle(layout,['Missions 10/20/30/40 | 350 cells | focused y-scale ' ...
    'shared across the four panels'],'FontSize',style.subtitle_size);
base = fullfile(output_dir,sprintf( ...
    'ECSA_distribution_%s_missions_10_20_30_40',condition_label));
paths = export_figure_set(fig,base);
close(fig);
end

function paths = cv_figure(mission,conditions,output_dir,style)
fig = new_figure([100,80,1180,720]);
ax = axes(fig);
hold(ax,'on');
line_styles = {'-','--','-.',':'};
markers = {'o','s','^','d'};
handles = gobjects(height(conditions),1);
for i = 1:height(conditions)
    rows = mission.operating_condition_id ...
        == conditions.operating_condition_id(i);
    item = sortrows(mission(rows,:),'mission');
    handles(i) = plot(ax,item.mission,item.CV_ECSA_pct, ...
        'Color',conditions.color{i},'LineStyle',line_styles{i}, ...
        'LineWidth',style.line_width+0.2,'Marker',markers{i}, ...
        'MarkerIndices',1:5:height(item),'MarkerSize',5, ...
        'MarkerFaceColor','white');
end
hold(ax,'off');
format_axes(ax,style);
xlim(ax,[0,40]);
xticks(ax,0:5:40);
xlabel(ax,'Mission');
ylabel(ax,'CV_{ECSA} (%)');
title(ax,'ECSA coefficient of variation over missions', ...
    'FontSize',style.title_size,'FontWeight','bold');
subtitle(ax,'Population CV across 350 cells | missions 0-40', ...
    'FontSize',style.subtitle_size);
legend(ax,handles,cellstr(conditions.condition_label), ...
    'Location','northwest','Box','off','Orientation','horizontal');
base = fullfile(output_dir,'CV_ECSA_vs_mission_all_conditions');
paths = export_figure_set(fig,base);
close(fig);
end

function limits = shared_power_limits(profile,coupling)
final_mission = max(coupling.coupling_point_mission);
rows = ismember(profile.coupling_point_mission,[0,final_mission]);
power_kW = profile.P_stack_W(rows)/1e3;
span = max(power_kW)-min(power_kW);
padding = 0.03*span;
limits = 5*[floor((min(power_kW)-padding)/5), ...
    ceil((max(power_kW)+padding)/5)];
end

function paths = gross_power_profile_figure(profile,coupling, ...
    condition_id,condition_label,power_limits,output_dir,style)
final_mission = max(coupling.coupling_point_mission);
bol = sortrows(profile(profile.operating_condition_id == condition_id ...
    & profile.coupling_point_mission == 0,:),'t_s');
degraded = sortrows(profile( ...
    profile.operating_condition_id == condition_id ...
    & profile.coupling_point_mission == final_mission,:),'t_s');
summary = coupling(coupling.operating_condition_id == condition_id ...
    & coupling.coupling_point_mission == final_mission,:);

if height(summary) ~= 1
    error('AviationCCLPlot:Mission40Summary', ...
        'Expected one mission-%d summary row for %s.', ...
        final_mission,condition_id);
end

gross_energy_bol_kWh = trapz(bol.t_s,bol.P_stack_W)/3.6e6;
gross_energy_degraded_kWh = ...
    trapz(degraded.t_s,degraded.P_stack_W)/3.6e6;
gross_energy_loss_kWh = gross_energy_bol_kWh-gross_energy_degraded_kWh;
if abs(gross_energy_loss_kWh-summary.gross_energy_loss_kWh) > 1e-8
    error('AviationCCLPlot:GrossEnergyMismatch', ...
        'Power-profile integration disagrees with the summary for %s.', ...
        condition_id);
end

fig = new_figure([100,80,1240,760]);
ax = axes(fig);
hold(ax,'on');
bol_line = plot(ax,bol.t_s/60,bol.P_stack_W/1e3,'-', ...
    'Color',style.blue,'LineWidth',style.line_width+0.35);
degraded_line = plot(ax,degraded.t_s/60,degraded.P_stack_W/1e3,'--', ...
    'Color',style.orange_dark,'LineWidth',style.line_width+0.35);
hold(ax,'off');
format_axes(ax,style);
ax.Box = 'on';
xlim(ax,[0,max([bol.t_s;degraded.t_s])/60]);
ylim(ax,power_limits);
xticks(ax,0:2:20);
xlabel(ax,'Time (min)');
ylabel(ax,'Gross stack power (kW)');
title(ax,'Gross power with and without cell-resolved ECSA degradation', ...
    'FontSize',style.title_size,'FontWeight','bold');
subtitle(ax,sprintf([ ...
    '%s | Mission %d | mean ECSA %.3f%% | gross-energy loss ' ...
    '%.4f kWh (%.4f%%)'],condition_label,final_mission, ...
    100*summary.mean_ECSA,summary.gross_energy_loss_kWh, ...
    summary.gross_energy_loss_pct), ...
    'FontSize',style.subtitle_size);
legend(ax,[bol_line,degraded_line], ...
    {'BOL','Cell-resolved ECSA degradation'}, ...
    'Location','southwest','Box','on');
base = fullfile(output_dir,sprintf( ...
    'gross_power_profile_mission40_%s',condition_label));
paths = export_figure_set(fig,base);
close(fig);
end

function paths = heatmap_figure(cells,conditions,output_dir,style)
missions = unique(cells.coupling_point_mission,'sorted').';
global_min = 100*min(cells.ECSA_after);
color_limits = [floor(global_min/5)*5,100];

fig = new_figure([60,40,1440,260+240*height(conditions)]);
layout = tiledlayout(fig,height(conditions),1,'TileSpacing','compact', ...
    'Padding','compact');
axes_list = gobjects(height(conditions),1);
for i = 1:height(conditions)
    matrix = NaN(numel(missions),350);
    for j = 1:numel(missions)
        rows = cells.operating_condition_id ...
            == conditions.operating_condition_id(i) ...
            & cells.coupling_point_mission == missions(j);
        item = sortrows(cells(rows,:),'cell_id');
        matrix(j,item.cell_id) = 100*item.ECSA_after;
    end
    ax = nexttile(layout);
    axes_list(i) = ax;
    imagesc(ax,1:350,missions,matrix);
    set(ax,'YDir','normal');
    clim(ax,color_limits);
    format_axes(ax,style);
    ax.YTick = missions;
    ax.XTick = [1,50:50:350];
    ylabel(ax,'Mission');
    title(ax,conditions.condition_label(i),'FontWeight','bold');
    if i == height(conditions)
        xlabel(ax,'Cell ID');
    end
end
colormap(fig,sequential_orange(256));
cb = colorbar(axes_list(end));
cb.Layout.Tile = 'east';
cb.Label.String = 'ECSA retention (%)';
cb.FontName = style.font;
cb.Color = style.ink;
title(layout,'Cell × coupling-mission ECSA retention heatmap', ...
    'FontSize',style.title_size,'FontWeight','bold');
subtitle(layout,['Saved cell-resolved missions 0/10/20/30/40 | ' ...
    'common color scale across conditions'],'FontSize',style.subtitle_size);
base = fullfile(output_dir, ...
    'ECSA_cell_by_coupling_mission_heatmap_all_conditions');
paths = export_figure_set(fig,base);
close(fig);
end

function validate_plot_data(mission,coupling,cells,profile)
supported_conditions = ["normal_temp_normal_pressure"; ...
    "normal_temp_low_pressure";"high_temp_normal_pressure"; ...
    "high_temp_low_pressure"];
expected_conditions = unique(mission.operating_condition_id,'stable');
n_conditions = numel(expected_conditions);
if ~isempty(setxor(unique(mission.operating_condition_id), ...
        expected_conditions)) ...
        || ~isempty(setxor(unique(coupling.operating_condition_id), ...
        expected_conditions)) ...
        || ~isempty(setxor(unique(cells.operating_condition_id), ...
        expected_conditions)) ...
        || ~isempty(setxor(unique(profile.operating_condition_id), ...
        expected_conditions)) ...
        || ~ismember(n_conditions,[3,4]) ...
        || ~all(ismember(expected_conditions,supported_conditions))
    error('AviationCCLPlot:ConditionCoverage', ...
        'Processed tables do not contain the same supported conditions.');
end
if height(mission) ~= n_conditions*41 ...
        || height(coupling) ~= n_conditions*5 ...
        || height(cells) ~= n_conditions*5*350
    error('AviationCCLPlot:UnexpectedRowCount', ...
        'Processed table row counts do not match the expected plot grain.');
end
for condition = expected_conditions.'
    m = sort(mission.mission(mission.operating_condition_id == condition));
    cp = sort(unique(cells.coupling_point_mission( ...
        cells.operating_condition_id == condition)));
    pp = sort(unique(profile.coupling_point_mission( ...
        profile.operating_condition_id == condition)));
    if ~isequal(m,(0:40).') || ~isequal(cp,[0;10;20;30;40]) ...
            || ~isequal(pp,[0;10;20;30;40])
        error('AviationCCLPlot:MissionCoverage', ...
            'Mission coverage is incomplete for %s.',condition);
    end
    for coupling_mission = [0,40]
        time_rows = profile.operating_condition_id == condition ...
            & profile.coupling_point_mission == coupling_mission;
        item = sortrows(profile(time_rows,:),'t_s');
        if height(item) ~= 1201 || ~isequal(item.t_s,(0:1200).')
            error('AviationCCLPlot:PowerProfileCoverage', ...
                'Power-profile coverage is incomplete for %s mission %d.', ...
                condition,coupling_mission);
        end
    end
end
end

function catalog = condition_catalog(present_conditions)
catalog = table( ...
    ["normal_temp_normal_pressure";"normal_temp_low_pressure"; ...
    "high_temp_normal_pressure";"high_temp_low_pressure"], ...
    ["NTNP";"NTLP";"HTNP";"HTLP"], ...
    {[0.12,0.35,0.58];[0.85,0.46,0.12]; ...
    [0.72,0.35,0.50];[0.40,0.50,0.20]}, ...
    'VariableNames',{'operating_condition_id','condition_label','color'});
catalog = catalog(ismember(catalog.operating_condition_id, ...
    present_conditions),:);
end

function style = chart_style()
style = struct();
style.font = 'Arial';
style.ink = [0.13,0.15,0.18];
style.grid = [0.86,0.87,0.89];
style.blue = [0.12,0.35,0.58];
style.blue_dark = [0.08,0.24,0.42];
style.orange = [0.85,0.46,0.12];
style.orange_dark = [0.62,0.29,0.05];
style.line_width = 1.35;
style.reference_width = 1.1;
style.title_size = 16;
style.subtitle_size = 11;
end

function fig = new_figure(position)
fig = figure('Color','white','Visible','off','Position',position, ...
    'InvertHardcopy','off');
end

function format_axes(ax,style)
ax.FontName = style.font;
ax.FontSize = 10;
ax.LineWidth = 0.8;
ax.XColor = style.ink;
ax.YColor = style.ink;
ax.GridColor = style.grid;
ax.GridAlpha = 0.75;
ax.Box = 'off';
grid(ax,'on');
end

function map = sequential_orange(n)
dark = [0.67,0.25,0.04];
light = [1.00,0.97,0.90];
u = linspace(0,1,n).';
map = dark.*(1-u)+light.*u;
end

function paths = export_figure_set(fig,base)
paths = struct('png',[base '.png'],'pdf',[base '.pdf'], ...
    'fig',[base '.fig']);
exportgraphics(fig,paths.png,'Resolution',300,'BackgroundColor','white');
exportgraphics(fig,paths.pdf,'ContentType','vector', ...
    'BackgroundColor','white');
savefig(fig,paths.fig);
end

function manifest = empty_manifest()
manifest = table('Size',[0,7], ...
    'VariableTypes',repmat({'string'},1,7), ...
    'VariableNames',{'figure_id','analytical_question','data_grain', ...
    'png_file','pdf_file','fig_file','notes'});
end

function row = figure_manifest_row( ...
    figure_id,question,grain,paths,notes)
row = table(string(figure_id),string(question),string(grain), ...
    string(paths.png),string(paths.pdf),string(paths.fig),string(notes), ...
    'VariableNames',empty_manifest().Properties.VariableNames);
end

function out = append_manifest(out,row)
out = [out;row];
end

function assert_files(paths)
missing = string(paths(~cellfun(@isfile,paths)));
if ~isempty(missing)
    error('AviationCCLPlot:MissingInputFile', ...
        'Required processed files are missing: %s',strjoin(missing,', '));
end
end

function prepare_fresh_directory(path)
if isfolder(path)
    contents = dir(path);
    names = string({contents.name});
    contents = contents(~ismember(names,[".",".."]));
    if ~isempty(contents)
        error('AviationCCLPlot:NonemptyOutputDirectory', ...
            'Output directory is not empty: %s',path);
    end
    return
end
[ok,message] = mkdir(path);
if ~ok
    error('AviationCCLPlot:CreateOutputDirectory', ...
        'Cannot create output directory %s: %s',path,message);
end
end

function value = path_text(value,name)
if ~(ischar(value) && isrow(value) ...
        || isstring(value) && isscalar(value) && ~ismissing(value))
    error('AviationCCLPlot:InvalidPath', ...
        '%s must be scalar text.',name);
end
value = char(string(value));
if isempty(strtrim(value))
    error('AviationCCLPlot:InvalidPath', ...
        '%s must not be empty.',name);
end
end
