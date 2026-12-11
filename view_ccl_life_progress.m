function snapshot=view_ccl_life_progress(run_dir,selection)
%VIEW_CCL_LIFE_PROGRESS Read a running/history snapshot in a separate session.
% run_dir: coupled run root (observations subdirectory). Optional selection:
% mission_index, mission_time_s (s), cell_id, make_plot (default true),
% follow (default false), refresh_s (wall seconds, default 2).
% Returns selected/latest snapshot. Missing exact times throw (no fabricated
% particle interpolation). Follow stops when its figure closes or run completes.
if nargin<2, selection=struct(); end
if ~isfield(selection,'make_plot'), selection.make_plot=true; end
if ~isfield(selection,'follow'), selection.follow=false; end
if ~isfield(selection,'refresh_s'), selection.refresh_s=2; end
validateattributes(selection.refresh_s,{'numeric'},{'scalar','real','finite','positive'});
assert(~selection.follow||selection.make_plot,'CCLViewer:Follow','Follow requires a figure.');
directory=fullfile(run_dir,'observations'); fig=[];
while true
    data=load(fullfile(directory,'index.mat'),'index'); entries=data.index.entries;
    assert(~isempty(entries),'CCLViewer:Empty','No completed snapshots published yet.');
    if isfield(selection,'mission_index')
        entries=entries([entries.mission_index]==selection.mission_index);
    end
    assert(~isempty(entries),'CCLViewer:Mission','No snapshot for this mission.');
    if isfield(selection,'mission_time_s')
        [delta,k]=min(abs([entries.mission_time_s]-selection.mission_time_s));
        assert(delta<=100*eps(max(1,selection.mission_time_s)), ...
            'CCLViewer:Time','Requested time not saved; inspect index.mat for available times.');
    else
        k=numel(entries);
    end
    data=load(fullfile(directory,entries(k).relative_path),'snapshot'); snapshot=data.snapshot;
    if selection.make_plot
        if isempty(fig), fig=figure('Name','CCL life observations'); end
        if ~isgraphics(fig), break; end
        figure(fig); clf(fig); tiledlayout(1,2);
        x=(snapshot.ccl_layer_edges_m(1:end-1)+snapshot.ccl_layer_edges_m(2:end))/2;
        nexttile; imagesc(x*1e6,snapshot.cell_ids,snapshot.area_retention_layers);
        xlabel('Membrane to gas / micrometre'); ylabel('Cell'); colorbar; title('GSA / initial GSA');
        nexttile;
        id=snapshot.cell_ids(1); if isfield(selection,'cell_id'), id=selection.cell_id; end
        i=find(snapshot.cell_ids==id,1); assert(~isempty(i),'CCLViewer:Cell','Unknown cell.');
        plot(x*1e6,snapshot.cPt_layers_mol_m3(i,:),'-o');
        xlabel('Membrane to gas / micrometre'); ylabel('Pt^{2+} / mol m^{-3}');
        title(sprintf('Cell %d; microstates saved: %d',id,ismember(id,snapshot.microstate_cell_ids)));
        sgtitle(sprintf('Mission %d, %.6g s; forcing after mission %d; next feedback %d', ...
            snapshot.mission_index,snapshot.mission_time_s, ...
            snapshot.source_completed_mission,snapshot.next_feedback_mission));
        drawnow;
    end
    if ~selection.follow, break; end
    global_checkpoint=fullfile(run_dir,'checkpoint_latest.mat');
    if isfile(global_checkpoint)
        data=load(global_checkpoint,'checkpoint');
        if strcmp(data.checkpoint.status,'complete'), break; end
    end
    pause(selection.refresh_s);
end
end
