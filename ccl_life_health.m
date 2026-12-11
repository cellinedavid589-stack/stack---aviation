function h = ccl_life_health(states,params,cell_ids,completed_mission)
%CCL_LIFE_HEALTH Extract full-stack BOL-relative layer health for performance.
% states: Nc cell array of complete life states (native gas-to-membrane).
% params: existing life parameters; cell_ids Nc IDs; completed_mission count.
% Output h: membrane-to-gas Nc-by-Nl retention/initial GSA weights and m grid.
% Uses hemispherical GSA; does not rescale by either model's geometric area.
nc=numel(states); nl=params.geometry.N;
h=struct('cell_ids',cell_ids(:), ...
    'ccl_layer_edges_m',linspace(0,params.geometry.L,nl+1).', ...
    'cathode_area_retention',zeros(nc,nl),'initial_gsa_weights',zeros(nc,nl), ...
    'source_completed_mission',completed_mission, ...
    'health_version',sprintf('after_mission_%06d',completed_mission));
for i=1:nc
    m=ccl_life_metrics(states{i},params);
    h.cathode_area_retention(i,:)=flipud(m.area_retention_layers).';
    h.initial_gsa_weights(i,:)=flipud(m.initial_gsa_weights).';
end
h=pemfc_stage1_health(h,nc,h.ccl_layer_edges_m);
end
