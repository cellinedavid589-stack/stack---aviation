function h = pemfc_stage1_health(value,n_cell,edges_m)
%PEMFC_STAGE1_HEALTH Normalize only cathode health; no physical model solve.
% value: struct with cell_ids Nc-by-1, cathode_area_retention Nc-by-Nl,
% initial_gsa_weights Nc-by-Nl, ccl_layer_edges_m (Nl+1)-by-1 m; all layers
% membrane-to-gas. Numeric scalar/Nc-vector explicitly means uniform layers.
% edges_m is the actual performance grid (m). Output adds derived Nc-by-1
% ECSA_factor_cell report, never a second multiplier. Zero layers allowed;
% an entirely inactive cell throws. No globals, files or state evolution.
edges_m=edges_m(:); nl=numel(edges_m)-1;
validateattributes(edges_m,{'numeric'},{'real','finite','vector'});
assert(nl>=1 && edges_m(1)==0 && all(diff(edges_m)>0),'PEMFCHealth:Grid','Invalid grid.');
if isnumeric(value)
    if isempty(value), value=1; end
    if isscalar(value), value=repmat(value,n_cell,1); end
    validateattributes(value,{'numeric'},{'real','finite','nonnegative','numel',n_cell});
    h=struct('cell_ids',(1:n_cell).','ccl_layer_edges_m',edges_m, ...
        'cathode_area_retention',repmat(value(:),1,nl), ...
        'initial_gsa_weights',repmat(diff(edges_m).'/edges_m(end),n_cell,1), ...
        'source_completed_mission',0,'health_version','specified');
else
    h=value;
    fields={'cell_ids','ccl_layer_edges_m','cathode_area_retention','initial_gsa_weights'};
    assert(isstruct(h)&&isscalar(h)&&all(isfield(h,fields)), ...
        'PEMFCHealth:Fields','Incomplete health port.');
    validateattributes(h.cell_ids,{'numeric'},{'real','finite','integer','positive','numel',n_cell});
    assert(numel(unique(h.cell_ids))==n_cell,'PEMFCHealth:Cells','Duplicate cell IDs.');
    assert(numel(h.ccl_layer_edges_m)==numel(edges_m) && ...
        max(abs(h.ccl_layer_edges_m(:)-edges_m))<=100*eps(edges_m(end)), ...
        'PEMFCHealth:Grid','Health and performance grids differ.');
end
validateattributes(h.cathode_area_retention,{'numeric'}, ...
    {'real','finite','nonnegative','size',[n_cell,nl]});
validateattributes(h.initial_gsa_weights,{'numeric'}, ...
    {'real','finite','positive','size',[n_cell,nl]});
assert(all(abs(sum(h.initial_gsa_weights,2)-1)<=100*eps), ...
    'PEMFCHealth:Weights','Initial layer GSA weights must sum to one per cell.');
h.cell_ids=h.cell_ids(:); h.ccl_layer_edges_m=edges_m;
h.ECSA_factor_cell=sum(h.initial_gsa_weights.*h.cathode_area_retention,2);
assert(all(h.ECSA_factor_cell>0),'PEMFCHealth:Inactive','An entire cell has zero area.');
end
