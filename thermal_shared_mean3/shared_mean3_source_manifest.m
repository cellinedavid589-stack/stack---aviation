function manifest = shared_mean3_source_manifest(root)
%SHARED_MEAN3_SOURCE_MANIFEST Peripheral hash inventory of executed sources.
% root absolute folder; returns relative Path/SHA256/Bytes table; read only.
folders={'','thermal_shared_mean3','thermal_reference_stage3','thermal_reduction_stage4','pemfc_potential'};
manifest=table();
for k=1:numel(folders)
    t=pemfc_stage1_source_manifest(fullfile(root,folders{k}));
    t.Name=cellfun(@(s) fullfile(folders{k},s),t.Name,'UniformOutput',false);
    manifest=[manifest;t]; %#ok<AGROW>
end
end
