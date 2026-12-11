function value=ccl_coupling_hash_exchange(e)
%CCL_COUPLING_HASH_EXCHANGE SHA256 of physical forcing and identity only.
% e: validated layer exchange; preserves class/shape. No UI/wall-clock data.
names={'cell_ids','t_s','ccl_layer_edges_m','U_c_layers_RHE_V', ...
    'T_ccl_K','RH_ccl_frac','pO2_ccl_Pa','pH2_acl_Pa','health_in', ...
    'model_parameters','numerics','source_manifest'};
payload=struct();
for k=1:numel(names), payload.(names{k})=e.(names{k}); end
payload.schema=e.meta.schema_version; payload.reference=e.meta.potential_reference;
payload.interpolation=e.meta.interpolation; payload.model=e.meta.performance_model;
bytes=getByteStreamFromArray(payload); md=java.security.MessageDigest.getInstance('SHA-256');
md.update(typecast(uint8(bytes),'int8'));
value=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
