function [digest,source]=openloop_source_identity()
%OPENLOOP_SOURCE_IDENTITY Normalized source-file hashes, portable path names.
% digest char SHA256; source struct vector (Name, SHA256, Bytes).
% Uses the current project source selection; never scans old results.
source=table2struct(ccl_coupling_source_manifest(fileparts(mfilename('fullpath'))));
for k=1:numel(source), source(k).Name=strrep(source(k).Name,'\','/'); end
[~,order]=sort({source.Name}); source=source(order);
digest=openloop_sha256(unicode2native(jsonencode(source),'UTF-8'));
end
