function manifest = pemfc_stage1_source_manifest(project_dir)
%PEMFC_STAGE1_SOURCE_MANIFEST Peripheral SHA-256 of the root MATLAB sources.
% Input absolute project folder. Output table Name/SHA256/Bytes, no mutation.
% Captures the actual source contents before each experiment is launched.
files = dir(fullfile(project_dir,'*.m'));
names = cell(numel(files),1); hashes = names; bytes = zeros(numel(files),1);
for k = 1:numel(files)
    path = fullfile(files(k).folder,files(k).name);
    fid = fopen(path,'rb'); data = fread(fid,Inf,'*uint8'); fclose(fid);
    md = java.security.MessageDigest.getInstance('SHA-256');
    md.update(typecast(data(:),'int8'));
    digest = typecast(md.digest(),'uint8');
    names{k} = files(k).name; hashes{k} = lower(reshape(dec2hex(digest,2).',1,[]));
    bytes(k) = numel(data);
end
manifest = table(names,hashes,bytes,'VariableNames',{'Name','SHA256','Bytes'});
end
