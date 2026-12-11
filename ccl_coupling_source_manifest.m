function manifest=ccl_coupling_source_manifest(root)
%CCL_COUPLING_SOURCE_MANIFEST Hash source files of the actual coupled modules.
% root absolute project path; output table uses project-relative paths.
% Read-only; no historical results directories are scanned.
folders={'','pemfc_potential','thermal_shared_mean3','thermal_reference_stage3','thermal_reduction_stage4'};
names={}; hashes={}; bytes=[];
for j=1:numel(folders)
    files=dir(fullfile(root,folders{j},'*.m'));
    for k=1:numel(files)
        relative=fullfile(folders{j},files(k).name);
        fid=fopen(fullfile(root,relative),'rb'); assert(fid>=0);
        data=fread(fid,Inf,'*uint8'); fclose(fid);
        md=java.security.MessageDigest.getInstance('SHA-256'); md.update(typecast(data,'int8'));
        names{end+1,1}=relative; %#ok<AGROW>
        hashes{end+1,1}=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[])); %#ok<AGROW>
        bytes(end+1,1)=numel(data); %#ok<AGROW>
    end
end
manifest=table(names,hashes,bytes,'VariableNames',{'Name','SHA256','Bytes'});
end
