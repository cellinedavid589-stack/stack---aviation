function openloop_atomic_save(path,payload,format)
%OPENLOOP_ATOMIC_SAVE Publish a verified MAT via same-directory replacement.
% payload scalar struct: field names become MAT variable names. Default v7;
% optional format '-v7.3' for large local history. Throws on write/readback.
if nargin<3, format='-v7'; end
assert(isstruct(payload)&&isscalar(payload),'OpenLoop:Save','Expected named MAT variables.');
folder=fileparts(path); if ~isfolder(folder), mkdir(folder); end
tmp=[tempname(folder),'.mat']; cleanup=onCleanup(@()remove_tmp(tmp));
save(tmp,'-struct','payload',format);
check=load(tmp);
assert(isequaln(check,payload),'OpenLoop:Readback','Saved MAT did not round-trip: %s',path);
[ok,msg]=movefile(tmp,path,'f'); assert(ok,'OpenLoop:Publish','%s',msg);
end
function remove_tmp(path)
if isfile(path), delete(path); end
end
