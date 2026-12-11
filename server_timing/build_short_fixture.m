function build_short_fixture(source_dir)
%BUILD_SHORT_FIXTURE Maintainer utility; never called by server benchmarks.
% source_dir: completed benchmark_aviation_ccl_runtime directory. Extracts
% 0..3 s of each independent 350-cell BOL window, including its original
% provenance. Writes portable v7 MAT; no function handles or old timings.
root=fileparts(fileparts(mfilename('fullpath')));
if nargin<1, source_dir=fullfile(root,'coupled_runs','runtime_estimate_20261209'); end
old=load(fullfile(source_dir,'runtime_report.mat'),'report');
fixture=struct('schema_version','server_ccl_forcing_v1','n_cell',350, ...
    'layer_order','membrane_to_gas','potential_reference','RHE_pH0', ...
    'origin','2026-12-09 independent BOL windows from benchmark_aviation_ccl_runtime; not a continuous flight.', ...
    'source_manifest',old.report.source_manifest,'cases',struct([]));
names={'prepare','climb_middle','cruise'};
for k=1:numel(names)
    source=['performance_',names{k},'.mat'];
    loaded=load(fullfile(source_dir,source),'record'); r=loaded.record;
    assert(r.all_valid && isequal(r.t_s(1:4),(0:3).'));
    f=struct('name',names{k},'original_start_s',r.start_s,'t_s',r.t_s(1:4), ...
        'cell_ids',r.ccl.cell_ids(:).','ccl_layer_edges_m',r.health.ccl_layer_edges_m, ...
        'source_record',source,'source_record_sha256',file_sha256(fullfile(source_dir,source)));
    f.U_c_layers_RHE_V=r.ccl.U_c_layers_RHE_V(1:4,:,:);
    for name={'T_ccl_K','RH_ccl_frac','pO2_ccl_Pa','pH2_acl_Pa'}
        f.(name{1})=r.ccl.(name{1})(1:4,:);
    end
    if k==1, fixture.cases=f; else, fixture.cases(k)=f; end
end
out=fullfile(root,'server_timing','fixtures');
if ~isfolder(out), mkdir(out); end
save(fullfile(out,'ccl_forcing_short.mat'),'fixture','-v7');
fprintf('Saved portable 350-cell, 3-window, 3-second forcing fixture.\n');
end
function value=file_sha256(path)
fid=fopen(path,'rb'); assert(fid>=0); cleanup=onCleanup(@()fclose(fid));
bytes=fread(fid,Inf,'*uint8'); md=java.security.MessageDigest.getInstance('SHA-256');
md.update(typecast(bytes,'int8')); value=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
