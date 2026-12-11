function certificate=validate_combined_resume_certificate(file,checkpoint,old_digest,new_digest,t_s)
%VALIDATE_COMBINED_RESUME_CERTIFICATE Bind a reviewed numerical upgrade.
% Inputs are explicit paths, SHA256 source identities and accepted time s.
% A certificate is specific to one unchanged checkpoint and two source
% versions. Its raw old/new replay artifacts and comparison report must
% still match their recorded hashes. This is not a general source bypass.
% Read-only; errors leave the original checkpoint and candidate untouched.
assert(~isempty(file) && isfile(file),'CombinedFlight:ResumeSource', ...
    'Changed sources require a reviewed, checkpoint-specific upgrade certificate.');
certificate=jsondecode(fileread(file));
assert(strcmp(certificate.schema,'combined_runtime_upgrade_v1') ...
    && certificate.reviewed_numerical_equivalence && certificate.old_step_valid ...
    && certificate.new_step_valid,'CombinedFlight:Certificate','Invalid upgrade review.');
assert(strcmp(certificate.old_source_digest,old_digest) ...
    && strcmp(certificate.new_source_digest,new_digest) ...
    && certificate.input_t_s==t_s ...
    && strcmp(certificate.checkpoint_sha256,file_hash(checkpoint)), ...
    'CombinedFlight:CertificateIdentity','Certificate does not match this checkpoint/source version.');
for k=1:numel(certificate.artifacts)
    item=certificate.artifacts(k);
    assert(isfile(item.path) && strcmp(file_hash(item.path),item.sha256), ...
        'CombinedFlight:CertificateEvidence','Upgrade evidence changed or is missing: %s.',item.path);
end
end

function digest=file_hash(file)
fid=fopen(file,'rb'); assert(fid>=0); cleanup=onCleanup(@()fclose(fid));
digest=openloop_sha256(fread(fid,Inf,'*uint8'));
end
