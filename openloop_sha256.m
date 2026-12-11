function value=openloop_sha256(input)
%OPENLOOP_SHA256 SHA256 of a file path or a uint8 byte vector.
% File bytes, not MATLAB object serialization, define transferred inputs.
md=java.security.MessageDigest.getInstance('SHA-256');
if isa(input,'uint8')
    md.update(typecast(input(:),'int8'));
else
    fid=fopen(input,'rb'); assert(fid>=0,'OpenLoop:Read','Cannot read %s',input);
    cleanup=onCleanup(@()fclose(fid));
    while true
        bytes=fread(fid,1048576,'*uint8');
        if isempty(bytes), break; end
        md.update(typecast(bytes,'int8'));
    end
end
value=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
