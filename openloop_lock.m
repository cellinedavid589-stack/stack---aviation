function cleanup=openloop_lock(path,wait_s)
%OPENLOOP_LOCK Hold an OS file lock for a single writer until cleanup dies.
% path char lock-file path; wait_s optional bounded wait (default 0).
% The harmless lock file persists; the OS releases its lock on process exit.
% Unsupported shared-filesystem locking throws; never silently runs unlocked.
if nargin<2, wait_s=0; end
file=java.io.RandomAccessFile(path,'rw'); channel=file.getChannel(); held=[];
watch=tic;
try
    while isempty(held)
        try
            held=channel.tryLock();
        catch ME
            if ~contains(ME.message,'OverlappingFileLockException'), rethrow(ME); end
        end
        if ~isempty(held), break; end
        assert(toc(watch)<wait_s,'OpenLoop:Busy','Another writer holds %s',path);
        pause(.1);
    end
catch ME
    channel.close(); file.close(); rethrow(ME);
end
cleanup=onCleanup(@()release(held,channel,file));
end
function release(held,channel,file)
held.release(); channel.close(); file.close();
end
