function pemfc_stage1_notify(observer,t_s,phase,diagnostics)
%PEMFC_STAGE1_NOTIFY Publish a stage event to an optional peripheral observer.
% No I/O here. observer(event) receives time(s), phase text and available
% diagnostics; the outer runner retains these if a legacy call throws.
if ~isempty(observer)
    observer(struct('t_s',t_s,'phase',phase,'diagnostics',diagnostics));
end
end
