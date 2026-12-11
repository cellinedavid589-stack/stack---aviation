function [cases,index]=openloop_case_catalog(selection)
%OPENLOOP_CASE_CATALOG Stable case ordering for array task IDs 0..27.
% Optional selection: alias/canonical ID or a cell/string vector thereof.
% cases: four structs with alias/id; index: selected indices (1..4).
aliases={'NTNP','NTLP','HTNP','HTLP'};
ids={'normal_temp_normal_pressure','normal_temp_low_pressure', ...
    'high_temp_normal_pressure','high_temp_low_pressure'};
cases=struct('alias',aliases,'id',ids);
if nargin==0, index=1:4; return; end
if ischar(selection), selection={selection}; end
selection=cellstr(string(selection)); index=zeros(1,numel(selection));
for k=1:numel(selection)
    found=find(strcmpi(selection{k},aliases)|strcmpi(selection{k},ids));
    assert(numel(found)==1,'OpenLoop:Case','Unknown operating condition: %s',selection{k});
    index(k)=found;
end
assert(~isempty(index)&&numel(unique(index))==numel(index),'OpenLoop:Case','Select unique cases.');
end
