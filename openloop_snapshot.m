function s=openloop_snapshot(states,p,cell_ids,mission,time_s,duration_s)
%OPENLOOP_SNAPSHOT Validate complete Pt states and extract SI observations.
% states Nc cell array, native gas-to-membrane; cell_ids global Nc IDs.
% mission=0/time=0 for initial state; otherwise time_s is flight-local s.
% Output metrics per cell and layers membrane-to-gas. No I/O/state changes.
% Preserves existing coupled state limits (including ECSA <=2); not a new
% physical lifetime criterion. Invalid/nonfinite states throw with cell ID.
nc=numel(cell_ids); assert(iscell(states)&&numel(states)==nc,'OpenLoop:States','Wrong cell count.');
expected=max(0,mission-1)*duration_s+time_s;
s=struct('mission_index',mission,'mission_time_s',time_s,'life_time_s',expected, ...
    'cell_ids',cell_ids(:),'layer_order','membrane_to_gas');
names={'ECSA_retention','GSA','Pt_mass_retention','Pt_mol_solid','Pt_mol_solution', ...
    'mean_diameter','mass_balance_error','max_theta'};
for k=1:numel(names), s.(names{k})=zeros(nc,1); end
s.GSA0=zeros(nc,1); s.area_retention_layers=zeros(nc,p.geometry.N);
s.cPt_layers_mol_m3=zeros(nc,p.geometry.N);
for i=1:nc
    state=states{i};
    assert(isfinite(state.t)&&abs(state.t-expected)<=100*eps(max(expected,1)), ...
        'OpenLoop:StateTime','Cell %d has a different lifetime.',cell_ids(i));
    for name={'d','Num','theta','active'}
        assert(isequal(size(state.ccl.(name{1})),[p.geometry.N p.geometry.M]), ...
            'OpenLoop:StateShape','Wrong state shape for cell %d.',cell_ids(i));
    end
    v=[state.ccl.d(:);state.ccl.Num(:);state.ccl.theta(:);state.ccl.cPt(:)];
    assert(numel(state.ccl.cPt)==p.geometry.N && isreal(v) && all(isfinite(v)) && ...
        all(state.ccl.d>=0,'all') && all(state.ccl.Num>=0,'all') && ...
        all(state.ccl.cPt>=0) && all(state.ccl.theta>=0 & state.ccl.theta<=2,'all') && ...
        all(state.ccl.active==0 | state.ccl.active==1,'all'), ...
        'OpenLoop:StateValues','Invalid Pt state for cell %d.',cell_ids(i));
    m=ccl_life_metrics(state,p);
    assert(isfinite(m.ECSA_retention)&&m.ECSA_retention>0&&m.ECSA_retention<=2 && ...
        isfinite(state.initial.gsa0)&&state.initial.gsa0>0 && ...
        isfinite(state.initial.pt_mol0)&&state.initial.pt_mol0>0, ...
        'OpenLoop:Health','Existing state/health limit reached for cell %d.',cell_ids(i));
    for k=1:numel(names), s.(names{k})(i)=m.(names{k}); end
    s.GSA0(i)=state.initial.gsa0;
    s.area_retention_layers(i,:)=flipud(m.area_retention_layers).';
    s.cPt_layers_mol_m3(i,:)=flipud(state.ccl.cPt).';
end
end
