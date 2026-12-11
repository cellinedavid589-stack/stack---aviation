function [states,checks]=pemfc_water_batch(b,g,m,ports,num,initial,workers)
%PEMFC_WATER_BATCH Independent per-cell steady water solves, SI throughout.
% b: T_K, P_c/a_Pa, C_channel_c/a_mol_m3 are N-vectors; j_A_m2 scalar.
% g/m: explicit geometry/material. ports: air/hyd inlet port structs, or []
% for prescribed channel concentration. num: unchanged Newton settings.
% initial: [] or previous Pl_all(N,8) Pa, C_vap(N,8) mol/m3 and
% lamda_all(N,4) dimensionless. Every cell solves at CURRENT b/ports.
% workers: 0 serial, positive integer uses at most that many workers in an
% existing process pool. Pool creation and thread allocation belong to the
% experiment layer. Missing/too small/thread pool is an explicit error.
% states/checks: N-by-1 cells returned in original cell order. Invalid roots
% remain invalid for the caller to diagnose; thrown solver errors propagate.
% No globals, fallback, equation/tolerance changes, files or printed output.
N=numel(b.T_K); states=cell(N,1); checks=cell(N,1);
validateattributes(workers,{'numeric'},{'scalar','finite','integer','nonnegative'});
if workers>0
    pool=gcp('nocreate');
    assert(~isempty(pool) && isa(pool,'parallel.ProcessPool') && pool.NumWorkers>=workers, ...
        'PEMFCWater:Pool','Create a process pool with at least %d workers before solving.',workers);
    parfor (id=1:N,workers)
        [states{id},checks{id}]=solve_cell(id,b,g,m,ports,num,initial);
    end
else
    for id=1:N
        [states{id},checks{id}]=solve_cell(id,b,g,m,ports,num,initial);
    end
end
end

function [state,check]=solve_cell(id,b,g,m,ports,num,initial)
wb=struct('T_K',b.T_K(id),'j_A_m2',b.j_A_m2, ...
    'P_c_Pa',b.P_c_Pa(id),'P_a_Pa',b.P_a_Pa(id), ...
    'C_channel_c_mol_m3',b.C_channel_c_mol_m3(id), ...
    'C_channel_a_mol_m3',b.C_channel_a_mol_m3(id));
guess=[];
if ~isempty(initial)
    guess=struct('Pl_all',initial.Pl_all(id,:),'C_vap',initial.C_vap(id,:), ...
        'lamda_all',initial.lamda_all(id,:));
end
if isempty(ports)
    [state,check]=pemfc_water_steady(wb,g,m,num,guess);
else
    channel=[pemfc_channel_inlet_from_port('air',ports.air,id,wb.T_K,wb.j_A_m2*g.A_act_m2,m), ...
        pemfc_channel_inlet_from_port('hyd',ports.hyd,id,wb.T_K,wb.j_A_m2*g.A_act_m2,m)];
    [state,check]=pemfc_water_channel_steady(wb,g,m,channel,num,guess);
end
end
