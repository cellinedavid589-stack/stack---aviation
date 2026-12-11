function [state,d]=ccl_life_run_segment(state,f,steps,p,ctx)
%CCL_LIFE_RUN_SEGMENT Advance contiguous original samples, without I/O.
% state: complete one-cell Pt state, gas-to-membrane. f.t_s Nt x 1 s,
% f.U_RHE_V Nt x Nl V (native life order), T_K/RH/pO2_Pa/pH2_Pa Nt x 1.
% steps: contiguous interval indices (each k advances samples k to k+1).
% ctx: integer mission_index, mission_start_life_time_s. Output full state
% and additive diagnostics/events; no reinitialization, regridding or save.
validateattributes(steps,{'numeric'},{'vector','integer','positive'});
assert(all(diff(steps)==1)&&steps(end)<numel(f.t_s),'CCLLife:Segment','Invalid indices.');
assert(size(f.U_RHE_V,1)==numel(f.t_s)&&size(f.U_RHE_V,2)==p.geometry.N, ...
    'CCLLife:SegmentVoltage','Expected Nt-by-Nl voltage.');
before=ccl_life_metrics(state,p); watch=tic;
d=struct('elapsed_s',0,'ECSA_before',before.ECSA_retention,'ECSA_after',NaN, ...
    'limiter_hits',0,'removed_groups',0,'released_mol_Pt',0, ...
    'timing',ccl_life_initialize_cycle_timing_accumulator(),'remove_events',[]);
for k=steps(:).'
    expected=ctx.mission_start_life_time_s+f.t_s(k);
    assert(abs(state.t-expected)<=100*eps(max(1,expected)), ...
        'CCLLife:SegmentTime','State does not match segment start.');
    dt=f.t_s(k+1)-f.t_s(k);
    ps=ccl_life_prepare_aviation_step_params(p,f.T_K(k+1),f.RH(k+1), ...
        f.pO2_Pa(k+1),f.pH2_Pa(k+1),dt/p.numerics.substeps);
    [state,info]=ccl_life_step(state,f.U_RHE_V([k,k+1],:).', ...
        f.T_K(k+1),f.RH(k+1),dt,ps,state.t,struct('voltage_mode','external_layer_linear'));
    d.timing=ccl_life_accumulate_cycle_timing(d.timing,info,ps);
    d.limiter_hits=d.limiter_hits+info.limiter_hits;
    d.removed_groups=d.removed_groups+height(info.remove_events);
    d.released_mol_Pt=d.released_mol_Pt+sum(info.release_mol_Pt);
    events=info.remove_events;
    events.mission_index=repmat(ctx.mission_index,height(events),1);
    events.mission_time_s=events.t_s-ctx.mission_start_life_time_s;
    events.x_from_membrane_m=p.geometry.L-(events.layer_index-.5)*p.geometry.dx;
    if isempty(d.remove_events), d.remove_events=events;
    else, d.remove_events=[d.remove_events;events]; end
end
after=ccl_life_metrics(state,p);
for name={'Pt_mass_retention','mean_diameter','mass_balance_error'}
    d.(name{1})=after.(name{1});
end
d.ECSA_after=after.ECSA_retention; d.elapsed_s=toc(watch);
end
