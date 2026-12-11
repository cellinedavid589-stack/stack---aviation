function [out,cache,diagnostics,timing] = pemfc_stage1_legacy_performance(in,p,numerics,cache,electrical_solver)
%PEMFC_STAGE1_LEGACY_PERFORMANCE Explicit port to the legacy Output_V kernel.
% Water-source/flux-solver repair is documented in human read/45.
% in: j_A_m2 scalar, T_rep_K/ECSA_factor N-by-1, air/hyd P_pre_abs_Pa
% and stoich_cell N-by-1, RH_in scalar, phase and t_eval_s labels.
% p: n, A_act(m2). numerics: original Output_V options and verbose_timing.
% cache: previous raw Output_V_cache or [] for cold start; returned unchanged
% in meaning. out: N-by-1 V_cell_V, ccl and raw diagnostics. Errors propagate;
% old finite/nonconverged warnings retain their policy and identifiers.
% Optional callback replaces electrical equations within the water wrapper.
if nargin<5, electrical_solver=[]; end
global n A_act i_current RH_cathode RH_anode Stoich_air Stoich_hyd
global P_inlet_air P_inlet_hyd P_in_c P_in_a ECSA_factor_cell
global Output_V_options Output_V_cache Output_V_timing Output_V_timing_verbose
global Output_V_internal_diagnostics
n = p.n; A_act = p.A_act; i_current = in.j_A_m2;
RH_cathode = in.air.RH_in; RH_anode = in.hyd.RH_in;
Stoich_air = in.air.stoich_cell; Stoich_hyd = in.hyd.stoich_cell;
P_inlet_air = in.air.P_pre_abs_Pa; P_inlet_hyd = in.hyd.P_pre_abs_Pa;
P_in_c = P_inlet_air/101325.0; P_in_a = P_inlet_hyd/101325.0;
ECSA_factor_cell = in.ECSA_factor(:);
Output_V_options = numerics;
Output_V_timing_verbose = numerics.verbose_timing;
Output_V_cache = cache;
% The cumulative timing global is diagnostic only. Each public call returns
% its own record; the runner owns accumulation, not the performance cache.
Output_V_timing = [];
inlet=[];
if isfield(in.air,'composition')
    inlet=struct('mode','unified_composition','air',in.air,'hyd',in.hyd);
else
    inlet=struct('mode','legacy_rh','air',in.air,'hyd',in.hyd);
    ps=pemfc_stage1_saturation_pressure(in.T_rep_K(:));
    inlet.air.p_water_Pa=in.air.RH_in*ps;
    inlet.hyd.p_water_Pa=in.hyd.RH_in*ps;
    inlet.air.p_reactant_Pa=.21*(in.air.P_pre_abs_Pa-inlet.air.p_water_Pa);
    inlet.hyd.p_reactant_Pa=in.hyd.P_pre_abs_Pa-inlet.hyd.p_water_Pa;
end
lastwarn('');
water_parameters=struct();
if isfield(p,'water_geometry')
    water_parameters=struct('geometry',p.water_geometry,'material',p.water_material);
else
    [water_parameters.geometry,water_parameters.material]=pemfc_water_parameters(p.A_act);
end
water_parameters.channel_model='well_mixed_equilibrium';
if isfield(p,'water_channel_model'), water_parameters.channel_model=p.water_channel_model; end
out.V_cell_V = Output_V(in.T_rep_K(:),inlet,electrical_solver,water_parameters);
timing = Output_V_timing.last_call;
out.internal_diagnostics = Output_V_internal_diagnostics;
cache = Output_V_cache;
diagnostics = validate_transient_output_v_result(out.V_cell_V, ...
    out.internal_diagnostics,timing,in.context_label);
[diagnostics.warning_message,diagnostics.warning_id]=lastwarn;
out.ccl = get_output_v_ccl_snapshot(out.internal_diagnostics,n);
out.phase = in.phase; out.t_eval_s = in.t_eval_s;
end
