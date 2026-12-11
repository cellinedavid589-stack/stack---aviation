function [CV_V,T_max,Outpower_net,Lamda_min,S_max,Q_cathode_in,eff_ac,state,hist] = Pemfc_process_transient_v1( ...
    I_test,P_cathode,P_anode,Q_coolant,RH_c,RH_a,ST_air,ST_hyd,t_end,dt,options)
%PEMFC_PROCESS_TRANSIENT_V1 Original public ports with stage1/legacy routing.
% Inputs: j A/m2; P Pa(abs); coolant L/min at this legacy boundary; RH/ST
% dimensionless; end/dt seconds; scalar options. Returns the original seven
% metrics (CV percent, Tmax degC, power W, flow kg/s) plus state/hist.
% The mixed/cached_fast/steady_output_t or shared_mean3 branch, electrochem on and
% compressor/post off, uses the explicit stage1 shell. Other configurations
% retain the independently callable original driver and original behavior.
% No globals, model formulas, saving or new convergence criteria here.
% potential_field forwards full layer health and throws if routing is
% unsupported. New layer coupling has a 350-cell 2 s software probe;
% this does not establish full-flight or lifetime validation.
if nargin < 11 || isempty(options), options = struct(); end
if nargin < 10 || isempty(dt), dt = 1e-3; end
if nargin < 9 || isempty(t_end), t_end = dt; end
[~,~,resolved] = pemfc_stage1_parameters(options);
use_stage1 = resolved.enable_electrochem && ~resolved.enable_compressor ...
    && ~resolved.enable_post_output && ismember(lower(resolved.thermal_model),{'steady_output_t','shared_mean3'}) ...
    && strcmpi(resolved.output_v_mode,'cached_fast') ...
    && strcmp(resolved.air_boundary_mode,'mixed') && strcmp(resolved.hyd_boundary_mode,'mixed');
if strcmp(resolved.performance_model,'potential_field') && ~use_stage1
    error('PEMFCPotential:Route','Requested potential_field is unsupported by this configuration.');
end
if use_stage1
    driver = @Pemfc_process_stage1_v1; route = 'stage1';
else
    driver = @Pemfc_process_transient_legacy_v1; route = 'legacy_unmigrated_configuration';
end
[CV_V,T_max,Outpower_net,Lamda_min,S_max,Q_cathode_in,eff_ac,state,hist] = driver( ...
    I_test,P_cathode,P_anode,Q_coolant,RH_c,RH_a,ST_air,ST_hyd,t_end,dt,options);
state.execution_path = route;
end
