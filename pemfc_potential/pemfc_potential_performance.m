function [out,cache,diagnostics,timing]=pemfc_potential_performance(in,p,numerics,cache)
%PEMFC_POTENTIAL_PERFORMANCE Couple legacy water states to local potential.
% in: stage1 SI boundary and in.health with N x Nl layer area retention;
% ECSA_factor is a derived N x 1 report, never a second area multiplier.
% p: n, A_act and potential constants/geometry/kinetics/transport/area;
% numerics.potential: BVP settings. cache: own water + field initial guesses.
% Returns stage1 V/ccl/diagnostics/timing and updated cache. No time advance,
% globals, saving or printing here. Legacy globals stay within its adapter.
% Water defaults to flux_steady; failed water roots/BVP solves throw.
if ~isfield(numerics,'water_solver'), numerics.water_solver='flux_steady'; end
watch=tic; water_cache=[]; guesses=cell(p.n,1);
if isstruct(cache) && isfield(cache,'field_guesses') && numel(cache.field_guesses)==p.n
    guesses=cache.field_guesses; water_cache=cache.water;
end
[out,water_cache,diagnostics,timing]=pemfc_stage1_legacy_performance( ...
    in,p,numerics,water_cache,@evaluate);
cache=struct('model','potential_field','water',water_cache,'field_guesses',{guesses}, ...
    'health',in.health); % guesses only; every call recomputes the field
timing.total=toc(watch);
diagnostics.electrical_model='potential_field';
diagnostics.field_converged=out.internal_diagnostics.potential.converged;
diagnostics.valid=diagnostics.valid && diagnostics.field_converged;
    function e=evaluate(b,w)
        [e,guesses]=pemfc_potential_batch(b,w,in.health,p.potential,numerics.potential,guesses);
    end
end
