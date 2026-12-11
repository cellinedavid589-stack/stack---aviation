function [res,s,a]=probe_supersaturation_residual(x,b,g,m,alpha)
%PROBE_SUPERSATURATION_RESIDUAL Diagnostic scaling of channel boundary sinks.
% x,b,g,m: same explicit SI inputs as pemfc_water_flux_residual.
% alpha: 1x2 double, dimensionless cathode/anode factors on Q_channel only.
% res: 16x1 scaled test-equation residual; s: unchanged state reconstruction;
% a: test-equation audit, raw channel term and original equation residual.
% No global state, files, output or production parameter changes. alpha=1
% recovers the production equations. alpha=0 is a diagnostic intervention,
% not a complete channel condensation model; see human read/57_*.md.
[res,s,a]=pemfc_water_flux_residual(x,b,g,m);
a.production_residual=res;
a.raw_channel_phase_correction_mol_m2_s=a.channel_phase_correction_mol_m2_s;
delta=(alpha(:).'-1).*a.channel_phase_correction_mol_m2_s;
res(11:12)=res(11:12)+delta.'/a.flux_scale_mol_m2_s;
a.vapor_out_mol_m2_s=a.vapor_out_mol_m2_s+delta;
a.vapor_balance_mol_m2_s=a.vapor_balance_mol_m2_s+delta;
a.total_balance_mol_m2_s=a.total_balance_mol_m2_s+sum(delta);
a.channel_phase_correction_mol_m2_s=alpha(:).'.*a.raw_channel_phase_correction_mol_m2_s;
a.channel_factor_c_a=alpha(:).';
a.effective_inlet_C_mol_m3=[b.C_in_c_mol_m3 b.C_in_a_mol_m3] ...
    -a.channel_phase_correction_mol_m2_s./a.vapor_exchange_coefficient_m_s;
end
