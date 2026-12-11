function pemfc_stage1_legacy_geometry(p)
%PEMFC_STAGE1_LEGACY_GEOMETRY Inject named shared geometry into legacy kernels.
% Input: module parameter subset, scalar counts/area and row geometry vectors
% (m, m2). Side effect: exactly the listed legacy globals. No calculations,
% caches, output or system state. Kept out of public orchestration.
global n A_act n_coolant Lx_gas Lx_co nch_gas nch_co
global width_co height_co width_an height_an width_ca height_ca
n = p.n; A_act = p.A_act;
n_coolant = p.n_coolant;
Lx_gas = p.Lx_gas; Lx_co = p.Lx_co;
nch_gas = p.nch_gas; nch_co = p.nch_co;
width_co = p.width_co; height_co = p.height_co;
width_an = p.width_an; height_an = p.height_an;
width_ca = p.width_ca; height_ca = p.height_ca;
end
