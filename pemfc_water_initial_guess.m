function [x0,lb,ub,cs]=pemfc_water_initial_guess(b,m,initial)
%PEMFC_WATER_INITIAL_GUESS Numerical seed/search guards for local water.
% b/m: explicit SI water boundary/material. initial: accepted/trial water
% state or []; no state is reused without solving. Outputs x0/lb/ub are
% 16x1 dimensionless scaled coordinates; cs is mol/m3.
% Cold vapor follows prescribed gas concentration; lambda starts from its
% sorption equilibrium. 1.1/24 limits apply ONLY to the numerical seed.
% Original physical equation and accepted-domain checks are unchanged.
T=b.T_K; Tc=T-273.15;
cs=m.P_ref_Pa*10^(1.4454e-7*Tc^3-9.1837e-5*Tc^2+.02953*Tc-2.1794)/(m.R_J_mol_K*T);
base=[repmat(b.P_c_Pa,1,4) repmat(b.P_a_Pa,1,4)];
if isempty(initial)
    bulk=[b.C_channel_c_mol_m3 b.C_channel_a_mol_m3];
    eq=min(max(pemfc_water_sorption(min(bulk/cs,1)),1.1),24);
    initial=struct('Pl_all',base,'C_vap',[repmat(bulk(1),1,4) repmat(bulk(2),1,4)], ...
        'lamda_all',[eq(1) eq(1) eq(2) eq(2)]);
end
x0=[(initial.Pl_all(2:7)-base(2:7))/1e4,initial.C_vap([2 3 4 6 7 8])/cs,initial.lamda_all/10].';
lb=[(1-base(2:7))/1e4,ones(1,6)*1e-8,ones(1,4)*.01].';
ub=[ones(1,6),ones(1,6)*10,ones(1,4)*3].';
x0=min(max(x0,lb+1e-10),ub-1e-10);
end
