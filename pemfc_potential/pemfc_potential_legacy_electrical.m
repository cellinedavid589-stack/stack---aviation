function o=pemfc_potential_legacy_electrical(b,w,ecsa)
%PEMFC_POTENTIAL_LEGACY_ELECTRICAL Frozen-water replay of old Output_V algebra.
% Comparison-only reference, copied from current Output_V concentration,
% acosh, conductivity, Nernst and ohmic expressions. It is NOT the new model.
% b.J_A_m2 scalar; T_K/P_*_inlet/C_*_ch are Ncell columns in SI. w.lambda_*
% Ncell columns, w.s_a/s_c Ncell-by-3 [GDL MPL CL]; ecsa Ncell column.
% Outputs Ncell columns: voltage, old representative U, losses and gas C.
% No state advance, globals, I/O. Benchmark verifies against real Output_V.
R=8.314; F=96487; P0=101325; J=b.J_A_m2; T=b.T_K(:);
L=[195e-6 20e-6 10e-6 50.8e-6]; por=[.6 .4 .3];
sig=[7000*.4^1.5 5000*.6^1.5 5000*.45^1.5 5000*.4^1.5];
kap0=@(lambda) (.5139*lambda-.326).*exp(1268*(1/303.15-1./T));
ka=.25^1.5*kap0(w.lambda_a); kc=.3^1.5*kap0(w.lambda_c); km=kap0(w.lambda_m);
DH=1.055e-4*(T/333.15).^1.5; DO=2.652e-5*(T/333.15).^1.5;
if J>17000
    correction=1.5*(1+(J-15000)/12000); DH=DH/correction; DO=DO/correction;
end
Da=DH.*(por.*(1-w.s_a)).^1.5;
Dc=DO.*(por.*(1-w.s_c)).^[1.5 2 2.5];
CH=b.C_H2_ch-J/(2*F)*(4.45e-4./(4.86*DH)+L(1)./Da(:,1)+L(2)./Da(:,2)+L(3)./(4*Da(:,3)));
CO=b.C_O2_ch-J/(4*F)*(4.45e-4./(4.86*DO)+L(1)./Dc(:,1)+L(2)./Dc(:,2)+L(3)./(4*Dc(:,3)));
o.C_H2_gas=CH; o.C_O2_gas=CO;
if J<5000, CH=CH/1.3^((5000-J)/1000); CO=CO/1.5^((5000-J)/1000); end
CH=max(CH,0); CO=max(CO,0); % intentional exact legacy policy
ja=4.5e7*exp(-1400*(1./T-1/353.15));
jc=120*exp(-7900*(1./T-1/353.15)).*ecsa;
da=4*(1-w.s_a(:,3)).*ka.*(sig(3)+ka)/sig(3).*R.*T/F.*ja.*sqrt(CH/56.4);
dc=4*(1-w.s_c(:,3)).*kc.*(sig(4)+kc)/sig(4).*R.*T/(2*F).*jc.*CO/8.583;
o.eta_a_V=R*T/F.*acosh(1+J^2./da);
o.eta_c_V=R*T/(2*F).*acosh(1+J^2./dc);
o.ohm_V=J*(2*L(1)/sig(1)+2*L(2)/sig(2)+.5*L(3)/sig(3)+.5*L(3)/sig(4) ...
    +.5*L(3)./ka+.5*L(3)./kc+L(4)./km);
o.E_cell_V=1.229-.846e-3*(T-298.15)+R*T/(2*F) ...
    .*(log(b.p_H2_inlet_Pa/P0)+.5*log(b.p_O2_inlet_Pa/P0));
o.V_cell_V=o.E_cell_V-o.eta_a_V-o.eta_c_V-o.ohm_V;
o.U_old_V=o.E_cell_V-o.eta_c_V;
end
