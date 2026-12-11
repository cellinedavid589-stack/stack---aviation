function [q,qU,qC,aux] = pemfc_potential_reaction(side,U,C,T,apt,rho,k,c)
%PEMFC_POTENTIAL_REACTION Local HOR/ORR and analytic partial derivatives.
% side: 'a' or 'c'; U (V vs RHE), gas C (mol/m3), apt (m^-1), rho
% (Pt-area gas-equivalent s/m): compatible real column arrays or scalars.
% T is scalar K; k/c from parameters. Caller validates physical inputs.
% Outputs q (A/m3), qU (A/m3/V), qC (A m3/mol/m3), and aux containing
% dissolved C_Pt_mol_m3, gas-equivalent C_hat_mol_m3, equilibrium E_eq_V,
% signed eta_V and performance theta. No state update or I/O.
% Negative net q is retained for thermodynamic closure, not clipped.
if strcmp(side,'a')
    activity = c.R*T*C/c.p_ref_Pa;
    Eeq = -c.R*T/(2*c.F)*log(activity);
    B = 2*c.F/(c.R*T);
    exchange = apt*k.i0_a_A_m2Pt*exp(-k.b_a_K*(1/T-1/k.T_ref_K)) ...
        .*sqrt((c.R*T/k.H_H_Pa_m3_mol)*C/k.C_H_ref_mol_m3);
    forward = exp(k.alpha_a*B*(U-Eeq));
    reverse = exp(-(1-k.alpha_a)*B*(U-Eeq));
    q = exchange.*(forward-reverse);
    qU = exchange.*B.*(k.alpha_a*forward+(1-k.alpha_a)*reverse);
    % d eta / d C = 1/(B*C), and exchange is proportional to sqrt(C).
    qC = exchange./C.*((.5+k.alpha_a)*forward+(.5-k.alpha_a)*reverse);
    aux.C_hat_mol_m3 = C;
    aux.C_Pt_mol_m3 = c.R*T/k.H_H_Pa_m3_mol*C;
    aux.theta = zeros(size(q));
elseif strcmp(side,'c')
    z = k.theta_slope_V_inv*(U-k.theta_center_V);
    % Stable logistic/open-site fractions: neither exp(z) nor exp(-z)
    % is evaluated with a positive argument.
    theta = zeros(size(z)); open = theta;
    hi = z>=0; e = exp(-z(hi)); theta(hi)=1./(1+e); open(hi)=e./(1+e);
    e=exp(z(~hi)); theta(~hi)=e./(1+e); open(~hi)=1./(1+e);
    g = open.*exp(-k.omega_J_mol*theta/(c.R*T));
    dlogg = -k.theta_slope_V_inv*theta ...
        -k.omega_J_mol/(c.R*T)*k.theta_slope_V_inv*theta.*open;
    E0 = k.E0_298_V+k.dE0_dT_V_K*(T-298.15);
    B = 4*c.F/(c.R*T);
    base = k.i0_c_A_m2Pt*exp(-k.b_c_K*(1/T-1/k.T_ref_K)) ...
        *(c.p_ref_Pa/k.H_O_Pa_m3_mol)/k.C_O_ref_mol_m3;
    f = base*g.*exp(-k.alpha_c*B*(U-E0))*c.R*T/c.p_ref_Pa;
    r = base*g.*exp((1-k.alpha_c)*B*(U-E0));
    d = 1+rho.*f/(4*c.F); b=f.*C-r;
    q = apt.*b./d;
    fp=f.*(dlogg-k.alpha_c*B); rp=r.*(dlogg+(1-k.alpha_c)*B);
    qU=apt.*((fp.*C-rp).*d-b.*rho.*fp/(4*c.F))./d.^2;
    qC=apt.*f./d;
    aux.C_hat_mol_m3=(C+rho.*r/(4*c.F))./d;
    aux.C_Pt_mol_m3=c.R*T/k.H_O_Pa_m3_mol*aux.C_hat_mol_m3;
    Eeq=E0+c.R*T/(4*c.F)*log(c.R*T*aux.C_hat_mol_m3/c.p_ref_Pa);
    aux.theta=theta;
    aux.C_Pt_mol_m3((apt+zeros(size(q)))==0)=NaN;
else
    error('PEMFCPotential:Side','side must be a or c.');
end
aux.E_eq_V=Eeq;
aux.eta_V=U-Eeq;
end
