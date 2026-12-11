function [out,guess] = pemfc_potential_solve(b,w,area,g,k,tr,c,num,guess)
%PEMFC_POTENTIAL_SOLVE Current-controlled isothermal two-phase potential BVP.
% b: scalar struct J_A_m2>=0, T_K, P_a_Pa/P_c_Pa, C_H2_ch/C_O2_ch
% (mol/m3). w: lambda_a/lambda_c scalar or Nseg column, lambda_m scalar;
% s_a/s_c [GDL MPL CL] saturation rows. area.a/.c: scalar or Nseg m^-1.
% g,k,tr,c,num: parameter structs returned by pemfc_potential_parameters.
% g.proton_conductivity_scale: positive effective ionomer conductivity
% multiplier, shared by membrane and CLs; omitted means baseline 1.
% Optional guess: previous returned nodal U/Q/C structs; used only as a
% starting point. Every call recomputes material coefficients and residuals.
% Outputs out: full nodal CL phases (V, RHE U), midpoint reaction/oxygen,
% membrane/external electronic fields, V_cell_V and conservation diagnostics.
% guess: converged start states for later calls, not a physical time state.
% Throws PEMFCPotential:* on invalid inputs, infeasible gas or nonconvergence;
% never substitutes acosh or clips a physical concentration/potential.
% Core has no global/persistent state, disk I/O, printing or plotting.
if nargin<9, guess=[]; end
validateattributes(b.J_A_m2,{'double'},{'scalar','real','finite','nonnegative'});
for name={'T_K','P_a_Pa','P_c_Pa','C_H2_ch','C_O2_ch'}
    validateattributes(b.(name{1}),{'double'},{'scalar','real','finite','positive'});
end
validateattributes(w.lambda_m,{'double'},{'scalar','real','finite','positive'});
for name={'s_a','s_c'}
    validateattributes(w.(name{1}),{'double'},{'numel',3,'real','finite','>=',0,'<',1});
end
J=b.J_A_m2; T=b.T_K;
xa=grid(num.x_a_m,num.N_a,g.L_a_m); xc=grid(num.x_c_m,num.N_c,g.L_c_m);
pa=properties('a',xa,b,w,area.a,g,k,tr,c);
pc=properties('c',xc,b,w,area.c,g,k,tr,c);
if sum(pa.apt.*pa.dx)<=0 || sum(pc.apt.*pc.dx)<=0
    error('PEMFCPotential:InactiveElectrode','Each electrode needs nonzero Pt area.');
end
ga=[]; gc=[];
if isstruct(guess) && isfield(guess,'a') && isfield(guess,'c')
    ga=guess.a; gc=guess.c;
end
[a,ga]=electrode('a',pa,b,k,c,num,ga);
[d,gc]=electrode('c',pc,b,k,c,num,gc);
kapm=conductivity(T,w.lambda_m,g);
if kapm<=0, error('PEMFCPotential:Conductivity','Nonpositive membrane conductivity.'); end
Rm=g.L_mem_m/kapm;
a.phi_s_V=a.U_RHE_V(1)+[0;cumsum(a.Q_mid_A_m2.*pa.dx./pa.sigma)];
a.phi_p_V=[0;cumsum((J-a.Q_mid_A_m2).*pa.dx./pa.kappa)];
d.phi_s_V=d.U_RHE_V(1)-J*Rm-[0;cumsum(d.Q_mid_A_m2.*pc.dx./pc.sigma)];
d.phi_p_V=-J*Rm-[0;cumsum((J-d.Q_mid_A_m2).*pc.dx./pc.kappa)];
offset=a.phi_s_V(end)+J*pa.R_external_e;
V=d.phi_s_V(end)-J*pc.R_external_e-offset;
a.phi_s_V=a.phi_s_V-offset; a.phi_p_V=a.phi_p_V-offset;
d.phi_s_V=d.phi_s_V-offset; d.phi_p_V=d.phi_p_V-offset;
out.V_cell_V=V; out.anode=a; out.cathode=d;
out.membrane=struct('x_m',[0;g.L_mem_m], ...
    'phi_p_V',[-offset;-offset-J*Rm],'i_p_A_m2',J, ...
    'conductivity_S_m',kapm,'joule_W_m3',J^2/kapm);
out.anode_external=external(a.phi_s_V(end),J,g,pa,1);
out.cathode_external=external(d.phi_s_V(end),J,g,pc,-1);
joule=a.joule_W_m2+d.joule_W_m2+J^2*(Rm+pa.R_external_e+pc.R_external_e);
work=sum(d.U_mid_RHE_V.*d.q_A_m3.*pc.dx)-sum(a.U_mid_RHE_V.*a.q_A_m3.*pa.dx);
out.diagnostics=struct('converged',true,'iterations_a',a.iterations, ...
    'iterations_c',d.iterations,'residual_inf',max(a.residual_inf,d.residual_inf), ...
    'charge_error_A_m2',max(abs([sum(a.q_A_m3.*pa.dx)-J,sum(d.q_A_m3.*pc.dx)-J])), ...
    'power_error_W_m2',work-joule-J*V, ...
    'phase_identity_error_V',max(abs([a.phi_s_V-a.phi_p_V-a.U_RHE_V; ...
    d.phi_s_V-d.phi_p_V-d.U_RHE_V])), ...
    'U_c_span_V',max(d.U_RHE_V)-min(d.U_RHE_V));
out.U_c_mean_RHE_V=sum(d.U_mid_RHE_V.*pc.dx)/g.L_c_m;
out.U_c_area_mean_RHE_V=sum(d.U_mid_RHE_V.*pc.apt.*pc.dx)/sum(pc.apt.*pc.dx);
out.U_c_min_RHE_V=min(d.U_RHE_V); out.U_c_max_RHE_V=max(d.U_RHE_V);
out.model_version=g.version;
guess=struct('a',ga,'c',gc);
end

function x=grid(x,N,L)
if isempty(x), x=linspace(0,L,N+1)'; else, x=x(:); end
if numel(x)<2 || any(~isfinite(x)) || x(1)~=0 || abs(x(end)-L)>eps(L)*8 || any(diff(x)<=0)
    error('PEMFCPotential:Grid','Grid must increase from zero to CL thickness.');
end
end

function p=properties(side,x,b,w,apt,g,k,tr,c)
N=numel(x)-1; T=b.T_K;
p.x=x; p.dx=diff(x); p.apt=expand(apt,N,'Pt area');
if any(p.apt<0), error('PEMFCPotential:Area','Pt area must be nonnegative.'); end
if side=='a'
    ion=g.ionomer_a; lam=expand(w.lambda_a,N,'lambda_a'); sat=w.s_a(:)';
    P=b.P_a_Pa; Dref=tr.D_H_ref_m2_s; ch=b.C_H2_ch; p.n=2; p.sign=-1;
else
    ion=g.ionomer_c; lam=expand(w.lambda_c,N,'lambda_c'); sat=w.s_c(:)';
    P=b.P_c_Pa; Dref=tr.D_O_ref_m2_s; ch=b.C_O2_ch; p.n=4; p.sign=1;
end
p.kappa=ion^1.5*conductivity(T,lam,g);
p.sigma=g.sigma_bulk_S_m(3)*(1-g.porosity(3)-ion)^1.5;
if any(p.kappa<=0) || ~isreal(p.sigma) || p.sigma<=0
    error('PEMFCPotential:Conductivity','Nonpositive or invalid effective conductivity.');
end
Dgas=Dref*(T/tr.T_diff_ref_K)^tr.diff_exponent*c.p_ref_Pa/P;
Deff=Dgas*(g.porosity.*(1-sat)).^tr.bruggeman;
p.D=Deff(3)*ones(N,1);
p.Cb=ch-b.J_A_m2/(p.n*c.F)*(tr.dh_m/(tr.Sh*Dgas) ...
    +g.L_gdl_m/Deff(1)+g.L_mpl_m/Deff(2));
if p.Cb<=0
    error('PEMFCPotential:GasBoundary','Nonpositive %s CL gas-side concentration (%g mol/m3).',side,p.Cb);
end
sigmaExt=g.sigma_bulk_S_m(1:2).*(1-g.porosity(1:2)).^1.5;
p.R_mpl=g.L_mpl_m/sigmaExt(2); p.R_gdl=g.L_gdl_m/sigmaExt(1);
p.R_external_e=p.R_mpl+p.R_gdl;
p.rho=tr.rho_loc_ref_s_m*k.T_ref_K*permeability(k.T_ref_K,tr.lambda_ref,g,tr,c) ...
    ./(T*permeability(T,lam,g,tr,c));
end

function v=expand(v,N,label)
if isscalar(v), v=repmat(v,N,1); else, v=v(:); end
if numel(v)~=N || ~isreal(v) || any(~isfinite(v))
    error('PEMFCPotential:Shape','%s must be finite scalar or one value per segment.',label);
end
end

function v=conductivity(T,lam,g)
scale=1;
if isfield(g,'proton_conductivity_scale'), scale=g.proton_conductivity_scale; end
validateattributes(scale,{'double'},{'scalar','real','finite','positive'});
v=scale*(.5139*lam-.326)*exp(1268*(1/303.15-1/T));
end

function pi=permeability(T,lam,g,tr,c)
v=tr.V_water_m3_mol*lam./(tr.V_water_m3_mol*lam+g.EW_kg_mol/g.rho_ion_kg_m3);
pi=tr.p_dry*exp(-tr.E_dry_J_mol/(c.R*T))+v*tr.p_wet*exp(-tr.E_wet_J_mol/(c.R*T));
end

function [o,guess]=electrode(side,p,b,k,c,num,guess)
N=numel(p.dx); m=N+1; J=b.J_A_m2; T=b.T_K;
rows=repelem((1:N)',2); cols=reshape([(1:N)' (2:m)']',[],1);
D=sparse(rows,cols,repmat([-1;1],N,1),N,m);
A=sparse(rows,cols,.5*ones(2*N,1),N,m);
us=num.U_scale_V; qs=max(J,num.min_current_scale_A_m2);
cs=max(p.Cb,num.min_concentration_scale_mol_m3);
validGuess=isstruct(guess) && isfield(guess,'x_m') && isequal(guess.x_m,p.x) ...
    && numel(guess.C)==m && all(isfinite([guess.U;guess.Q;guess.C])) && all(guess.C>0);
if J==0
    C=p.Cb*ones(m,1); Q=zeros(m,1);
    if side=='a', U=-c.R*T/(2*c.F)*log(c.R*T*p.Cb/c.p_ref_Pa)*ones(m,1);
    else, U=(k.E0_298_V+k.dE0_dT_V_K*(T-298.15)+c.R*T/(4*c.F)*log(c.R*T*p.Cb/c.p_ref_Pa))*ones(m,1); end
elseif validGuess
    U=guess.U; Q=guess.Q; C=guess.C;
else
    Q=J*p.x/p.x(end);
    drop=p.dx.*(A*Q)./(p.n*c.F*p.D);
    C=p.Cb-sum(drop)+[0;cumsum(drop)];
    if any(C<=0), C=p.Cb*ones(m,1); end % positive initial guess only
    lo=-1; hi=2;
    for i=1:64
        mid=(lo+hi)/2;
        q=pemfc_potential_reaction(side,mid*ones(N,1),A*C,T,p.apt,p.rho,k,c);
        low=sum(q.*p.dx)<J;
        if low==(side=='a'), lo=mid; else, hi=mid; end
    end
    z=p.x/p.x(end);
    shape=p.sign*J*p.x(end)*((z-z.^2/2-1/3)/mean(p.kappa)-(z.^2/2-1/6)/p.sigma);
    U=(lo+hi)/2+shape;
end
y=[U/us;Q/qs;C/cs];
for iter=0:num.max_iter
    [res,jac]=system(y,true);
    normR=max(abs(res));
    if all(isfinite(res)) && normR<=num.residual_tol, break; end
    if iter==num.max_iter || any(~isfinite(res)) || any(~isfinite(nonzeros(jac)))
        error('PEMFCPotential:Nonconvergence','%s Newton residual %g after %d iterations.',side,normR,iter);
    end
    dy=-(jac\res); step=1; accepted=false;
    for bt=1:num.max_backtrack
        trial=y+step*dy;
        if all(trial(2*m+1:3*m)>0) && all(isfinite(trial))
            rr=system(trial,false);
            if all(isfinite(rr)) && norm(rr,inf)<normR
                y=trial; accepted=true; break;
            end
        end
        step=step/2;
    end
    if ~accepted
        error('PEMFCPotential:LineSearch','%s positive Newton step failed at residual %g.',side,normR);
    end
end
U=y(1:m)*us; Q=y(m+1:2*m)*qs; C=y(2*m+1:3*m)*cs;
[q,~,~,aux]=pemfc_potential_reaction(side,A*U,A*C,T,p.apt,p.rho,k,c);
o=struct('x_m',p.x,'x_mid_m',.5*(p.x(1:end-1)+p.x(2:end)), ...
    'U_RHE_V',U,'U_mid_RHE_V',A*U,'Q_A_m2',Q,'Q_mid_A_m2',A*Q, ...
    'C_g_mol_m3',C,'C_g_mid_mol_m3',A*C,'q_A_m3',q, ...
    'C_Pt_mol_m3',aux.C_Pt_mol_m3,'C_hat_Pt_mol_m3',aux.C_hat_mol_m3, ...
    'E_eq_V',aux.E_eq_V,'eta_V',aux.eta_V,'theta_perf',aux.theta, ...
    'a_Pt_m_inv',p.apt,'rho_local_s_m',p.rho,'iterations',iter,'residual_inf',normR);
o.joule_W_m3=(A*Q).^2/p.sigma+(J-A*Q).^2./p.kappa;
o.joule_W_m2=sum(o.joule_W_m3.*p.dx);
o.activation_heat_W_m3=-p.sign*q.*aux.eta_V;
o.charge_segment_error_A_m2=D*Q-p.dx.*q;
guess=struct('x_m',p.x,'U',U,'Q',Q,'C',C);

    function [r,M]=system(z,needJac)
        uu=z(1:m)*us; qq=z(m+1:2*m)*qs; cc=z(2*m+1:3*m)*cs;
        [rate,rateU,rateC]=pemfc_potential_reaction(side,A*uu,A*cc,T,p.apt,p.rho,k,c);
        up=p.sign*((J-A*qq)./p.kappa-(A*qq)/p.sigma);
        r=[(D*uu-p.dx.*up)/us;(D*qq-p.dx.*rate)/qs; ...
            (D*cc-p.dx.*(A*qq)./(p.n*c.F*p.D))/cs; ...
            qq(1)/qs;(qq(end)-J)/qs;(cc(end)-p.Cb)/cs];
        if ~needJac, M=[]; return; end
        Z=sparse(N,m);
        uq=spdiags(p.dx*p.sign.*(1./p.kappa+1/p.sigma)*qs/us,0,N,N)*A;
        qu=-spdiags(p.dx.*rateU*us/qs,0,N,N)*A;
        qc=-spdiags(p.dx.*rateC*cs/qs,0,N,N)*A;
        cq=-spdiags(p.dx./(p.n*c.F*p.D)*qs/cs,0,N,N)*A;
        BC=sparse([1 2 3],[m+1 2*m 3*m],[1 1 1],3,3*m);
        M=[D uq Z;qu D qc;Z cq D;BC];
    end
end

function e=external(phi,J,g,p,sgn)
e=struct('x_from_CL_m',[0;g.L_mpl_m;g.L_mpl_m+g.L_gdl_m], ...
    'phi_s_V',phi+sgn*J*[0;p.R_mpl;p.R_external_e], ...
    'i_s_local_A_m2',-sgn*J);
end
