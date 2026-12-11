function [res,s,a]=pemfc_water_flux_residual(x,b,g,m,full_audit)
%PEMFC_WATER_FLUX_RESIDUAL Explicit steady water equations, no global state.
% x: 16x1 double, [six liquid pressure offsets /1e4 Pa; six vapor layer
% concentrations /Csat; four ionomer interface lambda /10]. Pressure order
% is cathode outer->membrane, anode membrane->outer; vapor order is
% cathode GDL/MPL/CL then anode GDL/MPL/CL. b fields: T_K, j_A_m2,
% P_c_Pa, P_a_Pa, C_channel_c_mol_m3, C_channel_a_mol_m3 (SI scalars).
% T_K is the prescribed isothermal MEA/film temperature. Channel C is a
% prescribed local gas concentration, not an automatic inlet/outlet map.
% g: L_m(1x4 GDL/MPL/CL/PEM), porosity(1x3), A_exchange_c/a_m2,
% A_act_m2, dh_m. Flow cross-section is not a mass-transfer area.
% m: constants and material coefficients; see Output_V explicit port.
% res: 16x1 local flux residuals / max(j/(2F),1e-3 mol/m2/s).
% s: original water state arrays (one cell). a: phase/boundary flux audit.
% Optional full_audit=false returns only exchange fluxes/scaling needed by
% the coupled channel residual; it does not change any solved equation.
% Mature counter=3501 equations, with the user-approved lambda=4 diffusion
% endpoint approximation (document 55) and wall-only vapor boundary (59).
% Channel condensation belongs to the separate channel balance; porous
% layer phase changes remain here. Vapor/liquid outputs point toward gas.
% Intermediate trial values may be outside physical bounds. No clipping of
% residuals or substitution of valid states; caller checks final domain.
x=x(:).'; T=b.T_K; L=g.L_m(1:3); lc=L(3); lm=g.L_m(4);
Tc=T-273.15; ps=m.P_ref_Pa*10^(1.4454e-7*Tc^3-9.1837e-5*Tc^2+.02953*Tc-2.1794);
cs=ps/(m.R_J_mol_K*T); mu=2.414e-5*10^(247.8/(T-140));
base=[repmat(b.P_c_Pa,1,4),repmat(b.P_a_Pa,1,4)];
s.Pl_all=base; s.Pl_all(2:7)=base(2:7)+1e4*x(1:6);
s.C_vap=[b.C_channel_c_mol_m3,cs*x(7:9),b.C_channel_a_mol_m3,cs*x(10:12)];
s.lamda_all=10*x(13:16);
s.lamda=min(max(.5*(s.lamda_all(1:3)+s.lamda_all(2:4)),1),25);
s.s_c=saturation(s.Pl_all(1:4),b.P_c_Pa,T,g,m);
s.s_a=saturation(s.Pl_all([8 7 6 5]),b.P_a_Pa,T,g,m);
s.T_all=repmat(T,1,6);
sat=[0,s.s_c(1:3),0,s.s_a(1:3)]; por=[1,g.porosity,1,g.porosity];
svl=m.k_evap_s*por.*sat.*(s.C_vap-cs);
cond=s.C_vap>cs;
svl(cond)=m.k_cond_s*por(cond).*(1-sat(cond)).*(s.C_vap(cond)-cs);
svl([1 5])=0; % Channel control volumes are outside the local MEA balance.
act=min(s.C_vap([4 8])/cs,1)+2*[s.s_c(3),s.s_a(3)];
eq=pemfc_water_sorption(act); beta=m.rho_ionomer_kg_m3/m.EW_kg_mol;
svm=m.k_sorption_s*beta*(eq-s.lamda([1 3]));
D=pemfc_water_diffusivity(s.lamda,T);
hyd=m.K_mem_m2/mu*m.rho_l_kg_m3/m.M_water_kg_mol/lm*(s.Pl_all(4)-s.Pl_all(5));
drag=2.5*s.lamda(3)/22*b.j_A_m2/m.F_C_mol;
fc=beta*D(1)/lc*(s.lamda_all(1)-s.lamda_all(2));
fm=beta*D(2)/lm*(s.lamda_all(2)-s.lamda_all(3));
fa=beta*D(3)/lc*(s.lamda_all(4)-s.lamda_all(3));
rd=[fc-.5*svm(1)*lc,fc-fm+.5*svm(1)*lc-hyd+drag, ...
    fm+fa+.5*svm(2)*lc+hyd-drag,fa-.5*svm(2)*lc];
gen=b.j_A_m2/(2*m.F_C_mol);
glc=m.K_porous_m2.*max(s.s_c(1:3).^3,1e-6)/mu*m.rho_l_kg_m3/m.M_water_kg_mol./L;
gla=m.K_porous_m2.*max(s.s_a(1:3).^3,1e-6)/mu*m.rho_l_kg_m3/m.M_water_kg_mol./L;
jlc=glc.*diff(s.Pl_all(1:4)); jla=gla.*diff(s.Pl_all([8 7 6 5]));
qc=svl(2:4).*L; qa=svl(6:8).*L;
reqc=[.5*qc(1)+qc(2)+qc(3)+gen,.5*qc(2)+qc(3)+gen,.5*(qc(3)+gen)];
reqa=[.5*qa(1)+qa(2)+qa(3),.5*qa(2)+qa(3),.5*qa(3)];
rl=[jlc-reqc,jla-reqa]; lout=[jlc(1)+.5*qc(1),jla(1)+.5*qa(1)];
dgc=2.982e-5*(T/333.15)^1.5/(b.P_c_Pa/m.P_ref_Pa);
dga=1.055e-4*(T/333.15)^1.5/(b.P_a_Pa/m.P_ref_Pa);
[rvc,nc]=vapor(s.C_vap(2:4),s.s_c(1:3),svl(2:4),svm(1),dgc,L,g.porosity);
[rva,na]=vapor(s.C_vap(6:8),s.s_a(1:3),svl(6:8),svm(2),dga,L,g.porosity);
h=[dgc dga]*m.Sh.*[g.A_exchange_c_m2 g.A_exchange_a_m2]/(g.A_act_m2*g.dh_m);
vout=h.*([nc(1) na(1)]-[b.C_channel_c_mol_m3 b.C_channel_a_mol_m3]);
rvb=vout+[sum(qc) sum(qa)]+svm*lc;
scale=max(gen,1e-3); res=[rl,rvc(1:2),rva(1:2),rvb,rd].'/scale;
% Newton/Jacobian calls need only res; build observations on explicit request.
if nargout<3, return; end
if nargin>=5 && ~full_audit
    a=struct('generation_mol_m2_s',gen,'liquid_out_mol_m2_s',lout, ...
        'vapor_out_mol_m2_s',vout,'flux_scale_mol_m2_s',scale);
    return
end
lb=lout-[sum(qc)+gen,sum(qa)]; db=sum(svm)*lc; total=sum(lout+vout)-gen;
a=struct('liquid_gradient_residual_mol_m2_s',rl,'vapor_gradient_residual_mol_m2_s',[rvc rva], ...
    'dissolved_interface_residual_mol_m2_s',rd,'liquid_balance_mol_m2_s',lb, ...
    'vapor_balance_mol_m2_s',rvb,'dissolved_balance_mol_m2_s',db,'total_balance_mol_m2_s',total, ...
    'generation_mol_m2_s',gen,'liquid_out_mol_m2_s',lout,'vapor_out_mol_m2_s',vout, ...
    'reconstructed_vapor_nodes_mol_m3',[nc na],'balance_identity_error',total-sum(lb+rvb)+db, ...
    'S_vl_mol_m3_s',svl,'S_vm_mol_m3_s',svm,'flux_scale_mol_m2_s',scale);
% Additional observations only: no terms are fed back into the residual.
% Side order c/a; material order CCL/PEM/ACL. All membrane flux components
% below are signed positive from anode to cathode, including back diffusion.
a.CL_RH=s.C_vap([4 8])/cs;
a.CL_activity=act;
a.CL_lambda_equilibrium=eq;
a.water_diffusivity_m2_s=D;
a.membrane_drag_a_to_c_mol_m2_s=drag;
a.membrane_diffusion_a_to_c_mol_m2_s=-fm;
a.membrane_hydraulic_a_to_c_mol_m2_s=-hyd;
a.membrane_net_a_to_c_mol_m2_s=drag-fm-hyd;
a.vapor_exchange_coefficient_m_s=h;
a.vapor_exchange_area_ratio=[g.A_exchange_c_m2 g.A_exchange_a_m2]/g.A_act_m2;
a.vapor_film_out_mol_m2_s=vout;
a.channel_phase_correction_mol_m2_s=[0 0]; % No channel source in MEA.
a.MEA_film_total_balance_mol_m2_s=sum(lout+a.vapor_film_out_mol_m2_s)-gen;
a.boundary_model='mea_wall_flux_20261211';
end

function s=saturation(P,Pgas,T,g,m)
% Same fixed point and 1% stopping criterion as legacy Get_s_interface;
% bound iteration count so an invalid trial cannot hang a nonlinear solve.
s=zeros(1,4);
for layer=1:3
    z=zeros(1,2);
    A=(-.0001676*T+.1218)*cosd(m.contact_angle_deg(layer))*sqrt(g.porosity(layer)/m.K_porous_m2(layer));
    for side=1:2
        pc=Pgas-P(layer+side-1);
        if pc>=0, continue; end
        v=0;
        for it=1:100
            next=pc/(A+2.12*v^2-1.263*v^3)/1.417;
            if v~=0 && abs((next-v)/v)<.01, break; end
            v=next;
        end
        if it==100, error('PEMFCWater:CapillaryIteration','Capillary trial failed.'); end
        if v<1, z(side)=min(max(v,0),.9); else, z(side)=.99; end
    end
    s(layer)=mean(z);
    if layer==3, s(4)=z(2); end
end
end

function [r,nodes]=vapor(C,s,S,Sd,dg,L,por)
d=dg*(por.*(1-s)).^1.5; q=S.*L;
n4=C(3)-.25*(S(3)+Sd)*L(3)^2/d(3);
n3=2*C(3)-n4; n2=2*C(2)-n3; n1=2*C(1)-n2;
nodes=[n1 n2 n3 n4]; j=-d.*diff(nodes)./L;
req=[.5*q(1)+q(2)+q(3)+Sd*L(3),.5*q(2)+q(3)+Sd*L(3),.5*(q(3)+Sd*L(3))];
r=j-req;
end
