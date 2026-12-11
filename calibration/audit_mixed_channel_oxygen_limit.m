function report=audit_mixed_channel_oxygen_limit()
%AUDIT_MIXED_CHANNEL_OXYGEN_LIMIT Frozen-state transport ceiling, no new law.
% Existing ORR gives q <= 4 F a_Pt C/rho for finite positive kinetics.
% Solve its limiting linear system on the exact saved CCL grid including
% external film/GDL/MPL resistance; compare demanded current with capacity.
% This is a fixed-water-state diagnosis, not an added production limiter.
root=fileparts(fileparts(mfilename('fullpath'))); addpath(root,fullfile(root,'pemfc_potential'));
base=fullfile(root,'calibration_results','water_boundary_revision_20261211');
origin=fullfile(base,'ramp_well_mixed_equilibrium_20261211_021511_939','ramp_checkpoint.mat');
z=load(origin,'failed_water','failure_event','params','numerics','health');
d=z.failed_water; ex=z.failure_event.diagnostics.performance_exchange; p=z.params.performance.potential;
g=p.geometry; tr=p.transport; c=p.constants; k=p.kinetics; num=z.numerics.performance.potential;
if isempty(num.x_c_m), x=linspace(0,g.L_c_m,num.N_c+1).'; else, x=num.x_c_m; end
dx=diff(x); N=numel(dx); nodes=N+1;
D=spdiags([-ones(nodes,1) ones(nodes,1)],[0 1],N,nodes);
A=spdiags(.5*ones(nodes,2),[0 1],N,nodes);
report=struct('origin',origin,'rows',table());
for i=1:numel(ex.T_rep_K)
    wd=d.water.cells{i}; T=ex.T_rep_K(i); P=ex.air.P_pre_abs_Pa(i);
    % Layer means are the original water core definitions, no new clipping.
    lambda=5*(wd.x(13)+wd.x(14));
    [wg,wm]=pemfc_water_parameters(z.params.performance.A_act);
    cs=pemfc_stage1_saturation_pressure(T)/(wm.R_J_mol_K*T);
    b=struct('T_K',T,'j_A_m2',ex.j_A_m2,'P_c_Pa',P,'P_a_Pa',ex.hyd.P_pre_abs_Pa(i), ...
        'C_channel_c_mol_m3',cs*wd.x(17),'C_channel_a_mol_m3',cs*wd.x(18));
    [~,s]=pemfc_water_flux_residual(wd.x(1:16),b,wg,wm);
    dg=tr.D_O_ref_m2_s*(T/tr.T_diff_ref_K)^tr.diff_exponent*c.p_ref_Pa/P;
    de=dg*(g.porosity.*(1-s.s_c(1:3))).^tr.bruggeman;
    resistance=tr.dh_m/(tr.Sh*dg)+g.L_gdl_m/de(1)+g.L_mpl_m/de(2);
    rho=tr.rho_loc_ref_s_m*k.T_ref_K*permeability(k.T_ref_K,tr.lambda_ref) /(T*permeability(T,lambda));
    area=p.area.c(:).*z.health.cathode_area_retention(i,:).';
    if isscalar(area), area=repmat(area,N,1); end
    rate=4*c.F*area/rho;
    % Unknown [Q nodes (A/m2); C nodes (mol/m3)].
    B=sparse([1 2 2],[1 nodes 2*nodes],[1 resistance/(4*c.F) 1],2,2*nodes);
    M=[D -spdiags(dx.*rate,0,N,N)*A; -spdiags(dx/(4*c.F*de(3)),0,N,N)*A D; B];
    channel_C=d.reactant_channel.C_O2_mol_m3(i);
    rhs=[zeros(2*N+1,1);channel_C]; y=M\rhs; limit=y(nodes);
    assert(all(y(nodes+1:end)>0) && norm(M*y-rhs,Inf)<1e-8);
    cb=channel_C-ex.j_A_m2/(4*c.F)*resistance;
    report.rows=[report.rows;table(i,ex.j_A_m2,limit,ex.j_A_m2/limit,channel_C,cb,ex.air.stoich_cell(i),lambda, ...
        'VariableNames',{'cell_id','current_A_m2','transport_limit_A_m2','current_over_limit','C_O2_channel_mol_m3','C_O2_CCL_boundary_mol_m3','air_stoich','lambda_c'})];
end
out=fullfile(base,'oxygen_limit_audit'); if ~isfolder(out), mkdir(out); end
save(fullfile(out,'audit.mat'),'report'); writetable(report.rows,fullfile(out,'cases.csv')); copyfile([mfilename('fullpath') '.m'],out);
disp(report.rows(335:end,:));
fprintf('OVER_LIMIT_COUNT=%d MAX_CURRENT_OVER_LIMIT=%.9g\n',sum(report.rows.current_over_limit>=1),max(report.rows.current_over_limit));
    function v=permeability(T,lambda)
        frac=tr.V_water_m3_mol*lambda/(tr.V_water_m3_mol*lambda+g.EW_kg_mol/g.rho_ion_kg_m3);
        v=tr.p_dry*exp(-tr.E_dry_J_mol/(c.R*T))+frac*tr.p_wet*exp(-tr.E_wet_J_mol/(c.R*T));
    end
end
