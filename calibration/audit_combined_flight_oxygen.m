function report=audit_combined_flight_oxygen(run_dir)
%AUDIT_COMBINED_FLIGHT_OXYGEN Frozen-water oxygen ceiling at saved times.
% run_dir: completed/stopped run_combined_flight_validation output (text).
% Reads checkpoint/accepted samples; reproduces the existing ORR upper-bound
% diagnostic from audit_mixed_channel_oxygen_limit on the same CCL grid.
% Returns table per selected time/cell: j and limit A/m2, T K, oxygen mol/m3,
% air stoichiometry and lambda dimensionless. Writes audit CSV/MAT only to
% this run directory. No parameter change or production limiter is added.
% The frozen-state ceiling is not a new physically validated stack rating.
root=fileparts(fileparts(mfilename('fullpath'))); addpath(root); openloop_setup();
z=load(fullfile(run_dir,'checkpoint.mat'),'params','numerics','health', ...
    'result','rows','failed_water','failure_event');
assert(z.result.completed||z.result.failed,'CombinedAudit:Running','Wait until the run has stopped.');
assert(strcmp(openloop_source_identity(),z.result.source_digest), ...
    'CombinedAudit:SourceChanged','Use the saved computational source version for this audit.');
p=z.params.performance.potential; g=p.geometry; tr=p.transport; c=p.constants; k=p.kinetics;
num=z.numerics.performance.potential;
if isempty(num.x_c_m), x=linspace(0,g.L_c_m,num.N_c+1).'; else, x=num.x_c_m; end
dx=diff(x); N=numel(dx); nodes=N+1;
D=spdiags([-ones(nodes,1) ones(nodes,1)],[0 1],N,nodes);
A=spdiags(.5*ones(nodes,2),[0 1],N,nodes);
[wg,wm]=pemfc_water_parameters(z.params.performance.A_act);
times=intersect([0 180 198 199 201 202 210 240 960 1200 z.result.last_accepted_t_s],z.rows.t_s);
report=struct('run_dir',run_dir,'rows',table(),'failed_state_audited',false);
for t=times(:).'
    item=load(fullfile(run_dir,'steps',sprintf('step_%04d.mat',round(t))),'sample');
    append(item.sample.performance.internal_diagnostics,item.sample.exchange_correct,t,true);
end
if z.result.failed && isstruct(z.failed_water) && isfield(z.failed_water,'water') ...
        && z.failed_water.water.valid && ~isempty(z.failure_event) ...
        && isfield(z.failure_event.diagnostics,'performance_exchange') ...
        && isfield(z.failed_water,'reactant_channel')
    append(z.failed_water,z.failure_event.diagnostics.performance_exchange,z.failure_event.t_s,false);
    report.failed_state_audited=true;
end
writetable(report.rows,fullfile(run_dir,'oxygen_ceiling.csv'));
save(fullfile(run_dir,'oxygen_ceiling.mat'),'report','-v7');
copyfile([mfilename('fullpath') '.m'],fullfile(run_dir,'audit_combined_flight_oxygen.m'));
[~,order]=sort(report.rows.current_over_limit,'descend');
disp(report.rows(order(1:min(8,height(report.rows))),:));

    function append(d,ex,t,accepted)
        assert(d.water.valid,'CombinedAudit:InvalidWater','Ceiling requires valid water states.');
        for i=1:numel(ex.T_rep_K)
            wd=d.water.cells{i}; T=ex.T_rep_K(i); P=ex.air.P_pre_abs_Pa(i);
            lambda=5*(wd.x(13)+wd.x(14));
            cs=pemfc_stage1_saturation_pressure(T)/(wm.R_J_mol_K*T);
            b=struct('T_K',T,'j_A_m2',ex.j_A_m2,'P_c_Pa',P,'P_a_Pa',ex.hyd.P_pre_abs_Pa(i), ...
                'C_channel_c_mol_m3',cs*wd.x(17),'C_channel_a_mol_m3',cs*wd.x(18));
            [~,s]=pemfc_water_flux_residual(wd.x(1:16),b,wg,wm);
            dg=tr.D_O_ref_m2_s*(T/tr.T_diff_ref_K)^tr.diff_exponent*c.p_ref_Pa/P;
            de=dg*(g.porosity.*(1-s.s_c(1:3))).^tr.bruggeman;
            resistance=tr.dh_m/(tr.Sh*dg)+g.L_gdl_m/de(1)+g.L_mpl_m/de(2);
            rho=tr.rho_loc_ref_s_m*k.T_ref_K*permeability(k.T_ref_K,tr.lambda_ref)/(T*permeability(T,lambda));
            area=p.area.c(:).*z.health.cathode_area_retention(i,:).';
            if isscalar(area), area=repmat(area,N,1); end
            rate=4*c.F*area/rho;
            B=sparse([1 2 2],[1 nodes 2*nodes],[1 resistance/(4*c.F) 1],2,2*nodes);
            M=[D -spdiags(dx.*rate,0,N,N)*A; -spdiags(dx/(4*c.F*de(3)),0,N,N)*A D; B];
            channel_C=d.reactant_channel.C_O2_mol_m3(i);
            rhs=[zeros(2*N+1,1);channel_C]; y=M\rhs; limit=y(nodes);
            assert(all(y(nodes+1:end)>0) && norm(M*y-rhs,Inf)<1e-8);
            cb=channel_C-ex.j_A_m2/(4*c.F)*resistance;
            report.rows=[report.rows;table(t,accepted,i,ex.j_A_m2,limit,ex.j_A_m2/limit,T, ...
                channel_C,cb,ex.air.stoich_cell(i),lambda,'VariableNames', ...
                {'t_s','accepted','cell_id','current_A_m2','transport_limit_A_m2','current_over_limit', ...
                'T_K','C_O2_channel_mol_m3','C_O2_CCL_boundary_mol_m3','air_stoich','lambda_c'})];
        end
    end
    function v=permeability(T,lambda)
        frac=tr.V_water_m3_mol*lambda/(tr.V_water_m3_mol*lambda+g.EW_kg_mol/g.rho_ion_kg_m3);
        v=tr.p_dry*exp(-tr.E_dry_J_mol/(c.R*T))+frac*tr.p_wet*exp(-tr.E_wet_J_mol/(c.R*T));
    end
end
