function report = test_pemfc_voltage_coupling()
%TEST_PEMFC_VOLTAGE_COUPLING Independent two-cell fixtures, no old gas network.
% Returns numerical differences and categorical assertions. No invented
% physical accuracy thresholds; equation/candidate checks only. No files.
p=thermal_shared_parameters(2); old=thermal_shared_initial(p,353.15);
coolant=thermal_shared_coolant(348.15,[.018;.022;.027],true);
cache=struct('thermal',[],'performance',[]); old_copy=old; cache_copy=cache;
cfg=struct('voltage_tol_V',.001,'relaxation',1,'max_outer_iter',12);
event=[]; mode='fixed';
[trial,work,d]=pemfc_voltage_coupling(p,old,[.2;.3],1e4,coolant,[0 1],cache,cfg,@evaluate,@observe);
assert(d.accepted && d.outer_iterations==2 && d.max_voltage_residual_V==0);
assert(trial.thermal_state.t_s==1 && isequaln(old,old_copy) && isequaln(cache,cache_copy));
[single,~,~]=thermal_shared_step(p,old,1e4*p.A_act_m2*(1.23-[.7;.7]),coolant,[0 1],[]);
report.fixed_temperature_difference_K=max(abs(single.T_K-trial.thermal_state.T_K));
report.fixed_energy_difference_J=max(abs(single.E_source_J-trial.thermal_state.E_source_J));
assert(d.iterations{2}.thermal_cache_hit);
report.multitrial_advance_s=trial.thermal_state.t_s-old.t_s;
report.source_pair_difference_W=max(abs(trial.Q_gap_W));
mode='affine';
[base,~,tc]=thermal_shared_step(p,old,[0;0],coolant,[0 1],work.thermal);
G=zeros(2);
for k=1:2
    q=zeros(2,1); q(k)=1;
    [unit,~,~]=thermal_shared_step(p,old,q,coolant,[0 1],tc);
    G(:,k)=unit.T_K(2:2:end)-base.T_K(2:2:end);
end
alpha=.003; factor=1e4*p.A_act_m2;
exact=(eye(2)+alpha*factor*G)\(.7+alpha*(base.T_K(2:2:end)-353.15)+alpha*factor*G*(1.23*ones(2,1)));
[trial,~,d]=pemfc_voltage_coupling(p,old,[.3;.4],1e4,coolant,[0 1],cache,cfg,@evaluate,@observe);
report.affine_voltage_error_V=max(abs(trial.V_heat_input_V-exact));
report.affine_residual_V=d.max_voltage_residual_V;
report.affine_iterations=d.outer_iterations;
report.affine_energy_residual_J=trial.heat.interval_residual_stack_J;
assert(d.max_voltage_residual_V<cfg.voltage_tol_V);
mode='warning';
[~,~,d]=pemfc_voltage_coupling(p,old,[.7;.7],1e4,coolant,[0 1],cache,cfg,@evaluate,@observe);
assert(d.accepted && ~d.performance_internal_converged && d.warnings_seen);
report.research_acceptance=d.acceptance_reason;
mode='early_warning';
[~,~,d]=pemfc_voltage_coupling(p,old,[.2;.3],1e4,coolant,[0 1],cache,cfg,@evaluate,@observe);
assert(d.accepted && d.performance_internal_converged && d.warnings_seen);
report.final_converged_with_earlier_warning=d.performance_internal_converged;
mode='fixed'; cfg.relaxation=1e-5; cfg.max_outer_iter=1;
expect_error('PemfcCoupling:IterationLimit');
assert(~event.diagnostics.coupling.accepted);
report.unrelaxed_limit_residual_V=event.diagnostics.coupling.max_voltage_residual_V;
mode='nonfinite'; expect_error('PemfcCoupling:HardInvalid');
assert(~event.diagnostics.hard_valid);
report.hard_failure_saved=true;
assert(isequaln(old,old_copy) && isequaln(cache,cache_copy));
report.rejected_old_state_and_cache_unchanged=true;

    function [out,c,check,timing]=evaluate(T,~,k)
        V=.7*ones(2,1);
        if strcmp(mode,'affine'), V=V+.003*(T-353.15); end
        if strcmp(mode,'nonfinite'), V(1)=NaN; end
        valid=~strcmp(mode,'warning') && ~(strcmp(mode,'early_warning') && k==1);
        check=struct('hard_valid',true,'valid',valid);
        out=struct('V_cell_V',V,'internal_diagnostics',struct('fixture',mode));
        timing=struct('total',0); c=k;
    end
    function observe(e), event=e; end
    function expect_error(id)
        caught='';
        try
            pemfc_voltage_coupling(p,old,[.2;.3],1e4,coolant,[0 1],cache,cfg,@evaluate,@observe);
        catch ex
            caught=ex.identifier;
        end
        assert(strcmp(caught,id),'Unexpected failure classification.');
    end
end
