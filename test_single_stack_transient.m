function report=test_single_stack_transient(fixture_path)
%TEST_SINGLE_STACK_TRANSIENT Replay only gas networks for the 60 s ramp.
% fixture_path: saved module_fixture.mat from the single-stack startup run.
% Uses its accepted t=0 state, frozen properties and unchanged tolerances.
% No thermal/performance stepping; report is a table of actual SI residuals.
% Stops if either gas fails its existing convergence/boundary checks.
a=load(fixture_path,'fixture'); f=a.fixture;
assert(f.params.flow.single_stack);
b=f.sample.boundary_input; states=f.sim.flow_state;
profile=@(t) 1e4*(1+min(max(t-10,0),30)/60);
report=table();
for k=1:60
    b.t_s=k; b.j_A_m2=profile(k);
    for side={'air','hyd'}
        s=side{1}; c=f.sim.context.flow.(s);
        target=wet_inlet_target(b.(s).composition,b.j_A_m2,b.(s).stoich_target, ...
            f.params.shared.n,f.params.shared.A_act);
        step=struct('boundary_new',b,'t_old_s',k-1,'t_new_s',k,'dt_s',1, ...
            'j_A_m2_fn',profile,'legacy_thermal_reference',f.sim.coupling_memory, ...
            'target_mass_flow_kg_s',target,'gas_profile', ...
            struct('P_in_abs_Pa_fn',@(t) b.(s).P_in_abs_Pa, ...
            'P_out_abs_Pa_fn',@(t) c.init.P_out_boundary_ss));
        [states.(s),out,d]=pemfc_stage1_legacy_gas_step(s,states.(s),step, ...
            f.params.flow,f.numerics.flow,c);
        z=out.solver;
        report=[report;table(k,string(s),z.converged,z.max_iter_used, ...
            z.err_P_hist(end),z.err_Q_hist(end),z.max_continuity_residual_inf, ...
            z.max_edge_residual_inf,out.boundary.inlet_flow_constraint_residual_kg_s, ...
            'VariableNames',{'t_s','side','converged','iterations','err_P_Pa', ...
            'err_Q_kg_s','mass_residual_kg_s','edge_residual_Pa','inlet_residual_kg_s'})]; %#ok<AGROW>
        assert(d.valid,'Single-stack gas step did not meet existing convergence checks.');
    end
end
end
