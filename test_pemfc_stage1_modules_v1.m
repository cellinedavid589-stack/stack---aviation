function checks = test_pemfc_stage1_modules_v1(result_dir)
%TEST_PEMFC_STAGE1_MODULES_V1 Independently replay short-case module ports.
% Input: completed stage1 short-run folder with module_fixture.mat/baseline.mat.
% Runs gas/coolant, predictor, algebraic thermal, corrector using explicit
% t=0 fixture inputs; compares to saved t=1 outputs without new tolerances.
% Also injects a test-only observer exception before corrector to check that
% a failed candidate cannot mutate the caller's accepted state/cache.
% Saves actual module inputs/outputs/checks in module_checks.mat and JSON.
d = load(fullfile(result_dir,'module_fixture.mat'),'fixture'); f = d.fixture;
d = load(fullfile(result_dir,'baseline.mat'),'result'); expected = d.result;
[params,numerics,options] = pemfc_stage1_parameters(f.options);
task = pemfc_stage1_task(f.inputs);
task.air.P_out_abs_Pa_fn = f.inputs.P_air_outlet_fn;
task.hyd.P_out_abs_Pa_fn = f.inputs.P_hyd_outlet_fn;
sim = f.sim; b = pemfc_stage1_boundary(task,task.dt_s);
[~,targets] = pemfc_stage1_check_boundary(b,params.flow,numerics.flow,false);
step = struct('boundary_new',b,'t_old_s',0,'t_new_s',task.dt_s, ...
    'dt_s',task.dt_s,'j_A_m2_fn',task.j_A_m2_fn, ...
    'legacy_thermal_reference',sim.coupling_memory);
for side = {'air','hyd'}
    s = side{1}; step.gas_profile = task.(s); step.target_mass_flow_kg_s = targets.(s);
    [gas_state.(s),flow.(s),gas_diagnostics.(s)] = pemfc_stage1_legacy_gas_step( ...
        s,sim.flow_state.(s),step,params.flow,numerics.flow,sim.context.flow.(s));
    checks.([s '_P_exact']) = isequaln(gas_state.(s).P_node_abs_Pa,expected.hist.(s).P_nodes(2,:).');
    checks.([s '_Q_exact']) = isequaln(gas_state.(s).m_dot_edge_kg_s,expected.hist.(s).Q_edges(2,:).');
end
[flow.coolant,coolant_cache] = pemfc_stage1_legacy_coolant(b.coolant,params.flow, ...
    numerics.flow.reuse_coolant_solution,sim.cache.coolant,1,task.dt_s);
checks.coolant_exact = isequaln(flow.coolant.m_dot_branch_kg_s,expected.hist.coolant.m_cell(2,:).');
checks.coolant_cache_exact = isequaln(coolant_cache,sim.cache.coolant);
xp = pemfc_stage1_exchange(flow,b,sim.coupling_memory.T_rep_K,params.shared,'predictor',0);
predictor_input = pemfc_stage1_performance_input(xp,options.ECSA_factor_cell, ...
    sprintf('predictor t=%.6g s',b.t_s));
[predictor,predictor_cache,dp,tp] = pemfc_stage1_legacy_performance( ...
    predictor_input,params.performance,numerics.performance,sim.cache.performance);
checks.predictor_exact = isequaln(predictor.V_cell_V,expected.hist.stage1.V_predict_V(2,:).');
thermal_input = pemfc_stage1_thermal_input(flow,b,xp,predictor.V_cell_V);
[thermal,thermal_diagnostics] = pemfc_stage1_legacy_thermal(thermal_input,params.thermal);
checks.thermal_exact = isequaln(thermal.T_rep_K,expected.hist.T_mea(2,:).');
xc = pemfc_stage1_exchange(flow,b,thermal.T_rep_K,params.shared,'corrector',b.t_s);
corrector_input = pemfc_stage1_performance_input(xc,options.ECSA_factor_cell, ...
    sprintf('corrector t=%.6g s',b.t_s));
[corrector,corrector_cache,dc,tc] = pemfc_stage1_legacy_performance( ...
    corrector_input,params.performance,numerics.performance,predictor_cache);
checks.corrector_exact = isequaln(corrector.V_cell_V,expected.hist.V(2,:).');
checks.predictor_diagnostics_exact = isequaln(dp,expected.hist.diagnostics_step{1}.output_v_predict);
checks.corrector_diagnostics_exact = isequaln(dc,expected.hist.diagnostics_step{1}.output_v_correct);
names = fieldnames(corrector.ccl); checks.ccl_exact = true;
for k = 1:numel(names)
    checks.ccl_exact = checks.ccl_exact && isequaln(corrector.ccl.(names{k}),expected.hist.ccl.(names{k})(2,:).');
end
saved_sim = sim; failure_phase = ''; caught = false;
try
    pemfc_stage1_step(sim,task,options.ECSA_factor_cell,params,numerics,@inject_failure);
catch e
    caught = strcmp(e.identifier,'PemfcStage1Test:InjectedObserverFailure');
    if ~caught, rethrow(e); end
end
checks.injected_failure_propagated = caught;
checks.caller_state_cache_unchanged = isequaln(sim,saved_sim);
checks.failure_phase = failure_phase;
save(fullfile(result_dir,'module_checks.mat'),'checks','gas_state','gas_diagnostics', ...
    'flow','predictor_input','predictor','predictor_cache','dp','tp', ...
    'thermal_input','thermal','thermal_diagnostics','corrector_input','corrector', ...
    'corrector_cache','dc','tc','-v7.3');
fid = fopen(fullfile(result_dir,'module_checks.json'),'w','n','UTF-8');
fprintf(fid,'%s',jsonencode(checks,PrettyPrint=true)); fclose(fid);
disp(checks);

    function inject_failure(event)
        failure_phase = event.phase;
        if strcmp(event.phase,'performance_corrector')
            error('PemfcStage1Test:InjectedObserverFailure', ...
                'Test-only observer failure before corrector; model inputs unchanged.');
        end
    end
end
