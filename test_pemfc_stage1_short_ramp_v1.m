function result = test_pemfc_stage1_short_ramp_v1()
%TEST_PEMFC_STAGE1_SHORT_RAMP_V1 Run the new 350-cell, dt=1 s, 60 s shell.
% No inputs. Returns final state/hist, SI final module caches/context,
% diagnostics, original baseline-style exports and wall times. Saves to a
% unique stage1_results directory. Errors save last accepted state then rethrow.
% Usage from project root: result = test_pemfc_stage1_short_ramp_v1;
[cfg,options,j] = pemfc_stage1_short_case();
result = run_pemfc_stage1_short_ramp_v1(cfg,options,j);
end
