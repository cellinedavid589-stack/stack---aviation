# Four-case fixed-profile Pt replay

Full instructions: [运行与检查说明](../human%20read/51_开环四工况计算_运行与检查说明_20261210.md).

1. From the project root, run `openloop/start_local_profiles.ps1` in PowerShell (default four processes), or call `export_aviation_openloop_profiles_v1` in MATLAB.
2. Package completed inputs: `python openloop/build_bundle.py --run-dir openloop_runs/<run_id>`.
3. Extract into a separate server project directory. Set `OPENLOOP_PROJECT_ROOT` and `OPENLOOP_RUN_DIR` to absolute paths.
4. Pilot: `sbatch --array=0-3%4 --export=ALL,OPENLOOP_MAX_MISSIONS=1 openloop/openloop_ccl_array.sbatch`.
5. After the pilot exits, continue all groups: `sbatch --array=0-27%4 --export=ALL,OPENLOOP_MAX_MISSIONS=Inf openloop/openloop_ccl_array.sbatch`.
6. MATLAB: `report=collect_ccl_openloop_results_v1(run_dir);` and `view=read_ccl_openloop_observation_v1(run_dir,'NTNP',1,600);`.

Each task: 55 allocated CPUs, 50 local process workers, one computational thread each. Task 0..27 selects case `mod(id,4)+1`, group `floor(id/4)+1`, cells `group:7:350`. State persists through 40 sequential cycles. No performance feedback. Do not edit frozen MATLAB sources or input files during a run.

The supplied ZIP without `--run-dir` contains code only. It cannot run a cloud production job until the completed experiment manifests and `inputs/` are also transferred.
