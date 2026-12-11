# Short MATLAB timings on a Slurm node

Unzip `aviation_timing_bundle.zip` into a fresh directory. From that directory,
load your site's MATLAB module (or export `MATLAB_EXE=/path/to/matlab`), then:

```bash
sbatch server_timing/flight.sbatch
sbatch server_timing/ccl.sbatch
```

Add the site's required `--partition` and `--account` options to `sbatch`.
The flight case uses one CPU; the CCL case uses four local process workers
plus one client CPU on one node. Both use the full 350-cell model size.
Default samples are 0..3, 600..603 and 1050..1053 seconds of the mission.
The CCL job uses a bundled numeric fixture and does not need the flight job
to finish first. Avoid concurrent timing jobs sharing the same CPUs.

CSV/MAT outputs go to unique directories under `server_timing/results`.
Slurm logs are `flight_<jobid>.log` and `ccl_<jobid>.log` in the project root.
No earlier runtime measurements are loaded as timing results.

```bash
# Eight workers + one client; three repetitions per window:
BENCH_WORKERS=8 BENCH_REPEATS=3 sbatch --cpus-per-task=9 server_timing/ccl.sbatch
# Serial CCL:
BENCH_WORKERS=0 sbatch --cpus-per-task=1 server_timing/ccl.sbatch
# Longer performance windows (10 seconds each):
BENCH_DURATION_S=10 sbatch server_timing/flight.sbatch
# Use actual forcing from a completed flight timing job:
CCL_FORCING=/absolute/path/to/results/flight_JOB/ccl_forcing.mat sbatch server_timing/ccl.sbatch
```

The model is initialized separately for each performance window. Each CCL
repetition starts from its original Pt state. These are cost probes, not a
continuous flight or a 40-cycle life prediction. Solver tolerances, cell
count, Pt bins/layers, 1-second grid and 100 Pt substeps remain unchanged.

Full Chinese instructions, timing definitions and validation status:
[49: 服务器短算例](../human%20read/49_服务器短算例_飞行与Pt衰退计时_20261210.md).
