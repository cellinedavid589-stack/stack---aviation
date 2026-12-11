#!/usr/bin/env bash
#SBATCH --job-name=pemfc-ccl-short
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=5
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=ccl_%j.log
# Five CPUs reserve four local MATLAB workers plus one MATLAB client.
# Add your site's partition/account/module settings here or at submission.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?Submit from the project root}"
test -f example_server_ccl_timing.m
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export BENCH_WORKERS="${BENCH_WORKERS:-$((SLURM_CPUS_PER_TASK-1))}"
export BENCH_REPEATS="${BENCH_REPEATS:-2}"
# Optional CCL_FORCING: MAT produced by the flight benchmark.
# Optional BENCH_OUTPUT must name a fresh directory.
MATLAB_EXE="${MATLAB_EXE:-matlab}"
echo "CCL benchmark: job=${SLURM_JOB_ID}, host=$(hostname), CPUs=${SLURM_CPUS_PER_TASK}, workers=${BENCH_WORKERS}"
srun --ntasks=1 --cpus-per-task="${SLURM_CPUS_PER_TASK}" --cpu-bind=cores \
    "$MATLAB_EXE" -singleCompThread -batch \
    "cfg=struct('n_workers',str2double(getenv('BENCH_WORKERS')),'repeats',str2double(getenv('BENCH_REPEATS')),'output_dir',getenv('BENCH_OUTPUT')); if ~isempty(getenv('CCL_FORCING')), cfg.forcing_file=getenv('CCL_FORCING'); end; example_server_ccl_timing(cfg);"
