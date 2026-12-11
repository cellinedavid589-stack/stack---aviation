#!/usr/bin/env bash
#SBATCH --job-name=pemfc-flight-short
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=flight_%j.log
# Add your site's partition/account/module settings here or at submission.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?Submit from the project root}"
test -f example_server_flight_timing.m
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export BENCH_DURATION_S="${BENCH_DURATION_S:-3}"
# Optional BENCH_OUTPUT must name a fresh directory.
MATLAB_EXE="${MATLAB_EXE:-matlab}"
echo "Flight benchmark: job=${SLURM_JOB_ID}, host=$(hostname), CPUs=${SLURM_CPUS_PER_TASK}"
srun --ntasks=1 --cpus-per-task="${SLURM_CPUS_PER_TASK}" --cpu-bind=cores \
    "$MATLAB_EXE" -singleCompThread -batch \
    "example_server_flight_timing(struct('duration_s',str2double(getenv('BENCH_DURATION_S')),'output_dir',getenv('BENCH_OUTPUT')));"
