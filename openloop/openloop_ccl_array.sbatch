#!/bin/bash
#SBATCH -p xahcnormal
#SBATCH -J CCL_openloop_40
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=55
#SBATCH --array=0-27%4
#SBATCH --output=CCL_openloop_%A_%a.out
#SBATCH --error=CCL_openloop_%A_%a.err

set -eo pipefail
source /work/home/jiuheqiu/apprepo/matlab/2025b-singularity/scripts/env.sh

export OPENLOOP_PROJECT_ROOT="${OPENLOOP_PROJECT_ROOT:-/work/home/jiuheqiu/bundle}"
: "${OPENLOOP_RUN_DIR:?Set OPENLOOP_RUN_DIR to the transferred experiment directory}"
export OPENLOOP_RUN_DIR
export OPENLOOP_WORKERS="${OPENLOOP_WORKERS:-50}"
export OPENLOOP_MAX_MISSIONS="${OPENLOOP_MAX_MISSIONS:-Inf}"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
: "${SLURM_ARRAY_TASK_ID:?Submit this script with sbatch --array}"
cd "$OPENLOOP_PROJECT_ROOT"
test -f run_ccl_openloop_shard_v1.m
test -f "$OPENLOOP_RUN_DIR/run_manifest.mat"
export SINGULARITYENV_OPENLOOP_PROJECT_ROOT="$OPENLOOP_PROJECT_ROOT"
export SINGULARITYENV_OPENLOOP_RUN_DIR="$OPENLOOP_RUN_DIR"
export SINGULARITYENV_OPENLOOP_WORKERS="$OPENLOOP_WORKERS"
export SINGULARITYENV_OPENLOOP_MAX_MISSIONS="$OPENLOOP_MAX_MISSIONS"
export SINGULARITYENV_SLURM_ARRAY_TASK_ID="$SLURM_ARRAY_TASK_ID"
export SINGULARITYENV_SLURM_CPUS_PER_TASK="$SLURM_CPUS_PER_TASK"
export SINGULARITYENV_SLURM_JOB_ID="$SLURM_JOB_ID"
date
hostname
pwd
MATLAB_CODE="cd(getenv('OPENLOOP_PROJECT_ROOT')); openloop_setup; cfg=struct('n_workers',str2double(getenv('OPENLOOP_WORKERS')),'max_missions_this_call',str2double(getenv('OPENLOOP_MAX_MISSIONS'))); result=run_ccl_openloop_shard_v1(getenv('OPENLOOP_RUN_DIR'),str2double(getenv('SLURM_ARRAY_TASK_ID')),cfg); disp(result);"
SIF_COMMAND="$PROGLIST -singleCompThread -batch \"$MATLAB_CODE\""
set +e
singularity exec "$SIF" bash -c "$SIF_COMMAND"
status=$?
date
exit "$status"
