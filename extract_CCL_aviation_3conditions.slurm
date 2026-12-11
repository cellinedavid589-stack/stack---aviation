#!/bin/bash
#SBATCH -p xahcnormal
#SBATCH -J CCL_av_extract_3cond
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -o CCL_aviation_extract_3cond_%j.out
#SBATCH -e CCL_aviation_extract_3cond_%j.err

source /work/home/jiuheqiu/apprepo/matlab/2025b-singularity/scripts/env.sh

cd /work/home/jiuheqiu/CCL_aviation_couple

date
hostname
pwd

SIF_COMMAND="$PROGLIST -batch \"outputs = extract_aviation_ccl_coupled_analysis_v1('/work/home/jiuheqiu/CCL_aviation_couple/coupled_runs'); disp(outputs)\""

singularity exec "$SIF" bash -c "$SIF_COMMAND"
status=$?

date
exit $status
