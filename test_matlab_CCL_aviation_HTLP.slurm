#!/bin/bash
#SBATCH -p xahcnormal
#SBATCH -J matlab-2025b
#SBATCH -J CCL_aviation_coupleHTLP
#SBATCH -N 1
#SBATCH -n 55
#SBATCH -o CCL_aviation_coupleHTLP_%j.out
#SBATCH -e CCL_aviation_coupleHTLP_%j.err

source /work/home/jiuheqiu/apprepo/matlab/2025b-singularity/scripts/env.sh

cd /work/home/jiuheqiu/CCL_aviation_couple

date
hostname
pwd

SIF_COMMAND="$PROGLIST -batch \" run('run_aviation_ccl_coupled_HTLP.m')\""

singularity exec "$SIF" bash -c "$SIF_COMMAND"

date
