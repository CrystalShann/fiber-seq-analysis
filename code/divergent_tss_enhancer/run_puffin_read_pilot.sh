#!/bin/bash
#SBATCH --job-name=tss_puffin_pilot
#SBATCH --account=pi-spott
#SBATCH --partition=caslake
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=/project/spott/cshan/fiber-seq/LCL_project/divergent_tss_enhancer/puffin_read_pilot/job.log
set -euo pipefail
export LC_ALL=C
export LANG=C
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=4
export OPENBLAS_NUM_THREADS=4
exec /project/spott/cshan/envs/puffin/bin/python -u /project/spott/cshan/fiber-seq/code/divergent_tss_enhancer/puffin_read_pilot.py
