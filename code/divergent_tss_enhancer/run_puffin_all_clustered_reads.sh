#!/bin/bash
#SBATCH --job-name=tss_puffin_all_reads
#SBATCH --account=pi-spott
#SBATCH --partition=caslake
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=10:00:00
#SBATCH --output=/project/spott/cshan/fiber-seq/LCL_project/divergent_tss_enhancer/puffin_all_clustered_reads/job.log
set -euo pipefail
export LC_ALL=C
export LANG=C
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=4
export OPENBLAS_NUM_THREADS=4
exec /project/spott/cshan/envs/puffin/bin/python -u /project/spott/cshan/fiber-seq/code/divergent_tss_enhancer/puffin_all_clustered_reads.py "$@"
