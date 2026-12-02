#!/bin/bash
# Submit (16 array tasks, then the combine step):
#   jid=$(sbatch --parsable --array=0-15 run_puffin_effect_profiles.sh --tasks 16)
#   sbatch --dependency=afterok:$jid --job-name=tss_puffin_profiles_combine \
#     --output=/project/spott/cshan/fiber-seq/LCL_project/divergent_tss_enhancer/puffin_all_clustered_reads/effect_profiles_job.log \
#     run_puffin_effect_profiles.sh --tasks 16 --combine
#SBATCH --job-name=tss_puffin_profiles
#SBATCH --account=pi-spott
#SBATCH --partition=caslake
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=6G
#SBATCH --time=03:00:00
#SBATCH --output=/scratch/midway3/cshan/puffin_effect_profile_logs/task_%a.log
set -euo pipefail
export LC_ALL=C
export LANG=C
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=2
export OPENBLAS_NUM_THREADS=2
exec /project/spott/cshan/envs/puffin/bin/python -u /project/spott/cshan/fiber-seq/code/divergent_tss_enhancer/puffin_effect_profiles.py "$@"
