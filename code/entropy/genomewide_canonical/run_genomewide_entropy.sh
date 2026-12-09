#!/bin/bash
#SBATCH --account=pi-spott
#SBATCH --partition=caslake
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --job-name=canonical_entropy
set -euo pipefail
export LC_ALL=C
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export LD_LIBRARY_PATH="/software/gcc-12.2.0-el8-x86_64/lib64:/software/openblas-0.3.29-el8-x86_64/lib:/software/glpk-5.0-el8-x86_64/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
export R_LIBS_USER="/project/spott/cshan/Rlibs/x86_64-pc-linux-gnu-library/4.4"
script=/project/spott/cshan/fiber-seq/code/entropy/genomewide_canonical/genomewide_canonical_entropy.R
mode="${1:-run}"
if [[ $# -gt 0 ]]; then shift; fi
if [[ "$mode" == run ]]; then
  exec /software/R-4.4.1-el8-x86_64/bin/Rscript --vanilla "$script" run \
    --batch "${SLURM_ARRAY_TASK_ID:-0}" --workers "${SLURM_CPUS_PER_TASK:-1}" "$@"
fi
exec /software/R-4.4.1-el8-x86_64/bin/Rscript --vanilla "$script" "$mode" "$@"
