#!/bin/bash
#SBATCH --job-name=canonical_analysis
#SBATCH --account=pi-spott
#SBATCH --partition=caslake
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=/project/spott/cshan/fiber-seq/LCL_project/entropy/molecule_cluster_entropy/gencode_v46_autosomal_tss_1kb/consensus_k15_n0.5/logs/analysis_%j.log

# One launcher for sequence, accessibility, footprints, expression, ChromHMM, QTL and histone
# stages. Run with bash for local checks or sbatch for compute-intensive work.
# Resource requests can be overridden with sbatch --cpus-per-task/--mem/--time.
set -euo pipefail
export LC_ALL=C LANG=C PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export LD_LIBRARY_PATH="/software/gcc-12.2.0-el8-x86_64/lib64:/software/openblas-0.3.29-el8-x86_64/lib:/software/glpk-5.0-el8-x86_64/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
export R_LIBS_USER="/project/spott/cshan/Rlibs/x86_64-pc-linux-gnu-library/4.4"
analysis_mpl_dir=$(mktemp -d "${TMPDIR:-/tmp}/canonical-analysis-mpl.XXXXXX")
trap 'rm -rf "$analysis_mpl_dir"' EXIT
export MPLCONFIGDIR="$analysis_mpl_dir"
cd /project/spott/cshan/fiber-seq

if [[ $# -eq 0 ]]; then
  set -- --help
elif [[ "$1" != --* ]]; then
  analysis_stage="$1"
  shift
  # User-specified --workers appears later and overrides this default in R.
  set -- "$analysis_stage" --workers "${SLURM_CPUS_PER_TASK:-1}" "$@"
fi
/software/R-4.4.1-el8-x86_64/bin/Rscript --vanilla \
  code/entropy/genomewide_canonical/analyze_genomewide_entropy.R "$@"
