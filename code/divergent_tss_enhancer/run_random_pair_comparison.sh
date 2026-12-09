#!/bin/bash
#SBATCH --job-name=tss_pair_comparison
#SBATCH --account=pi-spott
#SBATCH --partition=caslake
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=04:00:00
set -euo pipefail
cd /project/spott/cshan/fiber-seq
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
export LD_LIBRARY_PATH="/software/gcc-12.2.0-el8-x86_64/lib64:/software/openblas-0.3.29-el8-x86_64/lib:/software/glpk-5.0-el8-x86_64/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
export R_LIBS_USER=/project/spott/cshan/Rlibs/x86_64-pc-linux-gnu-library/4.4
pair_mpl_dir=$(mktemp -d "${TMPDIR:-/tmp}/tss-pairs-mpl.XXXXXX")
trap 'rm -rf "$pair_mpl_dir"' EXIT
export MPLCONFIGDIR="$pair_mpl_dir"
pair_python=/project/spott/cshan/envs/puffin/bin/python
pair_rscript=/software/R-4.4.1-el8-x86_64/bin/Rscript
pair_code=code/divergent_tss_enhancer
stage=${1:-all}
case "$stage" in
  prepare|motifs) "$pair_python" "$pair_code/compare_random_pairs.py" "$stage" ;;
  extract) "$pair_python" "$pair_code/compare_random_pairs.py" extract --workers "${SLURM_CPUS_PER_TASK:-4}" ;;
  chromatin) "$pair_rscript" --vanilla "$pair_code/compare_random_pairs.R" ;;
  overlap) "$pair_python" "$pair_code/compare_random_pairs_report.py" overlap ;;
  report) "$pair_python" "$pair_code/compare_random_pairs_report.py" summarize ;;
  test)
    "$pair_python" "$pair_code/test_random_pair_comparison.py"
    "$pair_rscript" --vanilla "$pair_code/test_random_pair_shared_functions.R"
    ;;
  all)
    "$pair_python" "$pair_code/compare_random_pairs.py" prepare
    "$pair_python" "$pair_code/compare_random_pairs.py" extract --workers "${SLURM_CPUS_PER_TASK:-4}"
    "$pair_rscript" --vanilla "$pair_code/compare_random_pairs.R"
    "$pair_python" "$pair_code/compare_random_pairs_report.py" overlap
    "$pair_python" "$pair_code/compare_random_pairs_report.py" summarize
    ;;
  *) echo 'Usage: run_random_pair_comparison.sh [all|prepare|motifs|extract|chromatin|overlap|report|test]' >&2; exit 2 ;;
esac
