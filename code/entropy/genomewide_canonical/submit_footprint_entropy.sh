#!/bin/bash
# Submit TF-footprint/entropy-group summaries, reusing saved counts by default.
# Uses the common launcher's environment, pi-spott/caslake, 8 CPUs, 32 GB, 12 h.
# Arguments are analysis options, e.g. --reuse-features or --output DIRECTORY.
# --recount counts the existing FiberHMM BED calls again; no BAM extraction runs.
# Set FOOTPRINT_LOG_DIR to redirect Slurm logs (useful for a scratch run).
set -euo pipefail
project=/project/spott/cshan/fiber-seq
runner="$project/code/entropy/genomewide_canonical/run_genomewide_analysis.sh"
log_dir="${FOOTPRINT_LOG_DIR:-$project/LCL_project/entropy/molecule_cluster_entropy/gencode_v46_autosomal_tss_1kb/consensus_k15_n0.5/logs}"
tables="$project/LCL_project/entropy/molecule_cluster_entropy/gencode_v46_autosomal_tss_1kb/consensus_k15_n0.5/footprints/tables"
input=""
reuse=false
recount=false
analysis_args=()
while (( $# )); do
  case "$1" in
    --recount) recount=true; shift ;;
    --reuse-features) reuse=true; analysis_args+=("$1"); shift ;;
    --output|--input)
      if [[ $# -lt 2 || "$2" == --* ]]; then
        printf 'Missing value for %s\n' "$1" >&2
        exit 1
      fi
      if [[ "$1" == --output ]]; then tables="$2"; else input="$2"; fi
      analysis_args+=("$1" "$2")
      shift 2 ;;
    *) analysis_args+=("$1"); shift ;;
  esac
done
if [[ "$recount" == true && ( "$reuse" == true || -n "$input" ) ]]; then
  printf '%s\n' '--recount cannot be combined with --reuse-features or --input' >&2
  exit 1
fi
counts="${input:-$tables/gene_footprint_counts.tsv}"
if [[ "$recount" == false && "$reuse" == false && -r "$counts" && -s "$counts" ]]; then
  analysis_args+=(--reuse-features)
  reuse=true
fi
if [[ "$reuse" == true ]]; then
  printf 'Reusing saved TF-footprint counts: %s\n' "$counts"
else
  printf 'Counting existing FiberHMM BED calls (no BAM extraction).\n'
fi
mkdir -p "$log_dir"
job=$(sbatch --parsable --job-name=entropy_footprints \
  --output="$log_dir/footprints_%j.log" "$runner" footprints "${analysis_args[@]}")
job="${job%%;*}"
printf 'Footprint analysis job: %s\nLog: %s/footprints_%s.log\n' "$job" "$log_dir" "$job"
