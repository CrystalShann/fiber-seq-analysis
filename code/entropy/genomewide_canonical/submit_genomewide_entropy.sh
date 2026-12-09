#!/bin/bash
set -euo pipefail
project=/project/spott/cshan/fiber-seq
output="${GENOMEWIDE_OUT:-$project/LCL_project/entropy/molecule_cluster_entropy/gencode_v46_autosomal_tss_1kb/consensus_k15_n0.5}"
concurrent_tasks="${GENOMEWIDE_CONCURRENT_TASKS:-8}"
batch_size="${GENOMEWIDE_BATCH_SIZE:-100}"
runner="$project/code/entropy/genomewide_canonical/run_genomewide_entropy.sh"
if ! [[ "$concurrent_tasks" =~ ^[1-9][0-9]*$ && "$batch_size" =~ ^[1-9][0-9]*$ ]]; then
  printf '%s\n' 'GENOMEWIDE_CONCURRENT_TASKS and GENOMEWIDE_BATCH_SIZE must be positive integers' >&2
  exit 1
fi
bash "$runner" prepare --out "$output" --batch-size "$batch_size"
mkdir -p "$output/logs"
last_batch=$(awk -v size="$batch_size" 'END {print int((NR - 2) / size)}' "$output/source_tables/genes.tsv")
array_job=$(sbatch --parsable --array="0-${last_batch}%${concurrent_tasks}" \
  --output="$output/logs/cluster_%A_%a.log" "$runner" run --out "$output")
array_job="${array_job%%;*}"
printf 'Clustering array: %s\n' "$array_job"
collect_job=$(sbatch --parsable --dependency="afterok:${array_job}" --cpus-per-task=1 --mem=16G \
  --time=02:00:00 --job-name=entropy_collect --output="$output/logs/collect_%j.log" \
  "$runner" collect --out "$output")
collect_job="${collect_job%%;*}"
printf 'Aggregation job: %s\nResults: %s\n' "$collect_job" "$output"
