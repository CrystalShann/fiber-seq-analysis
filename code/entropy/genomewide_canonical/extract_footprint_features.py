#!/usr/bin/env python3
"""Count FiberHMM footprints on the saved canonical-promoter entropy fibers.

Only extraction is done here. analyze_genomewide_entropy.R computes counts per
fiber, Spearman correlations and entropy-group summaries from the resulting TSV.
"""

import argparse
import csv
import gzip
import multiprocessing
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

from score_sequence_motifs import RUN, SOURCE_TABLES, read_cohort, write_table

SHARED = Path("/project/spott/1_Shared_projects/LCL_Fiber_seq")
METADATA = SHARED / "Data/LCL_sample_metatable_merged_samples_31samples.csv"
BINS = ("10-<30 bp", "30-<60 bp", "60-80 bp")
OUTPUT = RUN / "footprints/tables/gene_footprint_counts.tsv"


###########
# Match the requested samples to the saved entropy cohort
##########
# Read the specified 31-sample metadata, not all sample directories under FiberHMM.
def read_samples():
    samples = pd.read_csv(METADATA).sample_name.tolist()
    saved = pd.read_csv(SOURCE_TABLES / "samples.tsv", sep="\t").sample_name.tolist()
    if len(samples) != 31 or len(set(samples)) != 31 or set(samples) != set(saved):
        raise ValueError("Metadata and saved entropy sample cohorts differ")
    return samples


###########
# Count all genes on one chromosome
##########
# 1. Map each (sample, original read ID) to the genes whose assignments contain it
# 2. Stream each sample/chromosome file once, decoding only the assigned read IDs
# 3. FiberHMM v1 BED10 columns are chr,start,end,RID,thickStart,thickEnd,rgb,
#    blockCount,blockStarts,blockSizes. ALL blocks are real, including first/last.
# 4. Use BED [start1 - 1, end1) for the inclusive TSS -500..+500 window. A call
#    must be fully contained; classify its original size without clipping.
# 5. Count distinct (read, start, end) calls once per gene. The 30/60 bp edges go
#    into the upper bin; 80 bp is included. Overlapping genes can reuse a call.
# 6. An available fiber with no qualifying calls contributes zero. Any missing
#    fiber record makes that gene's counts NA, so it cannot bias correlations.
def count_chromosome(genes, samples):
    chrom = genes[0]["chrom"]
    targets = {sample: defaultdict(list) for sample in samples}
    expected = np.zeros(len(genes), dtype=np.int64)
    matched = np.zeros(len(genes), dtype=np.int64)
    counts = np.zeros((len(genes), len(BINS)), dtype=np.int64)
    starts = [int(g["start1"]) - 1 for g in genes]
    ends = [int(g["end1"]) for g in genes]
    for i, gene in enumerate(genes):
        identities = set()
        with open(gene["assignment_file"]) as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                key = row["sample_name"], row["original_RID"]
                if key in identities or key[0] not in targets or row["RID"] != "::".join(key):
                    raise ValueError(f"Invalid/duplicate assignment: {gene['gene_id']}, {key}")
                if row["chr"] != chrom or int(row["start"]) > gene["start1"] or int(row["end"]) < gene["end1"]:
                    raise ValueError(f"Assignment does not span window: {gene['gene_id']}, {key}")
                identities.add(key)
                targets[key[0]][key[1]].append(i)
        expected[i] = len(identities)
        if expected[i] != int(gene["n_assigned_reads"]):
            raise ValueError(f"Assignment count differs: {gene['gene_id']}")
    print(f"{chrom}: {len(genes)} genes, {expected.sum()} gene-fiber assignments", flush=True)

    for sample in samples:
        needed = targets.pop(sample)
        if not needed:
            continue
        path = SHARED / "FiberHMM/merged" / sample / "joint_trained_results" / f"{sample}_{chrom}_fp.bed.gz"
        observed = {}
        with gzip.open(path, "rt") as handle:
            for line in handle:
                fields = line.rstrip("\n").split("\t", 4)
                read = fields[3]
                indices = needed.get(read)
                if indices is None:
                    continue
                if read not in observed:
                    observed[read] = set()
                    for i in indices:
                        matched[i] += 1
                seen_calls = observed[read]
                fields = fields[:4] + fields[4].split("\t")
                if len(fields) != 10 or fields[0] != chrom:
                    raise ValueError(f"Expected FiberHMM BED10: {path}, {read}")
                offsets = [int(x) for x in fields[8].rstrip(",").split(",") if x]
                sizes = [int(x) for x in fields[9].rstrip(",").split(",") if x]
                if len(offsets) != len(sizes) or len(sizes) != int(fields[7]):
                    raise ValueError(f"Inconsistent footprint blocks: {path}, {read}")
                origin = int(fields[1])
                for offset, size in zip(offsets, sizes):
                    if size < 10 or size > 80:
                        continue
                    start, end = origin + offset, origin + offset + size
                    call = (start, end)
                    if call in seen_calls:
                        continue
                    size_bin = 0 if size < 30 else 1 if size < 60 else 2
                    retained = False
                    for i in indices:
                        if start >= starts[i] and end <= ends[i]:
                            counts[i, size_bin] += 1
                            retained = True
                    if retained:
                        seen_calls.add(call)
        print(f"{chrom}: {sample}: {len(observed)}/{len(needed)} assigned read IDs found", flush=True)

    rows = []
    for i, gene in enumerate(genes):
        complete = matched[i] == expected[i]
        for j, size_bin in enumerate(BINS):
            rows.append({"gene_id": gene["gene_id"], "footprint_size_bin": size_bin,
                "n_assigned_fibers": expected[i], "n_matched_fibers": matched[i],
                "n_missing_fibers": expected[i] - matched[i],
                "footprint_status": "complete" if complete else "missing_fiber_records",
                "total_footprints": int(counts[i, j]) if complete else np.nan})
    print(f"{chrom}: finished; {int((matched != expected).sum())} incomplete genes", flush=True)
    return rows


###########
# Extract counts and keep explicit exclusions in the full cohort
##########
# Only valid-entropy genes are counted, including H = 0. Retain all other genes
# as excluded_entropy rows with NA features. Save full-precision cohort metadata
# so the R stage can verify that reused features belong to the current analysis.
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--output", type=Path, default=OUTPUT, help="Output count TSV")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    cohort, samples = read_cohort(), read_samples()
    genes = cohort[cohort.status.eq("valid")]
    groups = [group.to_dict("records") for _, group in genes.groupby("chrom", sort=False)]
    rows = []
    with ProcessPoolExecutor(max_workers=args.workers, mp_context=multiprocessing.get_context("spawn")) as pool:
        futures = [pool.submit(count_chromosome, group, samples) for group in groups]
        for future in as_completed(futures):
            rows.extend(future.result())
    features = pd.DataFrame(rows)
    frame = cohort.merge(pd.DataFrame({"footprint_size_bin": BINS}), how="cross").merge(
        features, on=["gene_id", "footprint_size_bin"], how="left", validate="one_to_one")
    frame.loc[frame.status.ne("valid"), "footprint_status"] = "excluded_entropy"
    write_table(frame, args.output)
    print(f"Footprint counts saved to {args.output}", flush=True)


if __name__ == "__main__":
    main()
