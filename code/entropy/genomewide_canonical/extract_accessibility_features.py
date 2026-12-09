"""Extract exact DNase/FIRE features for the consolidated R analysis.

Use the exact 1,001-bp entropy windows and assigned fibers. FIRE accessibility is
the mean union-covered fraction per fiber, not the existing 50% binary rule.
"""

import argparse
import csv
import math
import multiprocessing
import sys
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig
import pysam

from score_sequence_motifs import PROJECT, RUN, SOURCE_TABLES, read_cohort, write_table

sys.path.insert(0, str(PROJECT / "code/parsing_functions"))
from fiber_regions import fire_covered_bases


PUBLIC = PROJECT.parent / "annotations/LCL_public_data"
PEAKS = PUBLIC / "DNase_ENCFF073ORT.bed"
BIGWIG = PUBLIC / "DNase.ENCFF743ULW.bigWig"
OUTPUT = RUN / "accessibility/tables/accessibility_features.tsv"
FIRE_COLUMNS = ("gene_id", "fire_n_fibers", "fire_positive_fibers", "fire_covered_bp_sum",
                "mean_fire_fraction")


###########
# Check a file exists
##########
# 1. Return the path if it is a file; otherwise raise FileNotFoundError
def require_file(path):
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(path)
    return path



###########
# Read DNase peak summits
##########
# 1. Read the narrowPeak BED (10 columns); summit = peak start + the column-10 offset
# 2. Peaks whose offset falls outside the peak are set aside as invalid (kept for QC, not used)
# 3. Return the sorted summit positions per chromosome, and the invalid peaks
def read_summits(path):
    summits, invalid = defaultdict(list), defaultdict(list)
    with require_file(path).open() as handle:
        for number, line in enumerate(handle, 1):
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            fields = line.rstrip().split("\t")
            if len(fields) != 10:
                raise ValueError(f"Expected narrowPeak BED10 at {path}:{number}")
            chrom, start, end = fields[0], int(fields[1]), int(fields[2])
            offset = int(fields[9])
            if start < 0 or end <= start:
                raise ValueError(f"Invalid peak interval at {path}:{number}")
            if not 0 <= offset < end - start:
                invalid[chrom].append((start, end))
            else:
                summits[chrom].append(start + offset)
    return {chrom: np.sort(values) for chrom, values in summits.items()}, invalid


###########
# Mean bigWig signal over one window
##########
# 1. Return NA ("out_of_bounds") if the window is off the chromosome
# 2. Read the raw stored intervals (start, end, value) overlapping the window and trim them to it
# 3. Stop if intervals overlap or a value is negative; skip non-numeric values
# 4. Sum length x value and count the bases that have data
# 5. Mean = sum / window size if every base has data; otherwise NA ("missing_signal"), never 0
def bigwig_window_summary(track, chrom, start, end):
    if start < 0 or end <= start or chrom not in track.chroms() or end > track.chroms()[chrom]:
        return np.nan, 0, "out_of_bounds"
    observed, contributions = 0, []
    previous_end = start
    for left, right, value in track.intervals(chrom, start, end) or ():
        left, right = max(left, start), min(right, end)
        if left < previous_end or right <= left:
            raise ValueError(f"Overlapping/invalid bigWig intervals at {chrom}:{start}-{end}")
        previous_end = right
        if np.isfinite(value):
            if value < 0:
                raise ValueError("DNase signal must be nonnegative")
            observed += right - left
            contributions.append((right - left) * value)
    if observed != end - start:
        return np.nan, observed, "missing_signal"
    return math.fsum(contributions) / (end - start), observed, "complete"


###########
# Add DNase peak and signal measurements to each gene
##########
# 1. Read the DNase peak summits and open the DNase signal bigWig
# 2. Check the bigWig chromosome lengths match the cohort (GRCh38)
# 3. For each gene window: count the summits inside it (peak count and presence)
#    and the invalid peaks overlapping it
# 4. Mean DNase signal over the window with bigwig_window_summary
# 5. Join the measurements to the cohort, one row per gene
def add_dnase(cohort, peaks_path=PEAKS, bigwig_path=BIGWIG):
    summits, invalid = read_summits(peaks_path)
    excluded = sum(map(len, invalid.values()))
    print(f"DNase peaks: {sum(map(len, summits.values()))} valid summits; "
          f"excluded {excluded} invalid summit offsets", flush=True)
    records = []
    with pyBigWig.open(str(require_file(bigwig_path))) as track:
        for chrom, genes in cohort.groupby("chrom", sort=False):
            lengths = genes.chromosome_length.unique()
            if len(lengths) != 1 or track.chroms().get(chrom) != lengths[0]:
                raise ValueError(f"DNase bigWig/GRCh38 chromosome length mismatch: {chrom}")
        for gene in cohort.itertuples(index=False):
            start, end = int(gene.start1) - 1, int(gene.end1)
            points = summits.get(gene.chrom, np.array([], dtype=int))
            count = int(np.searchsorted(points, end) - np.searchsorted(points, start))
            bad_overlap = sum(left < end and right > start for left, right in invalid.get(gene.chrom, ()))
            mean, observed, status = bigwig_window_summary(track, gene.chrom, start, end)
            records.append({"gene_id": gene.gene_id, "dnase_peak_count": count,
                            "dnase_peak_present": int(count > 0),
                            "dnase_invalid_summit_overlap_count": bad_overlap,
                            "dnase_invalid_summit_records_excluded": excluded,
                            "mean_dnase_signal": mean, "dnase_observed_bp": observed,
                            "dnase_signal_status": status})
    return cohort.merge(pd.DataFrame(records), on="gene_id", how="left", validate="one_to_one")


###########
# List each sample's FIRE elements file
##########
# 1. Read the 31 samples from samples.tsv
# 2. Build the path to each sample's fire-elements.bed.gz and check it and its index exist
# 3. Return (sample name, path) pairs
def read_samples():
    samples = pd.read_csv(SOURCE_TABLES / "samples.tsv", sep="\t")
    if len(samples) != 31 or not samples.sample_name.is_unique:
        raise ValueError("Expected 31 unique saved samples")
    paths = []
    for sample in samples.itertuples(index=False):
        path = Path(sample.fire_dir) / "additional-outputs-v0.1/fire-peaks" / f"{sample.sample_name}-v0.1-fire-elements.bed.gz"
        require_file(path)
        require_file(str(path) + ".tbi")
        paths.append((sample.sample_name, str(path)))
    return paths


###########
# Read and check a gene's clustered fibers
##########
# 1. Read the gene's saved cluster-assignment file: one row per fiber (sample, read ID, cluster)
# 2. Check each fiber is unique, comes from a known sample and spans the whole window
# 3. Check the fiber, sample and cluster counts and the recomputed entropy match the saved values
# 4. Return the (sample, read ID) list; nothing is reclustered
def read_assignments(gene, sample_names):
    result, seen, clusters = [], set(), Counter()
    with require_file(gene["assignment_file"]).open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            sample, read = row["sample_name"], row["original_RID"]
            key = (sample, read)
            if sample not in sample_names or key in seen or row["RID"] != f"{sample}::{read}":
                raise ValueError(f"Invalid/duplicate assigned read for {gene['gene_id']}: {key}")
            if row["chr"] != gene["chrom"] or int(row["start"]) > gene["start1"] or int(row["end"]) < gene["end1"]:
                raise ValueError(f"Assigned read does not span {gene['gene_id']}: {key}")
            seen.add(key)
            result.append(key)
            clusters[row["cluster"]] += 1
    n = len(result)
    if not n or n != gene["n_assigned_reads"] or n != gene["n_total_unique_reads"]:
        raise ValueError(f"Saved assignment count disagrees for {gene['gene_id']}")
    if len({sample for sample, read in result}) != gene["n_samples"] or len(clusters) != gene["n_clusters"]:
        raise ValueError(f"Saved sample/cluster count disagrees for {gene['gene_id']}")
    entropy = -sum((count / n) * math.log2(count / n) for count in clusters.values())
    if not math.isclose(entropy, gene["shannon_entropy_bits"], rel_tol=0, abs_tol=1e-10):
        raise ValueError(f"Saved assignment entropy disagrees for {gene['gene_id']}")
    return result


###########
# FIRE coverage for all genes on one chromosome
##########
# 1. For each gene, read its clustered fibers and note which genes each fiber belongs to
# 2. For each sample, read its FIRE elements on this chromosome once, keeping only
#    elements of those fibers that touch a gene window
# 3. Per fiber and gene: FIRE-covered bases in the window (overlapping elements merged)
# 4. Per gene: add up the covered bases and count fibers with any FIRE
# 5. mean_fire_fraction = covered bases / (fibers x window size); check it is between 0 and 1
def fire_for_chromosome(genes, samples):
    if not genes:
        return []
    chrom = genes[0]["chrom"]
    if any(gene["chrom"] != chrom for gene in genes):
        raise ValueError("FIRE worker requires one chromosome")
    sample_names = {sample for sample, path in samples}
    targets = {sample: defaultdict(list) for sample in sample_names}
    counts = np.zeros(len(genes), dtype=np.int64)
    covered = np.zeros(len(genes), dtype=np.int64)
    positive = np.zeros(len(genes), dtype=np.int64)
    for index, gene in enumerate(genes):
        assigned = read_assignments(gene, sample_names)
        counts[index] = len(assigned)
        for sample, read in assigned:
            targets[sample][read].append(index)
    print(f"{chrom}: {len(genes)} genes, {counts.sum()} gene-fiber assignments", flush=True)
    for sample_index, (sample, path) in enumerate(samples, 1):
        require_file(path)
        require_file(path + ".tbi")
        needed = targets.pop(sample)
        if not needed:
            continue
        elements = defaultdict(list)
        with pysam.TabixFile(path) as source:
            if chrom in source.contigs:
                for line in source.fetch(chrom):
                    fields = line.split("\t", 4)
                    indices = needed.get(fields[3])
                    if indices is None:
                        continue
                    start, end = int(fields[1]), int(fields[2])
                    if start < 0 or end <= start:
                        raise ValueError(f"Invalid FIRE interval in {path}: {line}")
                    if any(start < genes[i]["end1"] and end > genes[i]["start1"] - 1 for i in indices):
                        elements[fields[3]].append((start, end))
        for read, intervals in elements.items():
            for index in needed[read]:
                gene = genes[index]
                bp = fire_covered_bases(intervals, gene["start1"] - 1, gene["end1"])
                covered[index] += bp
                positive[index] += bp > 0
        if sample_index % 8 == 0 or sample_index == len(samples):
            print(f"{chrom}: FIRE samples {sample_index}/{len(samples)}", flush=True)
    records = []
    for index, gene in enumerate(genes):
        fraction = covered[index] / (counts[index] * (gene["end1"] - gene["start1"] + 1))
        if not 0 <= fraction <= 1 or not 0 <= positive[index] <= counts[index]:
            raise ValueError(f"Invalid FIRE coverage for {gene['gene_id']}")
        records.append(dict(zip(FIRE_COLUMNS, (gene["gene_id"], int(counts[index]),
                           int(positive[index]), int(covered[index]), float(fraction)))))
    print(f"{chrom}: finished", flush=True)
    return records


###########
# Add FIRE measurements to each gene
##########
# 1. Group the valid-entropy genes by chromosome
# 2. Run fire_for_chromosome for each chromosome, in parallel when workers > 1
# 3. Join to the cohort; check every valid gene used the same fibers as clustering
#    and has a fraction between 0 and 1
# 4. fire_status = "complete" for valid genes, "excluded_entropy" for the rest
def add_fire(cohort, samples, workers):
    valid = cohort.loc[cohort.status.eq("valid")]
    tasks = [genes.to_dict("records") for chrom, genes in valid.groupby("chrom", sort=False)]
    records = []
    if workers == 1:
        for genes in tasks:
            records.extend(fire_for_chromosome(genes, samples))
    else:
        with ProcessPoolExecutor(max_workers=workers, mp_context=multiprocessing.get_context("spawn")) as pool:
            futures = [pool.submit(fire_for_chromosome, genes, samples) for genes in tasks]
            for future in as_completed(futures):
                records.extend(future.result())
    frame = cohort.merge(pd.DataFrame(records, columns=FIRE_COLUMNS), on="gene_id", how="left", validate="one_to_one")
    selected = frame.status.eq("valid")
    if not frame.loc[selected, "fire_n_fibers"].eq(frame.loc[selected, "n_assigned_reads"]).all():
        raise ValueError("FIRE denominator differs from the entropy denominator")
    if not frame.loc[selected, "mean_fire_fraction"].between(0, 1).all():
        raise ValueError("Missing or invalid FIRE result for a valid-entropy gene")
    frame["fire_status"] = np.where(selected, "complete", "excluded_entropy")
    for column in ("fire_n_fibers", "fire_positive_fibers", "fire_covered_bp_sum"):
        frame[column] = frame[column].astype("Int64")
    return frame


###########
# Extract DNase and FIRE features for all genes
##########
# 1. Read the options (workers, output path, DNase peak and bigWig files) and check the inputs exist
# 2. Read the cohort and each sample's FIRE file
# 3. Add the DNase, then the FIRE, measurements; check there is one row per gene
# 4. Write the table (analyze_genomewide_entropy.R computes all correlations and summaries)
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--output", type=Path, default=OUTPUT, help="Output feature TSV")
    parser.add_argument("--dnase-peaks", type=Path, default=PEAKS)
    parser.add_argument("--dnase-bigwig", type=Path, default=BIGWIG)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    require_file(args.dnase_peaks)
    require_file(args.dnase_bigwig)
    cohort = read_cohort()
    samples = read_samples()
    for path in cohort.loc[cohort.status.eq("valid"), "assignment_file"]:
        require_file(path)
    frame = add_fire(add_dnase(cohort, args.dnase_peaks, args.dnase_bigwig), samples, args.workers)
    assert len(frame) == len(cohort) and frame.gene_id.is_unique
    write_table(frame, args.output)
    print(f"Validated DNase/FIRE features saved to {args.output}", flush=True)


if __name__ == "__main__":
    main()
