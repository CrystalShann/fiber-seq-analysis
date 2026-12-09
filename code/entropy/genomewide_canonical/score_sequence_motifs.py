"""Sequence features and unchanged example-gene Puffin scoring at canonical TSSs."""

import argparse
import hashlib
import importlib.util
import json
import multiprocessing
import os
import re
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import pysam


PROJECT = Path("/project/spott/cshan/fiber-seq")
ROOT = PROJECT / "LCL_project/entropy/molecule_cluster_entropy/gencode_v46_autosomal_tss_1kb"
RUN = ROOT / "consensus_k15_n0.5"
SOURCE_TABLES = RUN / "source_tables"
OUTPUT = RUN / "sequence_motifs"
GENOME = Path("/project/spott/cshan/annotations/hg38.fa")
PREVIOUS_SCRIPT = PROJECT / "code/Pol2/PolII/promoter_annotation/04a_puffin_motif_scores.py"
PUFFIN_SOURCE = Path("/project/spott/cshan/envs/puffin/puffin_src")
SUMMARY = RUN / "tables/gene_molecule_cluster_entropy.tsv"
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def digest(path):
    checksum = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            checksum.update(block)
    return checksum.hexdigest()


def write_table(frame, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    frame.to_csv(temporary, sep="\t", index=False, na_rep="NA")
    os.replace(temporary, path)


def read_cohort():
    frame = pd.read_csv(SUMMARY, sep="\t")
    assert len(frame) == 19130 and frame.gene_id.is_unique
    assert frame.gene_type.eq("protein_coding").all()
    assert frame.chrom.isin([f"chr{number}" for number in range(1, 23)]).all()
    assert frame.k.eq(15).all() and frame.resolution.eq(0.5).all()
    assert frame.window_bp.eq(1001).all()
    assert frame.start1.eq(frame.tss1 - 500).all() and frame.end1.eq(frame.tss1 + 500).all()
    return frame


def composition(sequence):
    counts = {base: sequence.count(base) for base in "ACGT"}
    known = sum(counts.values())
    cpg = sequence.count("CG")
    return {
        "gc_fraction": (counts["G"] + counts["C"]) / known if known else np.nan,
        "cpg_count": cpg,
        "cpg_per_kb": 1000 * cpg / len(sequence),
        "cpg_oe": cpg * known / (counts["C"] * counts["G"]) if counts["C"] * counts["G"] else np.nan,
        "a_count": counts["A"], "t_count": counts["T"],
        "unknown_bases": len(sequence) - known,
    }


def prepare(output):
    cohort = read_cohort()
    metadata = {
        "entropy_table": str(SUMMARY), "entropy_sha256": digest(SUMMARY),
        "gene_table_sha256": digest(SOURCE_TABLES / "genes.tsv"),
        "scoring_script_sha256": digest(__file__),
        "previous_script_sha256": digest(PREVIOUS_SCRIPT),
        "puffin_source_sha256": digest(PUFFIN_SOURCE / "puffin.py"),
        "puffin_weights_sha256": digest(PUFFIN_SOURCE / "resources/puffin.pth"),
        "reference": str(GENOME), "reference_index_sha256": digest(str(GENOME) + ".fai"),
        "reference_bytes": GENOME.stat().st_size,
        "reference_modified_ns": GENOME.stat().st_mtime_ns,
        "entropy_window": [-500, 500], "puffin_output_window": [-500, 499],
        "puffin_score_window": [-10, 9], "target": "FANTOM_CAGE",
        "sequence_source": "hg38 reference, not individual haplotypes",
    }
    output.mkdir(parents=True, exist_ok=True)
    config_path = output / "parameters.json"
    if config_path.exists():
        assert json.loads(config_path.read_text()) == metadata, "Inputs changed; use a new output directory"
    else:
        config_path.write_text(json.dumps(metadata, indent=2) + "\n")
    records = []
    with pysam.FastaFile(str(GENOME)) as fasta:
        for gene in cohort.itertuples(index=False):
            sequence = fasta.fetch(gene.chrom, gene.start1 - 1, gene.end1).upper()
            assert len(sequence) == 1001
            if gene.strand == "-":
                sequence = sequence[::-1].translate(COMPLEMENT)
            offset = int(gene.strand == "-")
            left = gene.tss1 - 1 - 825 + offset
            right = gene.tss1 - 1 + 825 + offset
            complete = left >= 0 and right <= fasta.get_reference_length(gene.chrom)
            padded = fasta.fetch(gene.chrom, max(left, 0), right).upper()
            if gene.strand == "-":
                padded = padded[::-1].translate(COMPLEMENT)
            if complete:
                assert len(padded) == 1650 and padded[825] == sequence[500]
            row = {
                "gene_id": gene.gene_id, "gene_name": gene.gene_name, "chrom": gene.chrom,
                "tss1": gene.tss1, "strand": gene.strand,
                "sequence_sha256": hashlib.sha256(sequence.encode()).hexdigest(),
                "puffin_sequence_sha256": hashlib.sha256(padded.encode()).hexdigest(),
                "puffin_input_complete": complete,
                "puffin_unknown_bases": len(padded) - sum(padded.count(base) for base in "ACGT"),
                **composition(sequence),
            }
            row["core_gc_fraction"] = composition(sequence[400:601])["gc_fraction"]
            row["at_fraction"] = 1 - row["gc_fraction"]
            row["max_at_homopolymer"] = max([len(match.group()) for match in re.finditer("A+|T+", sequence)], default=0)
            reverse = sequence[::-1].translate(COMPLEMENT)
            for triplet in ("ACG", "CCG", "GCG", "TCG"):
                count = sum(len(re.findall(f"(?={triplet})", text)) for text in (sequence, reverse))
                row[f"{triplet.lower()}_per_kb"] = 1000 * count / (2 * 999)
            records.append(row)
    features = pd.DataFrame(records)
    write_table(features, output / "tables/sequence_features.tsv")
    print(f"Sequence features: {len(features)} genes; complete Puffin inputs: {features.puffin_input_complete.sum()}; "
          f"inputs containing non-ACGT bases: {features.puffin_unknown_bases.gt(0).sum()}", flush=True)
    return features


def initialize_worker():
    global previous, network, genome
    import torch

    torch.set_num_threads(1)
    origin = os.getcwd()
    try:
        spec = importlib.util.spec_from_file_location("canonical_previous_puffin", PREVIOUS_SCRIPT)
        previous = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(previous)
        network = previous.Puffin()
        network.eval()
    finally:
        os.chdir(origin)
    genome = pysam.FastaFile(str(GENOME))


def score_gene(gene):
    sequence = previous.tss_sequence(genome, gene["chrom"], int(gene["tss1"]) - 1, gene["strand"])
    assert len(sequence) == 1650
    assert hashlib.sha256(sequence.encode()).hexdigest() == gene["puffin_sequence_sha256"]
    scores, profile = previous.tss_effects(network, sequence)
    assert all(np.isfinite(value) for value in scores.values())
    dominant = max(previous.CLASS_MOTIFS, key=scores.get)
    return {
        "gene_id": gene["gene_id"], "puffin_tss0": int(gene["tss1"]) - 1,
        "puffin_sequence_sha256": gene["puffin_sequence_sha256"], **scores,
        "dominant_motif_excl_U1": dominant,
        "dominant_contribution_excl_U1": scores[dominant],
        "group_excl_U1": dominant.split()[0].replace("SP", "SP1"),
    }


def score_all(features, output, workers):
    path = output / "tables/puffin_motif_scores.tsv"
    eligible = features.loc[features.puffin_input_complete].copy()
    records = []
    if path.exists():
        saved = pd.read_csv(path, sep="\t")
        assert saved.gene_id.is_unique and saved.gene_id.isin(eligible.gene_id).all()
        expected = eligible.set_index("gene_id").loc[saved.gene_id]
        assert np.array_equal(saved.puffin_tss0.to_numpy(), expected.tss1.to_numpy() - 1)
        assert np.array_equal(saved.puffin_sequence_sha256.to_numpy(), expected.puffin_sequence_sha256.to_numpy())
        records = saved.to_dict("records")
    completed = {record["gene_id"] for record in records}
    pending = eligible.loc[~eligible.gene_id.isin(completed)].to_dict("records")
    print(f"Puffin: reusing {len(records)}; scoring {len(pending)} with {workers} workers", flush=True)
    if pending:
        with ProcessPoolExecutor(max_workers=workers, mp_context=multiprocessing.get_context("spawn"),
                                 initializer=initialize_worker) as executor:
            for record in executor.map(score_gene, pending, chunksize=1):
                records.append(record)
                if len(records) % 250 == 0:
                    write_table(pd.DataFrame(records), path)
                    print(f"Puffin completed {len(records)}/{len(eligible)} genes", flush=True)
        write_table(pd.DataFrame(records), path)
    assert len(records) == len(eligible)
    print(f"Puffin complete: {len(records)} genes -> {path}", flush=True)


def validate_previous():
    initialize_worker()
    path = PROJECT / "LCL_project/Pol2/PolII/promoter_annotation/tables/04a_puffin_motif_scores.tsv"
    saved = pd.read_csv(path, sep="\t")
    selected = pd.concat([saved.loc[saved.strand.eq(strand)].head(2) for strand in ("+", "-")])
    maximum_error = 0.0
    for gene in selected.to_dict("records"):
        sequence = previous.tss_sequence(genome, gene["chrom"], int(gene["puffin_tss0"]), gene["strand"])
        assert len(sequence) == 1650
        base = genome.fetch(gene["chrom"], int(gene["puffin_tss0"]), int(gene["puffin_tss0"]) + 1).upper()
        assert sequence[825] == (base.translate(COMPLEMENT) if gene["strand"] == "-" else base)
        scores, profile = previous.tss_effects(network, sequence)
        keys = list(scores)
        expected = np.array([gene[key] for key in keys])
        actual = np.array([scores[key] for key in keys])
        np.testing.assert_allclose(actual, expected, atol=5.1e-5, rtol=0)
        maximum_error = max(maximum_error, np.max(np.abs(actual - expected)))
        assert max(previous.CLASS_MOTIFS, key=scores.get) == gene["dominant_motif_excl_U1"]
    assert composition("ACGT")["cpg_oe"] == 4
    assert composition("AAAA")["gc_fraction"] == 0
    print(f"Validation passed: {len(selected)} prior genes, both strands; maximum rounding difference {maximum_error:.8g}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("prepare", "score", "validate"))
    parser.add_argument("--output", type=Path, default=OUTPUT)
    parser.add_argument("--workers", type=int, default=8)
    arguments = parser.parse_args()
    assert arguments.workers >= 1
    if arguments.mode == "validate":
        validate_previous()
    else:
        features = prepare(arguments.output)
        if arguments.mode == "score":
            score_all(features, arguments.output, arguments.workers)


if __name__ == "__main__":
    main()
