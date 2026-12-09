#!/usr/bin/env python3
"""Extract strand-oriented deepTools matrices; plotting stays in the R report."""

import argparse
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile
import warnings

import numpy as np
import pandas as pd
import pyBigWig


PROJECT = Path('/project/spott/cshan/fiber-seq')
RUN = PROJECT / 'LCL_project/entropy/molecule_cluster_entropy/gencode_v46_autosomal_tss_1kb/consensus_k15_n0.5'
CHIP = Path('/project/spott/cshan/annotations/LCL_public_data/histone_chip')
DEEPTOOLS = Path('/project/spott/cshan/envs/deeptools/bin/computeMatrix')
MARKS = ['H3K4me3', 'H3K27ac', 'H3K27me3', 'H3K9me3']
FLANK, BIN = 2000, 50


def file_hash(path, algorithm='sha256'):
    """Hash an input in chunks to identify the exact data used without loading it all."""
    digest = hashlib.new(algorithm)
    with open(path, 'rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def load_cohort(run):
    """Retain valid entropy, verify saved quartiles, and order genes from low to high."""
    cohort = pd.read_csv(run / 'tables/gene_molecule_cluster_entropy.tsv', sep='\t')
    assert len(cohort) == 19130 and cohort.gene_id.is_unique
    assert (cohort.window_bp == 1001).all()
    assert (cohort.start1 == cohort.tss1 - 500).all()
    assert (cohort.end1 == cohort.tss1 + 500).all()
    assert (cohort.gene_type == 'protein_coding').all()
    assert cohort.chrom.isin(['chr' + str(i) for i in range(1, 23)]).all()
    assert (cohort.k == 15).all() and (cohort.resolution == 0.5).all()
    genes = cohort.loc[cohort.status == 'valid', [
        'gene_id', 'gene_name', 'chrom', 'tss1', 'strand', 'chromosome_length',
        'shannon_entropy_bits', 'n_clusters', 'n_assigned_reads']].copy()
    assert np.isfinite(genes.shannon_entropy_bits).all()
    assert (genes.shannon_entropy_bits >= 0).all() and (genes.n_assigned_reads > 20).all()
    assert (genes.loc[genes.n_clusters == 1, 'shannon_entropy_bits'] == 0).all()
    assert genes.strand.isin(['+', '-']).all()
    low, high = np.quantile(genes.shannon_entropy_bits, [0.25, 0.75], method='linear')
    genes['entropy_group'] = np.where(genes.shannon_entropy_bits <= low, 'low',
                                    np.where(genes.shannon_entropy_bits >= high, 'high', 'middle'))
    saved = pd.read_csv(run / 'tables/entropy_quartile_genes.tsv', sep='\t')
    expected = genes.loc[genes.entropy_group != 'middle', ['gene_id', 'entropy_group']]
    assert set(map(tuple, saved[['gene_id', 'entropy_group']].values)) == set(map(tuple, expected.values))
    genes = genes.sort_values(['shannon_entropy_bits', 'gene_id']).reset_index(drop=True)
    genes['tss0'] = genes.tss1 - 1
    # deepTools uses BED start on + and BED end on - for a TSS reference point.
    # A 1-bp TSS BED thus gives reflected base offsets -2000..1999 on both strands.
    genes['reference_boundary0'] = genes.tss0 + (genes.strand == '-').astype(int)
    genes['profile_start0'] = genes.reference_boundary0 - FLANK
    genes['profile_end0'] = genes.reference_boundary0 + FLANK
    genes['profile_in_bounds'] = (genes.profile_start0 >= 0) & (genes.profile_end0 <= genes.chromosome_length)
    return genes, {'low_max_bits': float(low), 'high_min_bits': float(high)}


def load_tracks(chip, metadata_path, genes):
    """Match local files to verified ENCODE metadata, checksums and GRCh38 lengths."""
    manifest = pd.read_csv(chip / 'files.tsv', sep='\t').set_index('mark').loc[MARKS]
    with open(metadata_path) as handle:
        metadata = {item['target']: item for item in json.load(handle)}
    tracks = []
    for mark, row in manifest.iterrows():
        item = metadata[mark]
        assert item['accession'] == row['file'] and item['dataset'] == row.experiment
        assert item['assembly'] == 'GRCh38' and item['output_type'] == 'fold change over control'
        assert item['biosample_summary'] == 'Homo sapiens GM12878'
        assert item['md5sum'] == row.md5
        path = chip / (mark + '_' + row['file'] + '.bigWig')
        assert file_hash(path, 'md5') == row.md5, str(path) + ': checksum mismatch'
        with pyBigWig.open(str(path)) as bw:
            for chrom, length in genes[['chrom', 'chromosome_length']].drop_duplicates().itertuples(index=False):
                assert bw.chroms(chrom) == length, str(path) + ': chromosome length mismatch'
        tracks.append(dict(item, mark=mark, path=str(path)))
    return tracks


def read_matrix(path, genes):
    """Read deepTools' six-decimal matrix and verify every gene, strand and bin."""
    with gzip.open(path, 'rt') as handle:
        header = json.loads(handle.readline()[1:])
    frame = pd.read_csv(path, sep='\t', skiprows=1, header=None)
    assert frame.shape == (len(genes), 6 + len(MARKS) * 2 * FLANK // BIN)
    assert frame[3].tolist() == genes.gene_id.tolist()
    assert frame[0].tolist() == genes.chrom.tolist()
    assert frame[1].astype(int).tolist() == genes.tss0.tolist()
    assert frame[2].astype(int).tolist() == (genes.tss0 + 1).tolist()
    assert frame[5].tolist() == genes.strand.tolist()
    assert header['sample_labels'] == MARKS
    assert header['sample_boundaries'] == [0, 80, 160, 240, 320]
    return frame.iloc[:, 6:].to_numpy(dtype=float)


def audit_signal(genes, tracks, matrix):
    """Check per-base completeness and independently validate oriented bins for all genes."""
    records = []
    bins = 2 * FLANK // BIN
    for mark_index, track in enumerate(tracks):
        complete = np.zeros(len(genes), dtype=bool)
        largest_error = 0.0
        with pyBigWig.open(track['path']) as bw:
            for index, gene in enumerate(genes.itertuples(index=False)):
                observed = 0
                error = np.nan
                if gene.profile_in_bounds:
                    values = np.asarray(bw.values(gene.chrom, gene.profile_start0, gene.profile_end0, numpy=True), dtype=float)
                    assert len(values) == 2 * FLANK
                    finite = np.isfinite(values)
                    observed = int(finite.sum())
                    assert (values[finite] >= 0).all(), 'Negative fold-enrichment signal'
                    # Missing positions are counted, never converted to zero.
                    if gene.strand == '-':
                        values = values[::-1]
                    with warnings.catch_warnings():
                        warnings.simplefilter('ignore', RuntimeWarning)
                        expected = np.nanmean(values.reshape(bins, BIN), axis=1)
                    actual = matrix[index, mark_index * bins:(mark_index + 1) * bins]
                    np.testing.assert_allclose(actual, expected, rtol=0, atol=5.1e-7, equal_nan=True,
                                               err_msg=gene.gene_id + ' ' + track['mark'])
                    if np.isfinite(expected).any():
                        error = float(np.nanmax(np.abs(expected - actual)))
                        largest_error = max(largest_error, error)
                complete[index] = observed == 2 * FLANK
                records.append({'gene_id': gene.gene_id, 'mark': track['mark'],
                                'observed_bp': observed, 'expected_bp': 2 * FLANK,
                                'signal_status': 'complete' if complete[index] else
                                ('partial_or_missing' if gene.profile_in_bounds else 'out_of_bounds'),
                                'max_bin_validation_error': error})
        genes[track['mark'] + '_complete'] = complete
        print(f"{track['mark']}: {sum(complete)}/{len(genes)} complete; maximum bin error {largest_error:.3g}", flush=True)
    genes['plot_eligible'] = genes[[mark + '_complete' for mark in MARKS]].all(axis=1)
    return pd.DataFrame(records)



def main():
    """Run deepTools and validation; the R entry point publishes summaries and final parameters."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run', type=Path, default=RUN)
    parser.add_argument('--chip', type=Path, default=CHIP)
    parser.add_argument('--output', type=Path)
    parser.add_argument('--encode-metadata', type=Path)
    parser.add_argument('--workers', type=int, default=1)
    args = parser.parse_args()
    output = args.output or args.run / 'histone_chip'
    metadata_path = args.encode_metadata or output / 'encode_file_metadata.json'
    output.mkdir(parents=True, exist_ok=True)
    genes, cutoffs = load_cohort(args.run)
    tracks = load_tracks(args.chip, metadata_path, genes)
    version = subprocess.check_output([str(DEEPTOOLS), '--version'], text=True).strip()
    with tempfile.TemporaryDirectory(prefix='extract-', dir=output) as temporary:
        work = Path(temporary)
        bed = work / 'tss_entropy_ordered.bed'
        with open(bed, 'w') as handle:
            writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
            for gene in genes.itertuples(index=False):
                writer.writerow([gene.chrom, gene.tss0, gene.tss0 + 1, gene.gene_id, 0, gene.strand])
        matrix_path = work / 'tss_histone_matrix.gz'
        command = [str(DEEPTOOLS), 'reference-point', '--referencePoint', 'TSS',
                   '-R', str(bed), '-S', *[track['path'] for track in tracks],
                   '-b', str(FLANK), '-a', str(FLANK), '--binSize', str(BIN),
                   '--averageTypeBins', 'mean', '--sortRegions', 'keep',
                   '--samplesLabel', *MARKS, '--numberOfProcessors', str(args.workers),
                   '-o', str(matrix_path)]
        print(f'Extracting {len(genes)} promoters with {version}', flush=True)
        subprocess.run(command, check=True)
        matrix = read_matrix(matrix_path, genes)
        qc = audit_signal(genes, tracks, matrix)
        genes.to_csv(work / 'genes.tsv', sep='\t', index=False, na_rep='NA')
        qc.to_csv(work / 'signal_coverage.tsv', sep='\t', index=False, na_rep='NA')
        parameters = dict(
            assembly='GRCh38', biosample='GM12878', signal='fold change over control',
            marks=MARKS, flank_bp=FLANK, bin_bp=BIN, bins_per_mark=80,
            entropy_cutoffs=cutoffs, n_valid_genes=len(genes),
            n_plot_genes=int(genes.plot_eligible.sum()),
            n_plot_zero_entropy=int(((genes.shannon_entropy_bits == 0) & genes.plot_eligible).sum()),
            groups=genes.loc[genes.plot_eligible].groupby('entropy_group').size().to_dict(),
            entropy_sha256=file_hash(args.run / 'tables/gene_molecule_cluster_entropy.tsv'),
            quartiles_sha256=file_hash(args.run / 'tables/entropy_quartile_genes.tsv'),
            script_sha256=file_hash(__file__), tracks=tracks, deeptools_version=version,
            coordinate_rule='1-bp BED TSS; anchor BED start on +, BED end on -; reverse - values',
            eligibility='all 4000 profile bases finite in all four tracks; zero signals retained',
            profile_summary='arithmetic mean of raw bin signals, equal weight per gene',
            heatmap='log2(1 + bin signal); per-mark 99th percentile cap for display only',
            bootstrap_replicates=0)
        with open(work / 'extraction_parameters.json', 'w') as handle:
            json.dump(parameters, handle, indent=2)
        # Publish extraction metadata last. R publishes parameters.json after summaries succeed.
        for path in work.iterdir():
            if path.name != 'extraction_parameters.json':
                os.replace(path, output / path.name)
        os.replace(work / 'extraction_parameters.json', output / 'extraction_parameters.json')
        print(json.dumps({key: parameters[key] for key in ['n_valid_genes', 'n_plot_genes', 'n_plot_zero_entropy', 'groups']}, indent=2), flush=True)


if __name__ == '__main__':
    main()
