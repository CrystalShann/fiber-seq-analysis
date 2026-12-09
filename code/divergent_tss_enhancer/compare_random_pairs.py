#!/usr/bin/env python3
"""Matched TSS-pair comparison: prepare, extract, then summarize after the R stage.

All genomic intervals are 0-based, half-open. This adds a separate comparison;
it does not alter the existing divergent/unidirectional clusters.
"""
import argparse
import gzip
import hashlib
import json
import os
import subprocess
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

ROOT = Path('/project/spott/cshan/fiber-seq')
CODE = ROOT / 'code/divergent_tss_enhancer'
RUN = ROOT / 'LCL_project/divergent_tss_enhancer/random_pair_comparison'
PINTS = ROOT / 'LCL_project/divergent_tss_enhancer/GM12878_GROcap_PINTS_outputs'
ANN = Path('/project/spott/cshan/annotations')
SHARED = Path('/project/spott/1_Shared_projects/LCL_Fiber_seq')
SAMPLES = SHARED / 'Data/LCL_sample_metatable_merged_samples_31samples.csv'
MOTIFS = {'MA0154.5': 'EBF1', 'MA0014.4': 'PAX5', 'MA0080.7': 'SPI1',
          'MA1419.2': 'IRF4', 'MA1634.2': 'BATF', 'MA0105.4': 'NFKB1',
          'MA0107.1': 'RELA', 'MA1116.2': 'RBPJ', 'MA0507.3': 'POU2F2',
          'MA0684.3': 'RUNX3', 'MA0139.2': 'CTCF', 'MA0095.4': 'YY1'}
SEED = 20261208


def write_table(frame, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, sep='\t', index=False, na_rep='NA')


def window(chrom, left, right, identifier, group, **extra):
    center = (int(left) + int(right)) // 2
    return dict(region_id=identifier, chrom=chrom, left=int(left), right=int(right),
                center=center, start=center-500, end=center+500,
                distance=int(right)-int(left), group=group, **extra)


def prepare():
    """Enumerate real nearby unidirectional pairs, then randomly order and match.

    Controls are real pairs, not two unrelated chromosomes or invented TSSs.
    Pair distance 1..733 bp covers the observed divergent range. Disjoint 1-kb
    windows prevent duplicated loci. No orientation restriction on controls.
    """
    rng = np.random.default_rng(SEED)
    RUN.mkdir(parents=True, exist_ok=True)
    fasta = pysam.FastaFile(str(ANN / 'hg38.fa'))
    d = pd.read_csv(PINTS / 'divergent_regions.tsv', sep='\t')
    d = d[(d.high_confidence == 1) & d.chrom.isin([f'chr{i}' for i in range(1, 23)])]
    ds = pd.DataFrame([window(r.chrom, r.minus_tss_0based, r.plus_tss_0based,
                             r.region_id, 'divergent', orientation='-+')
                       for r in d.itertuples()])
    assert (ds.distance > 0).all()
    u = pd.read_csv(PINTS / 'GM12878_GROcap_GRCh38_1_unidirectional_peaks.bed',
                    sep='\t', header=None)
    controls = []
    for chrom, g in u.groupby(0):
        if chrom not in set(ds.chrom):
            continue
        g = g.sort_values(7).reset_index(drop=True)
        for i in range(len(g)):
            for j in range(i+1, len(g)):
                a, b = int(g.loc[i, 7]), int(g.loc[j, 7])
                if b-a > ds.distance.max():
                    break
                if b > a:
                    controls.append(window(chrom, a, b, f'random_pair_{len(controls)+1:04d}',
                                           'random_pair', orientation=g.loc[i, 5]+g.loc[j, 5]))
    cs = pd.DataFrame(controls)
    counts = dict(autosomal_high_confidence_divergent=len(ds), candidate_random_pairs=len(cs))
    for frame in (ds, cs):
        seq = [fasta.fetch(r.chrom, r.start, r.end).upper() for r in frame.itertuples()]
        frame['gc'] = [(s.count('G')+s.count('C'))/1000 for s in seq]
        frame['n_fraction'] = [s.count('N')/1000 for s in seq]
    # Exclude controls whose 1-kb window intersects any high-confidence divergent window.
    contaminated = []
    for r in cs.itertuples():
        z = ds[ds.chrom == r.chrom]
        contaminated.append(bool(((z.start < r.end) & (z.end > r.start)).any()))
    cs['overlaps_divergent_window'] = contaminated
    write_table(cs, RUN / 'candidate_random_pairs.tsv')
    cs = cs[(~cs.overlaps_divergent_window) & (cs.n_fraction == 0)]
    ds = ds[ds.n_fraction == 0]
    counts['uncontaminated_random_pairs'] = len(cs)
    selected, occupied = [], {}
    def free(r):
        return all(r.end <= a or r.start >= b for a, b in occupied.get(r.chrom, []))
    for ci in rng.permutation(cs.index):
        c = cs.loc[ci]
        if not free(c):
            continue
        candidates = ds[(ds.chrom == c.chrom) &
                        ((ds.distance-c.distance).abs() <= max(30, .2*c.distance)) &
                        ((ds.gc-c.gc).abs() <= .05)]
        candidates = candidates.loc[[i for i, row in candidates.iterrows() if free(row)]]
        if candidates.empty:
            continue
        # Random tie-breaking, then nearest joint distance/GC match within calipers.
        candidates = candidates.iloc[rng.permutation(len(candidates))]
        score = ((candidates.distance-c.distance)/max(30, .2*c.distance))**2 + ((candidates.gc-c.gc)/.05)**2
        r = candidates.loc[score.idxmin()]
        match_id = f'match_{len(selected)//2+1:04d}'
        for row in (r, c):
            item = row.to_dict(); item['match_id'] = match_id; selected.append(item)
            occupied.setdefault(row.chrom, []).append((row.start, row.end))
    regions = pd.DataFrame(selected).drop(columns=['overlaps_divergent_window'], errors='ignore')
    assert not regions.region_id.duplicated().any()
    assert regions.groupby('match_id').size().eq(2).all()
    write_table(regions, RUN / 'regions.tsv')
    counts['matched_pairs'] = len(regions)//2
    counts.update(seed=SEED, distance_caliper='max(30 bp, 20% of control separation)',
                  gc_caliper=.05, max_reads_per_sample_locus=10,
                  control='randomly ordered real nearby unidirectional TSS pairs; any orientation',
                  matching='chromosome, separation, GC; disjoint 1-kb windows; no divergent/control overlap')
    (RUN / 'design.json').write_text(json.dumps(counts, indent=2)+'\n')
    print(json.dumps(counts, indent=2), flush=True)
    scan_motifs()


def scan_motifs():
    regions = pd.read_csv(RUN/'regions.tsv', sep='\t')
    fasta = pysam.FastaFile(str(ANN / 'hg38.fa'))
    with open(RUN / 'regions.fa', 'w') as out:
        for r in regions.itertuples():
            out.write(f'>{r.region_id}\n{fasta.fetch(r.chrom, r.start, r.end).upper()}\n')
    library = (ANN / 'JASPAR2026_CORE_vertebrates_non-redundant_pfms_meme.txt').read_text()
    pieces = library.split('\nMOTIF ')
    chosen = [x for x in pieces[1:] if x.split()[0] in MOTIFS]
    assert len(chosen) == len(MOTIFS)
    (RUN / 'lcl_motifs.meme').write_text(pieces[0] + ''.join('\nMOTIF '+x for x in chosen))
    # One pooled, strand-symmetric zeroth-order background for both groups.
    gc = float(regions.gc.mean())
    (RUN / 'background.txt').write_text(f'A {(1-gc)/2:.8f}\nC {gc/2:.8f}\nG {gc/2:.8f}\nT {(1-gc)/2:.8f}\n')
    fimo = '/project/spott/cshan/tools/meme-5.5.9-install/bin/fimo'
    with open(RUN / 'fimo.tsv', 'w') as out, open(RUN / 'fimo.log', 'w') as err:
        subprocess.run([fimo, '--text', '--thresh', '0.0001', '--bfile', str(RUN/'background.txt'),
                        str(RUN/'lcl_motifs.meme'), str(RUN/'regions.fa')], stdout=out, stderr=err, check=True)
    hits = pd.read_csv(RUN/'fimo.tsv', sep='\t', comment='#')
    hits = hits.rename(columns={'sequence_name': 'region_id', 'start': 'local_start1', 'stop': 'local_end1'})
    hits = hits.merge(regions[['region_id', 'chrom', 'start', 'left', 'right']], on='region_id', validate='many_to_one')
    hits['motif_start'] = hits.start+hits.local_start1-1
    hits['motif_end'] = hits.start+hits.local_end1
    hits['tf'] = hits.motif_id.map(MOTIFS)
    hits['in_core'] = (hits.motif_start >= hits.left) & (hits.motif_end <= hits.right+1)
    hits = hits.sort_values('p-value').drop_duplicates(['region_id', 'motif_id', 'motif_start', 'motif_end'])
    hits['hit_id'] = np.arange(len(hits))
    write_table(hits, RUN/'motif_hits.tsv')


def blocks(fields, kind):
    """Decode original boundaries; fibertools has two sentinel blocks, HMM has none."""
    if kind == 'hmm':
        assert len(fields) == 10
        count, starts, sizes = int(fields[7]), fields[8], fields[9]
    else:
        assert len(fields) == 12
        count, starts, sizes = int(fields[9]), fields[11], fields[10]
    starts = [int(x) for x in starts.rstrip(',').split(',') if x]
    sizes = [int(x) for x in sizes.rstrip(',').split(',') if x]
    assert len(starts) == len(sizes) == count
    if kind != 'hmm':
        starts, sizes = starts[1:-1], sizes[1:-1]
    origin, end = int(fields[1]), int(fields[2])
    result = sorted(set((origin+a, origin+a+b) for a, b in zip(starts, sizes) if b > 0))
    assert all(origin <= a < b <= end for a, b in result)
    return result


def records(tabix, r):
    """Longest overlapping alignment per physical read, before full-span selection."""
    out = {}
    for line in tabix.fetch(r.chrom, r.start, r.end):
        f = line.split('\t'); read = f[3]
        if read not in out or int(f[2])-int(f[1]) > int(out[read][2])-int(out[read][1]):
            out[read] = f
    return out


def overlap50(fp, motif, reciprocal=False):
    overlap = max(0, min(fp[1], motif[1])-max(fp[0], motif[0]))
    return 2*overlap >= motif[1]-motif[0] and (not reciprocal or 2*overlap >= fp[1]-fp[0])


def extract_chromosome(chrom):
    regions = pd.read_csv(RUN/'regions.tsv', sep='\t').query('chrom == @chrom')
    samples = pd.read_csv(SAMPLES)
    reads, nucs, tfs, qc = [], [], [], []
    for sample in samples.itertuples():
        sn = sample.sample_name
        prefix = Path(sample.fire_dir) / 'extracted_results'
        paths = {k: prefix/f'{k}_by_chr'/f'{sn}.ft_extracted_{k}.{chrom}.bed.gz' for k in ['nuc', 'm6a']}
        paths['hmm'] = SHARED/'FiberHMM/merged'/sn/'joint_trained_results'/f'{sn}_{chrom}_fp.bed.gz'
        handles = {k: pysam.TabixFile(str(v)) for k, v in paths.items()}
        for r in regions.itertuples():
            raw = records(handles['nuc'], r)
            eligible = {k:v for k,v in raw.items() if int(v[1]) <= r.start and int(v[2]) >= r.end}
            # Stable seeded hash ranks: reproducible across worker counts and iteration order.
            keep = sorted(eligible, key=lambda rid: hashlib.sha256(f'{SEED}|{r.region_id}|{sn}|{rid}'.encode()).digest())[:10]
            m6a, hmm = records(handles['m6a'], r), records(handles['hmm'], r)
            qc.append(dict(region_id=r.region_id, sample_name=sn, eligible_reads=len(eligible), sampled_reads=len(keep)))
            for rid in keep:
                f = eligible[rid]; uid = f'{r.region_id}::{sn}::{rid}'
                mb, hb = m6a.get(rid), hmm.get(rid)
                m_ok = mb is not None and mb[1:3] == f[1:3]
                h_ok = hb is not None and hb[1:3] == f[1:3]
                calls = [b-1-r.start for a,b in blocks(mb,'m6a') if r.start <= b-1 < r.end] if m_ok else []
                reads.append(dict(region_id=r.region_id, RID=uid, original_RID=rid, sample_name=sn,
                                  match_id=r.match_id, group=r.group, read_start=int(f[1]), read_end=int(f[2]),
                                  m6a_available=m_ok, hmm_available=h_ok, m6a_offsets=','.join(map(str,calls))))
                for a,b in blocks(f,'nuc'):
                    if a < r.end and b > r.start:
                        nucs.append(dict(region_id=r.region_id, RID=uid, sample_name=sn, fp_class='nucleosome',
                                         fp_start=a, fp_end=b, fp_size=b-a, rel_start=a-r.center,
                                         rel_end=b-1-r.center, rel_mid=(a+b-1)/2-r.center,
                                         fully_contained=a >= r.start and b <= r.end))
                if h_ok:
                    for a,b in blocks(hb,'hmm'):
                        if 10 <= b-a <= 30 and a >= r.start and b <= r.end:
                            tfs.append(dict(region_id=r.region_id, RID=uid, sample_name=sn,
                                            fp_start=a, fp_end=b, fp_size=b-a,
                                            in_core=a >= r.left and b <= r.right+1))
        for h in handles.values():
            h.close()
        print(f'{chrom}: {sn}, cumulative reads={len(reads)}', flush=True)
    for name, data in [('reads',reads), ('nucleosomes',nucs), ('tf_footprints',tfs), ('coverage',qc)]:
        write_table(pd.DataFrame(data), RUN/'parts'/f'{chrom}_{name}.tsv.gz')
    return dict(chrom=chrom, reads=len(reads), nucleosomes=len(nucs), tf_footprints=len(tfs))


def extract(workers):
    chroms = pd.read_csv(RUN/'regions.tsv',sep='\t').chrom.unique().tolist()
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for result in pool.map(extract_chromosome, chroms):
            print(result, flush=True)
    for name in ['reads', 'nucleosomes', 'tf_footprints', 'coverage']:
        write_table(pd.concat([pd.read_csv(RUN/'parts'/f'{c}_{name}.tsv.gz', sep='\t') for c in chroms],
                             ignore_index=True), RUN/f'{name}.tsv.gz')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=['prepare', 'motifs', 'extract'])
    parser.add_argument('--workers', type=int, default=4)
    args = parser.parse_args()
    if args.stage == 'prepare':
        prepare()
    elif args.stage == 'motifs':
        scan_motifs()
    else:
        extract(args.workers)
