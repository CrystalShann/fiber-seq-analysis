"""Per-position Puffin GRO-cap effects around every scored TSS, for the
Fig-2-style track plots (plot_puffin_effect_profiles.R).

Same observations and sequences as puffin_all_clustered_reads: prepare_sequence
is reused and every TSS's -10..+9 means are checked against table/tss_scores.tsv.
Positions and motif strand are oriented to the focal TSS: minus-strand TSSs are
flipped and their X+/X- rows swapped, so '+' is always the motif orientation
acting on the focal TSS. Profiles are summed per class, cluster and read
dominant motif over TSS -500..+500; mean_effect = effect_sum / n_tss.

SLURM array task i of --tasks N scores reads[i::N] into a scratch .npz part;
--combine --tasks N sums the parts into table/puffin_effect_profiles.tsv.gz.
"""
import argparse
import contextlib
import os
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pysam
import torch
from puffin_read_pilot import SRC, SAMPLES, resolve_bams
from puffin_all_clustered_reads import FAMILIES, OUT, load_inputs, prepare_sequence, working_directory

TABLE = OUT/'table'
PARTS = Path('/scratch/midway3/cshan/puffin_effect_profile_parts')
FLANK = 500
SUMS = ['Sum of motif effect', 'Sum of initiator effect', 'Sum of trinucleotide effect', 'Sum of total effect']
TRACKS = [f+s for f in FAMILIES for s in '+-'] + SUMS
CHECK = [f+s+' motif effect' for f in FAMILIES+['U1 snRNP'] for s in '+-'] + SUMS
KEY = ['class', 'cluster', 'dominant_motif_family']


def scored_reads():
    reads, regions = load_inputs()
    annotated = pd.read_csv(TABLE/'read_motif_scores.tsv', sep='\t')
    assert annotated.RID.tolist() == reads.RID.tolist()
    reads['dominant_motif_family'] = annotated.dominant_motif_family.to_numpy()
    return reads[(annotated.status=='scored').to_numpy()], regions


def track_row(track, strand):
    # Oriented '+' on a minus-strand TSS is Puffin's genome-oriented '-' row.
    if track in SUMS:
        return track
    motif, sign = track[:-1], track[-1]
    return motif + (sign if strand=='+' else {'+':'-', '-':'+'}[sign]) + ' motif effect'


def profile_task(task, n_tasks):
    reads, regions = scored_reads()
    reads = reads.iloc[task::n_tasks]
    old = pd.read_csv(TABLE/'tss_scores.tsv', sep='\t', usecols=['RID','strand','tss0']+CHECK).set_index(['RID','strand'])
    paths = resolve_bams(pd.read_csv(SAMPLES).set_index('sample_name'))
    sys.path.insert(0, SRC)
    from puffin import Puffin
    with working_directory(SRC):
        net = Puffin()
    sums, counts, max_diff = {}, {}, 0.0
    with contextlib.ExitStack() as stack:
        bams = {s:stack.enter_context(pysam.AlignmentFile(paths[s],'rb')) for s in reads.sample_name.unique()}
        for i, row in enumerate(reads.to_dict('records')):
            result, status, _ = prepare_sequence(row, regions.loc[row['region_id']], bams[row['sample_name']])
            assert status == 'scored', (row['RID'], status)
            seq, coords, tsses = result
            core = coords[325:-325]
            key = tuple(row[k] for k in KEY)
            if key not in sums:
                sums[key] = np.zeros((len(TRACKS), 2*FLANK+1))
                counts[key] = np.zeros(2*FLANK+1, dtype=np.int64)
            for strand, tss in tsses:
                df = net.interpret(seq, targeti='GRO_CAP', reverse_strand=(strand=='-'))
                assert df.shape[1] == len(core)
                rel = (core-tss)*(1 if strand=='+' else -1)
                ref = old.loc[(row['RID'], strand)]
                assert ref['tss0'] == tss
                mask = (rel>=-10)&(rel<10)
                # float32 Puffin: thread count changes the last digits, not the sequence.
                new = np.array([df.loc[c].to_numpy(dtype=float)[mask].mean() for c in CHECK])
                np.testing.assert_allclose(new, ref[CHECK].to_numpy(dtype=float), rtol=1e-4, atol=1e-5)
                max_diff = max(max_diff, float(np.abs(new-ref[CHECK].to_numpy(dtype=float)).max()))
                keep = np.isfinite(rel) & (np.abs(rel) <= FLANK)
                idx = rel[keep].astype(int) + FLANK
                assert len(np.unique(idx)) == len(idx)
                for j, track in enumerate(TRACKS):
                    sums[key][j, idx] += df.loc[track_row(track, strand)].to_numpy(dtype=float)[keep]
                counts[key][idx] += 1
            if (i+1)%100==0 or i+1==len(reads):
                print(f'Task {task}: {i+1}/{len(reads)} reads', flush=True)
    PARTS.mkdir(parents=True, exist_ok=True)
    keys = list(sums)
    np.savez(PARTS/f'part_{task:02d}_of_{n_tasks:02d}.npz', keys=np.array(keys, dtype=str),
             sums=np.stack([sums[k] for k in keys]), counts=np.stack([counts[k] for k in keys]))
    print(f'COMPLETE task {task}: {len(reads)} reads, {len(keys)} groups; max |diff| vs tss_scores {max_diff:.2e}', flush=True)


def combine(n_tasks):
    parts = sorted(PARTS.glob(f'part_*_of_{n_tasks:02d}.npz'))
    assert len(parts) == n_tasks, f'{len(parts)} of {n_tasks} parts'
    sums, counts = {}, {}
    for part in parts:
        x = np.load(part)
        for k, s, c in zip(map(tuple, x['keys']), x['sums'], x['counts']):
            sums[k] = sums.get(k, 0) + s
            counts[k] = counts.get(k, 0) + c
    reads, _ = scored_reads()
    expected = reads.groupby(KEY).size()
    expected *= [2 if k[0]=='divergent' else 1 for k in expected.index]
    assert sorted(sums) == sorted(expected.index)
    pos = np.arange(-FLANK, FLANK+1)
    frames = []
    for k in sorted(sums):
        assert counts[k][FLANK] == expected[k], k  # every scored TSS is mapped at position 0
        for j, track in enumerate(TRACKS):
            frames.append(pd.DataFrame(dict(zip(KEY, k), track=track, pos=pos, n_tss=counts[k],
                                            effect_sum=sums[k][j], mean_effect=sums[k][j]/np.where(counts[k]>0, counts[k], np.nan))))
    out = pd.concat(frames, ignore_index=True)
    out.to_csv(TABLE/'puffin_effect_profiles.tsv.gz', sep='\t', index=False)
    print(f'COMPLETE: {len(sums)} groups, {expected.sum()} TSSs, {len(out)} rows -> {TABLE/"puffin_effect_profiles.tsv.gz"}', flush=True)
    shutil.rmtree(PARTS)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--tasks', type=int, required=True, help='number of array tasks')
    parser.add_argument('--combine', action='store_true')
    args = parser.parse_args()
    torch.set_num_threads(int(os.environ.get('SLURM_CPUS_PER_TASK', '2')))
    if args.combine:
        combine(args.tasks)
    else:
        profile_task(int(os.environ['SLURM_ARRAY_TASK_ID']), args.tasks)


if __name__ == '__main__':
    main()
