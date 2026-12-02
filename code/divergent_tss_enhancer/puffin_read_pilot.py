"""Small actual-BAM-sequence pilot; no reclustering or significance tests.
Five distinct loci per cluster/class, globally unique loci, seed 1. Model scores
are sequence predictions, not measured accessibility. Indels are retained;
coordinates are mapped through CIGAR rather than assumed to be reference length.
"""
import os
import sys
import tempfile
import subprocess
from pathlib import Path
from collections import Counter
import numpy as np
import pandas as pd
import pysam
import torch

ROOT = Path('/project/spott/cshan/fiber-seq')
OUT = ROOT/'LCL_project/divergent_tss_enhancer/puffin_read_pilot'
SRC = '/project/spott/cshan/envs/puffin/puffin_src'
SAMPLES = '/project/spott/1_Shared_projects/LCL_Fiber_seq/Data/LCL_sample_metatable_merged_samples_31samples.csv'

def resolve_bams(samples):
    """Use the table path, or the exact current sample-name filename if renamed."""
    paths = {}
    for sample, row in samples.iterrows():
        recorded = Path(row['merged_bam_file'])
        current = recorded.parent / f'{sample}.5mC.6mA.nuc.aligned.bam'
        path = recorded if recorded.is_file() else current
        if not path.is_file():
            raise FileNotFoundError(f'No BAM for {sample}: {recorded} or {current}')
        with pysam.AlignmentFile(str(path), 'rb') as bam:
            bam.check_index()
            if bam.get_reference_length('chr1') != 248956422:
                raise ValueError(f'Unexpected chr1 length for {sample}; expected hg38')
        paths[sample] = str(path)
        if path != recorded:
            print(f'Resolved renamed BAM for {sample}: {path}', flush=True)
    return paths


def extract(aln, left, right):
    """BAM query_sequence is reference-oriented even for reverse alignments."""
    if aln.query_sequence is None or aln.reference_start > left or aln.reference_end < right:
        return None
    pairs = aln.get_aligned_pairs(matches_only=False)
    mapped = {r:q for q,r in pairs if q is not None and r is not None}
    if left not in mapped or right-1 not in mapped:
        return None
    lo, hi = mapped[left], mapped[right-1]+1
    seq = aln.query_sequence[lo:hi].upper()
    if len(seq) < 1000 or set(seq)-set('ACGT'):
        return None
    coords = np.full(len(seq), np.nan)
    for q,r in pairs:
        if q is not None and r is not None and lo <= q < hi:
            coords[q-lo] = r
    return seq, coords

def main():
    torch.set_num_threads(int(os.environ.get('SLURM_CPUS_PER_TASK', '4')))
    OUT.mkdir(exist_ok=True)
    # Export only the saved region coordinates through a temporary file.
    with tempfile.TemporaryDirectory() as td:
        region_file = Path(td)/'regions.tsv'
        expr = "x<-readRDS(commandArgs(TRUE)[1]);write.table(x$regions,commandArgs(TRUE)[2],sep='\\t',row.names=FALSE,quote=FALSE)"
        env = dict(os.environ, LD_LIBRARY_PATH='/software/gcc-12.2.0-el8-x86_64/lib64:/software/openblas-0.3.29-el8-x86_64/lib:/software/glpk-5.0-el8-x86_64/lib')
        subprocess.run(['/software/R-4.4.1-el8-x86_64/bin/Rscript','--vanilla','-e',expr,
            str(ROOT/'LCL_project/divergent_tss_enhancer/clustering_results/tables/clustering.rds'),str(region_file)],env=env,check=True)
        regions = pd.read_csv(region_file,sep='\t').set_index('region_id')
    reads = pd.read_csv(ROOT/'LCL_project/divergent_tss_enhancer/clustering_results/tables/read_assignments.tsv',sep='\t')
    samples = pd.read_csv(SAMPLES).set_index('sample_name')
    bam_paths = resolve_bams(samples)
    print(f'Validated {len(bam_paths)} indexed hg38 BAMs', flush=True)
    selected, sequences, used, rejected = [], {}, set(), Counter()
    for (cluster, cls), group in reads.groupby(['cluster','class'],sort=True):
        count = 0
        for row in group.sample(frac=1,random_state=1).to_dict('records'):
            if row['region_id'] in used:
                continue
            g = regions.loc[row['region_id']]
            left, right = int(g['start'])-325, int(g['end'])+325
            if left < 0:
                continue
            bam_path = bam_paths[row['sample_name']]
            with pysam.AlignmentFile(bam_path,'rb') as bam:
                hits = [a for a in bam.fetch(row['chr'],left,right)
                    if a.query_name == row['original_RID'] and not a.is_secondary
                    # Saved assignment spans are 1-based inclusive; BAM is 0-based.
                    and a.reference_start == row['start']-1 and a.reference_end == row['end']]
            hits.sort(key=lambda a:(a.is_supplementary,-a.mapping_quality))
            result = extract(hits[0],left,right) if hits else None
            if result is None:
                rejected['alignment_or_padding_or_sequence'] += 1
                continue
            seq, coords = result
            tss = [(strand,int(g[col])) for strand,col in [('+','plus'),('-','minus')] if pd.notna(g[col])]
            if not all(np.any(coords[325:-325] == pos) for _,pos in tss):
                rejected['major_tss_deleted_or_outside_output'] += 1
                continue
            sid = f'read{len(selected)+1:03d}'
            row.update(sequence_id=sid,input_start=left,input_end=right,sequence_length=len(seq),
                plus_tss=g['plus'],minus_tss=g['minus'],bam_path=bam_path)
            selected.append(row);sequences[sid]=(seq,coords,tss)
            used.add(row['region_id']);count += 1
            if count == 5:
                break
        if count != 5:
            raise RuntimeError(f'Only {count} eligible distinct loci for {cluster}/{cls}')
    assignment = pd.DataFrame(selected)
    assert len(assignment)==40 and assignment.region_id.is_unique and assignment.RID.is_unique
    assignment.to_csv(OUT/'selected_reads.tsv',sep='\t',index=False)
    with open(OUT/'read_sequences.fasta','w') as fh:
        for sid,(seq,_,_) in sequences.items():
            fh.write(f'>{sid}\n{seq}\n')
    print('Selected 5 reads per cluster/class (40 distinct loci). Rejections:',dict(rejected),flush=True)
    sys.path.insert(0,SRC);os.chdir(SRC)
    from puffin import Puffin
    net = Puffin()
    scores, profiles = [], []
    for row in selected:
        sid = row['sequence_id'];seq,coords,tsses = sequences[sid]
        coords = coords[325:-325]
        for strand in ['+','-']:
            df = net.interpret(seq,targeti='GRO_CAP',reverse_strand=(strand=='-'))
            assert df.shape[1] == len(coords)
            pred = df.loc['Prediction'].to_numpy(dtype=float)
            assert np.isfinite(pred).all()
            profiles.append(pd.DataFrame(dict(sequence_id=sid,strand=strand,
                sequence_position=np.arange(325,len(seq)-325),genomic_position=coords,prediction=pred)))
            for focal_strand,tss in tsses:
                if focal_strand != strand:
                    continue
                rel = (coords-tss)*(1 if strand=='+' else -1)
                mask = (rel>=-10)&(rel<10)
                assert mask.sum()>0
                score = dict(sequence_id=sid,RID=row['RID'],region_id=row['region_id'],
                    cluster=row['cluster'],tss_class=row['class'],strand=strand,tss0=tss,
                    n_scored_bases=int(mask.sum()),prediction_mean=float(pred[mask].mean()),
                    prediction_peak=float(pred[mask].max()))
                for name in df.index:
                    if name.endswith(' motif effect') or name.endswith(' motif activation') or name.startswith('Sum of '):
                        vals = df.loc[name].to_numpy(dtype=float)
                        score[name] = float(vals[mask].mean())
                scores.append(score)
        print(f'{sid}: {row["cluster"]}/{row["class"]} complete',flush=True)
    score_table = pd.DataFrame(scores)
    score_table.to_csv(OUT/'tss_scores.tsv',sep='\t',index=False)
    pd.concat(profiles,ignore_index=True).to_csv(OUT/'predicted_profiles.tsv.gz',sep='\t',index=False)
    # Each locus appears once per focal strand; no read-count weighting or tests.
    metrics=['prediction_mean','prediction_peak']+[c for c in score_table if c.endswith(' motif effect')]
    summary = score_table.groupby(['cluster','tss_class','strand'])[metrics].mean()
    summary['n_loci'] = score_table.groupby(['cluster','tss_class','strand']).region_id.nunique()
    summary.to_csv(OUT/'cluster_summary.tsv',sep='\t')
    print('COMPLETE:',OUT,flush=True)

if __name__=='__main__':
    main()
