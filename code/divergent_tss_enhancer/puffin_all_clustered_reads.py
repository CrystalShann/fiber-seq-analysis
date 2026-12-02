"""Puffin for the existing clustered read-window observations only.

No sampling, recruitment, relabeling, reference filling, or cluster fitting.
Reuse pilot BAM resolution and CIGAR extraction and official Puffin interpret().
Each unscorable observation retains its original assignment and a reason.
Dominant motif is an added sequence annotation, never a chromatin cluster label.
"""
import argparse
import contextlib
import gzip
import os
import sys
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import pysam
import torch
from puffin_read_pilot import ROOT, SRC, SAMPLES, extract, resolve_bams

ASSIGNMENTS = ROOT/'LCL_project/divergent_tss_enhancer/clustering_results/tables/read_assignments.tsv'
CLUSTERING = ROOT/'LCL_project/divergent_tss_enhancer/clustering_results/tables/clustering.rds'
OUT = ROOT/'LCL_project/divergent_tss_enhancer/puffin_all_clustered_reads'
FAMILIES = ['CREB', 'ETS', 'NFY', 'NRF1', 'SP', 'TATA', 'YY1', 'ZNF143']


def load_inputs():
    reads = pd.read_csv(ASSIGNMENTS, sep='\t')
    assert len(reads) == 10000 and reads.RID.is_unique
    assert reads['class'].value_counts().to_dict() == {'divergent': 5000, 'unidirectional': 5000}
    reads['assignment_index'] = np.arange(len(reads))
    reads['sequence_id'] = [f'read{i+1:05d}' for i in range(len(reads))]
    with tempfile.TemporaryDirectory() as td:
        region_file = Path(td)/'regions.tsv'
        expr = ("a<-commandArgs(TRUE);x<-readRDS(a[1]);d<-read.delim(a[2]);"
                "stopifnot(identical(as.character(x$assignments$RID),d$RID),"
                "identical(as.character(x$assignments$cluster),d$cluster),"
                "identical(as.character(x$assignments$class),d$class));"
                "write.table(x$regions,a[3],sep='\\t',row.names=FALSE,quote=FALSE)")
        env = dict(os.environ, LD_LIBRARY_PATH='/software/gcc-12.2.0-el8-x86_64/lib64:/software/openblas-0.3.29-el8-x86_64/lib:/software/glpk-5.0-el8-x86_64/lib')
        subprocess.run(['/software/R-4.4.1-el8-x86_64/bin/Rscript', '--vanilla', '-e', expr,
                        str(CLUSTERING), str(ASSIGNMENTS), str(region_file)], env=env, check=True)
        regions = pd.read_csv(region_file, sep='\t').set_index('region_id')
    assert regions.index.is_unique and reads.region_id.isin(regions.index).all()
    return reads, regions


def prepare_sequence(row, region, bam):
    left, right = int(region['start'])-325, int(region['end'])+325
    info = dict(input_start=left, input_end=right, sequence_length=np.nan,
                plus_tss=region['plus'], minus_tss=region['minus'])
    if left < 0 or right > bam.get_reference_length(row['chr']):
        return None, 'window_outside_chromosome', info
    # Assignment spans are 1-based inclusive; BAM spans are 0-based half-open.
    if row['start']-1 > left or row['end'] < right:
        return None, 'insufficient_325bp_padding', info
    hits = [a for a in bam.fetch(row['chr'], left, right)
            if a.query_name == row['original_RID'] and not a.is_secondary
            and a.reference_start == row['start']-1 and a.reference_end == row['end']
            and ('-' if a.is_reverse else '+') == row['strand']]
    if not hits:
        return None, 'original_alignment_not_found', info
    hits.sort(key=lambda a: (a.is_supplementary, -a.mapping_quality))
    aln = hits[0]
    if aln.query_sequence is None:
        return None, 'alignment_has_no_sequence', info
    result = extract(aln, left, right)
    if result is None:
        return None, 'unmappable_boundary_or_non_ACGT_or_short_sequence', info
    seq, coords = result
    info['sequence_length'] = len(seq)
    tsses = [(strand, int(region[col])) for strand, col in [('+', 'plus'), ('-', 'minus')]
             if pd.notna(region[col])]
    assert len(tsses) == (2 if row['class']=='divergent' else 1)
    core = coords[325:-325]
    if not all(np.any(core == tss) for _, tss in tsses):
        return None, 'major_tss_deleted_or_outside_model_output', info
    # Require context for the complete -10..+9 genomic scoring window.
    for strand, tss in tsses:
        lo, hi = (tss-10, tss+9) if strand=='+' else (tss-9, tss+10)
        finite = core[np.isfinite(core)]
        if finite.min() > lo or finite.max() < hi:
            return None, 'tss_scoring_window_outside_model_output', info
    return (seq, coords, tsses), 'scored', info


def score_sequence(net, row, seq, coords, tsses):
    core = coords[325:-325]
    scores, profiles = [], []
    for strand in ['+', '-']:
        df = net.interpret(seq, targeti='GRO_CAP', reverse_strand=(strand=='-'))
        assert df.shape[1] == len(core)
        pred = df.loc['Prediction'].to_numpy(dtype=float)
        assert np.isfinite(pred).all()
        profiles.append(pd.DataFrame(dict(sequence_id=row['sequence_id'], strand=strand,
            sequence_position=np.arange(325, len(seq)-325), genomic_position=core, prediction=pred)))
        for focal, tss in tsses:
            if focal != strand:
                continue
            rel = (core-tss)*(1 if strand=='+' else -1)
            mask = (rel>=-10)&(rel<10)
            assert mask.sum() > 0
            score = {k:row[k] for k in ['assignment_index','sequence_id','RID','molecule_id',
                     'sample_name','region_id','cluster']}
            score.update(tss_class=row['class'], strand=strand, tss0=tss,
                n_scored_bases=int(mask.sum()), prediction_mean=float(pred[mask].mean()),
                prediction_peak=float(pred[mask].max()))
            for name in df.index:
                if name.endswith(' motif effect') or name.endswith(' motif activation') or name.startswith('Sum of '):
                    values = df.loc[name].to_numpy(dtype=float)
                    assert np.isfinite(values).all()
                    score[name] = float(values[mask].mean())
            scores.append(score)
    return scores, profiles


def summarize(out, reads, scores):
    # Reduce the two divergent TSSs to one feature row per original observation.
    metrics = ['prediction_mean', 'prediction_peak'] + [
        c for c in scores if c.endswith(' motif effect') and c != 'Sum of motif effect']
    by_read = scores.groupby('RID', sort=False)[metrics].mean()
    for fam in FAMILIES:
        by_read[fam] = by_read[fam+'+ motif effect'] + by_read[fam+'- motif effect']
    by_read['dominant_motif_family'] = by_read[FAMILIES].idxmax(axis=1)
    by_read.loc[by_read[FAMILIES].max(axis=1)<=0, 'dominant_motif_family'] = 'no_positive_effect'
    annotated = reads.merge(by_read.reset_index(), on='RID', how='left', validate='one_to_one', sort=False)
    assert annotated.RID.tolist() == reads.RID.tolist()
    annotated.to_csv(out/'read_motif_scores.tsv', sep='\t', index=False)
    scored = annotated[annotated.status=='scored']
    features = ['prediction_mean', 'prediction_peak'] + FAMILIES
    locus_cluster = scored.groupby(['class','cluster','region_id'])[features].mean()
    locus_cluster['n_scored_reads'] = scored.groupby(['class','cluster','region_id']).size()
    locus_cluster['dominant_motif_family'] = locus_cluster[FAMILIES].idxmax(axis=1)
    locus_cluster.loc[locus_cluster[FAMILIES].max(axis=1)<=0, 'dominant_motif_family'] = 'no_positive_effect'
    locus_cluster.to_csv(out/'locus_cluster_scores.tsv', sep='\t')
    summaries = []
    for unit, frame in [('read',scored), ('locus_within_cluster',locus_cluster.reset_index())]:
        counts = frame.groupby(['class','cluster','dominant_motif_family']).size().rename('n').reset_index()
        counts['denominator'] = counts.groupby(['class','cluster'])['n'].transform('sum')
        counts['fraction'] = counts.n/counts.denominator
        counts['unit'] = unit
        summaries.append(counts)
    pd.concat(summaries,ignore_index=True).to_csv(out/'dominant_motifs_by_cluster.tsv',sep='\t',index=False)
    # One row per locus, using original assignments even for unscorable reads.
    props = reads.groupby(['class','region_id','cluster']).size().unstack('cluster', fill_value=0)
    locus = pd.DataFrame({'n_assigned_reads':props.sum(axis=1)})
    for cluster in props:
        locus[cluster+'_proportion'] = props[cluster]/locus.n_assigned_reads
    locus = locus.join(scored.groupby(['class','region_id'])[features].mean())
    locus['n_scored_reads'] = scored.groupby(['class','region_id']).size().reindex(locus.index,fill_value=0)
    locus.to_csv(out/'locus_scores_and_cluster_proportions.tsv',sep='\t')
    reads.groupby(['class','cluster','status']).size().rename('n_observations').to_csv(out/'scoring_counts.tsv',sep='\t')


def run(reads, regions, out):
    out.mkdir(parents=True, exist_ok=True)
    table = out/'table'
    table.mkdir(exist_ok=True)
    paths = resolve_bams(pd.read_csv(SAMPLES).set_index('sample_name'))
    sys.path.insert(0,SRC)
    from puffin import Puffin
    with contextlib.chdir(SRC) if sys.version_info >= (3,11) else working_directory(SRC):
        net = Puffin()
    states, all_scores = [], []
    original_columns = [c for c in reads if c not in ('assignment_index','sequence_id')]
    # Disk writes are streamed; all large matrices remain one observation at a time.
    with contextlib.ExitStack() as stack:
        bams = {sample:stack.enter_context(pysam.AlignmentFile(paths[sample],'rb')) for sample in reads.sample_name.unique()}
        fasta = stack.enter_context(gzip.open(out/'read_sequences.fasta.gz','wt'))
        profiles_file = stack.enter_context(gzip.open(table/'predicted_profiles.tsv.gz','wt'))
        scores_file = stack.enter_context(open(table/'tss_scores.tsv','w'))
        status_file = stack.enter_context(open(table/'read_scoring_status.tsv','w'))
        score_header = profile_header = True
        for i,row in enumerate(reads.to_dict('records')):
            result, status, info = prepare_sequence(row, regions.loc[row['region_id']], bams[row['sample_name']])
            record = dict(row, **info, status=status, bam_path=paths[row['sample_name']])
            if result is not None:
                seq, coords, tsses = result
                scores, profiles = score_sequence(net,row,seq,coords,tsses)
                fasta.write(f'>{row["sequence_id"]}\n{seq}\n')
                pd.DataFrame(scores).to_csv(scores_file,sep='\t',index=False,header=score_header)
                pd.concat(profiles,ignore_index=True).to_csv(profiles_file,sep='\t',index=False,header=profile_header)
                score_header = profile_header = False
                all_scores.extend(scores)
            states.append(record)
            pd.DataFrame([record]).to_csv(status_file,sep='\t',index=False,header=(i==0))
            if (i+1)%100==0 or i==0 or i+1==len(reads):
                status_file.flush();scores_file.flush();fasta.flush();profiles_file.flush()
                n_scored = sum(s['status']=='scored' for s in states)
                print(f'Processed {i+1}/{len(reads)}; scored {n_scored}; unscorable {len(states)-n_scored}',flush=True)
    states = pd.DataFrame(states)
    pd.testing.assert_frame_equal(states[original_columns].reset_index(drop=True),
                                  reads[original_columns].reset_index(drop=True),check_dtype=False)
    assert all_scores, 'No observations could be scored'
    scores = pd.DataFrame(all_scores)
    assert not scores.duplicated(['RID','strand']).any()
    summarize(table,states,scores)
    print(states.groupby(['class','cluster','status']).size().to_string(),flush=True)
    print('COMPLETE: original assignments preserved;',len(states),'observations;',out,flush=True)
    return scores


@contextlib.contextmanager
def working_directory(path):
    previous = os.getcwd()
    try:
        os.chdir(path)
        yield
    finally:
        os.chdir(previous)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--validate-pilot',action='store_true')
    args=parser.parse_args()
    torch.set_num_threads(int(os.environ.get('SLURM_CPUS_PER_TASK','4')))
    reads,regions=load_inputs()
    if args.validate_pilot:
        old=pd.read_csv(ROOT/'LCL_project/divergent_tss_enhancer/puffin_read_pilot/tss_scores.tsv',sep='\t')
        subset=reads[reads.RID.isin(old.RID)].copy()
        assert len(subset)==40
        with tempfile.TemporaryDirectory(prefix='puffin-validation-') as td:
            new=run(subset,regions,Path(td))
            old=old.set_index(['RID','strand']).sort_index()
            new=new.set_index(['RID','strand']).sort_index()
            assert old.index.equals(new.index)
            cols=old.select_dtypes(include=np.number).columns
            np.testing.assert_allclose(new[cols].to_numpy(),old[cols].to_numpy(),rtol=1e-5,atol=1e-7)
        print('VALIDATION PASSED: all 60 pilot TSS scores reproduced; temporary outputs removed',flush=True)
    else:
        run(reads,regions,OUT)

if __name__=='__main__':
    main()
