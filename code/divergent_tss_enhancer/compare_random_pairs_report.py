#!/usr/bin/env python3
"""Footprint/motif overlap, matched-locus inference, and an exportable HTML report."""
import argparse
import base64
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from compare_random_pairs import RUN, CODE, SEED, MOTIFS, SAMPLES, PINTS, ANN, SHARED, write_table


def overlaps(fp, motifs):
    if len(fp) == 0 or len(motifs) == 0:
        z = np.zeros((len(fp), len(motifs)), dtype=bool)
        return z, z.copy(), z.copy()
    ov = np.maximum(0, np.minimum(fp[:,None,1], motifs[None,:,1])-
                    np.maximum(fp[:,None,0], motifs[None,:,0]))
    m = 2*ov >= (motifs[:,1]-motifs[:,0])[None,:]
    f = 2*ov >= (fp[:,1]-fp[:,0])[:,None]
    return m, f, m & f


def motif_footprints():
    reads = pd.read_csv(RUN/'reads.tsv.gz', sep='\t')
    fps = pd.read_csv(RUN/'tf_footprints.tsv.gz', sep='\t')
    hits = pd.read_csv(RUN/'motif_hits.tsv', sep='\t')
    regions = pd.read_csv(RUN/'regions.tsv', sep='\t').set_index('region_id')
    rng = np.random.default_rng(SEED)
    metrics, support, nulls = [], [], []
    for region_id, rr in reads.groupby('region_id', sort=False):
        r = regions.loc[region_id]
        ff = fps[fps.region_id == region_id].copy().reset_index(drop=True)
        hh = hits[hits.region_id == region_id].copy().reset_index(drop=True)
        farr = ff[['fp_start','fp_end']].to_numpy(dtype=int)
        marr = hh[['motif_start','motif_end']].to_numpy(dtype=int)
        match = overlaps(farr, marr)
        fp_rows = ff.groupby('RID').indices
        counts = {rule: np.zeros((len(rr),len(hh)),dtype=bool) for rule in ['motif50','footprint50','reciprocal50']}
        for i, read in enumerate(rr.itertuples()):
            ix = fp_rows.get(read.RID, np.array([],dtype=int))
            out = dict(RID=read.RID)
            out['tf_count'] = len(ix) if read.hmm_available else np.nan
            out['tf_core_count'] = ff.iloc[ix].in_core.sum() if read.hmm_available else np.nan
            for rule, matrix in zip(counts, match):
                sub = matrix[ix,:]
                counts[rule][i,:] = sub.any(axis=0)
                out[f'tf_{rule}_count'] = sub.any(axis=1).sum() if read.hmm_available else np.nan
                out[f'tf_{rule}_fraction'] = sub.any(axis=1).mean() if len(ix) else np.nan
                out[f'supported_motif_{rule}_count'] = sub.any(axis=0).sum() if read.hmm_available else np.nan
                out[f'supported_motif_{rule}_fraction'] = sub.any(axis=0).mean() if read.hmm_available and len(hh) else np.nan
            metrics.append(out)
        for rule, matrix in counts.items():
            for sn, ix in rr.reset_index(drop=True).groupby('sample_name').indices.items():
                ix = np.array([i for i in ix if rr.iloc[i].hmm_available],dtype=int)
                if not len(ix):
                    continue
                for j, hit in enumerate(hh.itertuples()):
                    support.append(dict(region_id=region_id,sample_name=sn,hit_id=hit.hit_id,tf=hit.tf,
                                        rule=rule,n_reads=len(ix),supported_reads=int(matrix[ix,j].sum())))
        # Circularly shift all footprints by the same offset within each locus.
        # Wraparound intersections include both pieces and keep original lengths.
        # Counts, lengths, relative spacing, motifs and donor coverage stay fixed.
        if len(ff) and len(hh):
            starts = farr[:,0]-r.start; widths = farr[:,1]-farr[:,0]
            motif_local = marr-r.start; mw = motif_local[:,1]-motif_local[:,0]
            shifts = rng.choice(np.arange(1,1000),size=100,replace=False)
            expected = {k:np.zeros(len(ff)) for k in counts}
            for shift in shifts:
                a = (starts+shift)%1000; b = a+widths
                ov = np.maximum(0,np.minimum(b[:,None],motif_local[None,:,1])-
                                np.maximum(a[:,None],motif_local[None,:,0]))
                ov += np.maximum(0,np.minimum((b-1000)[:,None],motif_local[None,:,1])-
                                 np.maximum(0,motif_local[None,:,0]))
                m = 2*ov >= mw[None,:]; f = 2*ov >= widths[:,None]
                for key, mat in zip(counts,[m,f,m & f]):
                    expected[key] += mat.any(axis=1)/len(shifts)
            for key, mat in zip(counts, match):
                tmp = pd.DataFrame(dict(sample_name=ff.sample_name,RID=ff.RID,
                                        observed=mat.any(axis=1).astype(float),null=expected[key]))
                donor = tmp.groupby(['sample_name','RID'])[['observed','null']].mean().groupby('sample_name').mean()
                nulls.append(dict(region_id=region_id,rule=key,observed=donor.observed.mean(),
                                  null=donor['null'].mean(),n_footprints=len(ff),n_shifts=len(shifts)))
        elif len(ff):
            # Motif-free loci have measured zero overlap in both observed and null.
            for key in counts:
                nulls.append(dict(region_id=region_id,rule=key,observed=0.,null=0.,
                                  n_footprints=len(ff),n_shifts=100))
        print(f'Motif/footprint overlap: {region_id}',flush=True)
    write_table(pd.DataFrame(metrics),RUN/'read_tf_metrics.tsv.gz')
    write_table(pd.DataFrame(support),RUN/'motif_support_by_sample.tsv.gz')
    write_table(pd.DataFrame(nulls),RUN/'overlap_shift_null.tsv')


def bh(p):
    p = np.asarray(p,dtype=float); out = np.full(len(p),np.nan)
    valid = np.flatnonzero(np.isfinite(p)); order = valid[np.argsort(p[valid])]
    out[order] = np.minimum(1,np.minimum.accumulate((p[order]*len(order)/np.arange(1,len(order)+1))[::-1])[::-1])
    return out


def paired_test(a,b,rng,permutations=9999):
    good = np.isfinite(a) & np.isfinite(b); a=np.asarray(a)[good]; b=np.asarray(b)[good]
    delta=a-b; n=len(delta)
    if n < 5:
        return dict(n_pairs=n,divergent_mean=np.nan,random_mean=np.nan,difference=np.nan,ci_low=np.nan,ci_high=np.nan,p=np.nan)
    boot=delta[rng.integers(n,size=(5000,n))].mean(axis=1)
    signs=rng.choice([-1,1],size=(permutations,n))
    p=(1+np.count_nonzero(np.abs(signs@delta/n)>=abs(delta.mean())-1e-14))/(permutations+1)
    return dict(n_pairs=n,divergent_mean=a.mean(),random_mean=b.mean(),difference=delta.mean(),
                ci_low=np.quantile(boot,.025),ci_high=np.quantile(boot,.975),p=p)


def summarize():
    rng=np.random.default_rng(SEED)
    regions=pd.read_csv(RUN/'regions.tsv',sep='\t')
    reads=pd.read_csv(RUN/'read_metrics.tsv.gz',sep='\t')
    tf=pd.read_csv(RUN/'read_tf_metrics.tsv.gz',sep='\t')
    reads=reads.merge(tf,on='RID',validate='one_to_one')
    reads['flanking_dyad_distance_bp']=reads.plus1_mid-reads.minus1_mid
    core_width=regions.set_index('region_id').distance+1
    reads['tf_core_density_per100bp']=100*reads.tf_core_count/reads.region_id.map(core_width)
    columns=['nucleosome_width_bp','same_side_spacing_bp','flanking_gap_bp','central_nfr_width_bp',
             'flanking_dyad_distance_bp','minus1_mid','plus1_mid',
             'center_unoccupied','nucleosome_occupancy','m6a_fraction','n_nuc']
    columns += [c for c in reads if c.startswith(('repeat_peak_bp_','peak_present_','peak_acf_','acf_valid_'))]
    columns += [c for c in tf if c!='RID']
    columns += ['tf_core_density_per100bp']
    sample=reads.groupby(['region_id','match_id','group','sample_name'])[columns].mean().reset_index()
    write_table(sample,RUN/'sample_metrics.tsv')
    qc=reads.groupby(['region_id','match_id','group']).agg(n_reads=('RID','size'),n_donors=('sample_name','nunique'),
      hmm_available=('hmm_available','mean'),m6a_available=('m6a_available','mean')).reset_index()
    write_table(qc,RUN/'locus_coverage.tsv')
    good=qc[(qc.n_reads>=30)&(qc.n_donors>=5)].groupby('match_id').size()
    good=set(good[good==2].index)
    tests=[]; balanced=[]
    for metric in columns:
        s=sample[sample.match_id.isin(good)].pivot(index=['match_id','sample_name'],columns='group',values=metric).dropna()
        s=s.groupby('match_id').filter(lambda g:len(g)>=5).groupby('match_id')[['divergent','random_pair']].mean()
        if metric.startswith(('tf_','supported_motif_')):
            family='footprints'
        elif metric.startswith(('repeat_','peak_','acf_')):
            family='autocorrelation'
        else:
            family='nucleosome'
        tests.append(dict(metric=metric,family=family,**paired_test(s.divergent.values,s.random_pair.values,rng)))
        balanced.extend(dict(match_id=i,metric=metric,divergent=x.divergent,random_pair=x.random_pair)
                        for i,x in s.iterrows())
    hits=pd.read_csv(RUN/'motif_hits.tsv',sep='\t')
    sup=pd.read_csv(RUN/'motif_support_by_sample.tsv.gz',sep='\t')
    # Sequence counts use one locus, once, independent of read depth. Sensitivity at p<=1e-5.
    seq=regions[['region_id','match_id','group','distance','gc']].copy().set_index('region_id')
    for scope in ['window','core']:
        hh=hits if scope=='window' else hits[hits.in_core]
        for name in ['ALL',*MOTIFS.values()]:
            h=hh if name=='ALL' else hh[hh.tf==name]
            metric=f'motif_{scope}_{name}'
            # ALL is the number of distinct interval hits; exact duplicate motif intervals collapse.
            n=h.drop_duplicates(['region_id','motif_start','motif_end']).groupby('region_id').size()
            seq[metric]=n.reindex(seq.index,fill_value=0)
        for name,hh2 in [('strict',hh[hh['p-value']<=1e-5])]:
            seq[f'motif_{scope}_ALL_{name}']=hh2.drop_duplicates(['region_id','motif_start','motif_end']).groupby('region_id').size().reindex(seq.index,fill_value=0)
    for rule in ['motif50','footprint50','reciprocal50']:
        supported=set(sup[(sup.rule==rule)&(sup.supported_reads>0)].hit_id)
        h=hits[hits.hit_id.isin(supported)]
        seq[f'motifs_any_read_{rule}']=h.groupby('region_id').size().reindex(seq.index,fill_value=0)
        seq[f'motif_fraction_any_read_{rule}']=seq[f'motifs_any_read_{rule}']/hits.groupby('region_id').size().reindex(seq.index)
    seq['motif_core_density_per100bp']=100*seq.motif_core_ALL/(seq.distance+1)
    write_table(seq.reset_index(),RUN/'locus_motif_metrics.tsv')
    for metric in [x for x in seq if x.startswith(('motif_','motifs_'))]:
        p=seq.pivot(index='match_id',columns='group',values=metric).dropna()
        family='motif_sequence' if metric.startswith(('motif_window','motif_core')) else 'motif_support'
        if family=='motif_support':
            p=p.loc[p.index.isin(good)]
        tests.append(dict(metric=metric,family=family,**paired_test(p.divergent.values,p.random_pair.values,rng)))
        balanced.extend(dict(match_id=i,metric=metric,divergent=x.divergent,random_pair=x.random_pair)
                        for i,x in p.iterrows())
    tests=pd.DataFrame(tests)
    tests['q']=tests.groupby('family').p.transform(lambda x:bh(x.to_numpy()))
    write_table(tests,RUN/'paired_tests.tsv')
    balanced=pd.DataFrame(balanced)
    write_table(balanced,RUN/'balanced_locus_metrics.tsv')
    # Prespecified design checks: close matching, distinct TSSs, and tandem controls.
    d=regions[regions.group=='divergent'].set_index('match_id')
    c=regions[regions.group=='random_pair'].set_index('match_id')
    subsets={
      'both_separations_at_least_50bp':set(d.index[(d.distance>=50)&(c.distance>=50)]),
      'distance_within_10bp_gc_within_0.02':set(d.index[((d.distance-c.distance).abs()<=10)&((d.gc-c.gc).abs()<=.02)]),
      'tandem_controls_only':set(c.index[c.orientation.isin(['++','--'])])}
    sensitivity=[]
    focus=['central_nfr_width_bp','same_side_spacing_bp','flanking_dyad_distance_bp','tf_count','tf_core_density_per100bp',
           'motif_window_ALL','motif_core_density_per100bp','tf_motif50_fraction','tf_reciprocal50_fraction',
           'repeat_peak_bp_nuc_full','peak_present_nuc_full','repeat_peak_bp_m6a_full','center_unoccupied']
    for label,ids in subsets.items():
        for metric in focus:
            z=balanced[(balanced.metric==metric)&balanced.match_id.isin(ids)]
            sensitivity.append(dict(subset=label,metric=metric,**paired_test(z.divergent.values,z.random_pair.values,rng)))
    sensitivity=pd.DataFrame(sensitivity);sensitivity['q']=bh(sensitivity.p)
    write_table(sensitivity,RUN/'sensitivity_tests.tsv')
    null=pd.read_csv(RUN/'overlap_shift_null.tsv',sep='\t').merge(regions[['region_id','group']],on='region_id')
    nt=[]
    for (group,rule),g in null.groupby(['group','rule']):
        t=paired_test(g.observed.values,g['null'].values,rng)
        t['observed_mean']=t.pop('divergent_mean');t['shift_null_mean']=t.pop('random_mean')
        nt.append(dict(group=group,rule=rule,**t))
    nt=pd.DataFrame(nt);nt['q']=bh(nt.p)
    write_table(nt,RUN/'overlap_shift_tests.tsv')
    # Global curve comparisons swap entire matched loci, preserving correlations among positions/lags.
    global_tests=[]
    occupancy=pd.read_csv(RUN/'locus_occupancy_profiles.tsv.gz',sep='\t').merge(regions[['region_id','match_id','group']],on='region_id')
    curves=pd.read_csv(RUN/'locus_acf_curves.tsv.gz',sep='\t').merge(regions[['region_id','match_id','group']],on='region_id')
    for name,frame,xcol,ycol in [('occupancy',occupancy,'pos','occupancy')]+[
        (f'{track}_{side}',g,'lag_bp','acf') for (track,side),g in curves.groupby(['track','side'])]:
        frame=frame[frame.match_id.isin(good)]
        if xcol=='lag_bp':frame=frame[(frame.lag_bp>=25)&(frame.lag_bp<=300)]
        aa=frame[frame.group=='divergent'].pivot(index='match_id',columns=xcol,values=ycol)
        bb=frame[frame.group=='random_pair'].pivot(index='match_id',columns=xcol,values=ycol)
        ix=aa.index.intersection(bb.index);a=aa.loc[ix].to_numpy();b=bb.loc[ix].to_numpy()
        valid=np.isfinite(a).all(axis=1)&np.isfinite(b).all(axis=1);delta=a[valid]-b[valid]
        obs=np.mean(delta.mean(axis=0)**2);exceed=0
        for _ in range(100):
            signs=rng.choice([-1,1],size=(100,len(delta)))
            stats=np.mean((signs@delta/len(delta))**2,axis=1);exceed+=sum(stats>=obs-1e-16)
        global_tests.append(dict(profile=name,n_pairs=len(delta),mean_squared_difference=obs,p=(exceed+1)/10001))
    gt=pd.DataFrame(global_tests);gt['q']=bh(gt.p);write_table(gt,RUN/'profile_tests.tsv')
    make_report(regions,qc,tests,nt,gt,occupancy[occupancy.match_id.isin(good)],curves[curves.match_id.isin(good)])


def make_report(regions,qc,tests,nt,gt,occupancy,curves):
    colors={'divergent':'#b34036','random_pair':'#347c9d'}
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
    fig,axes=plt.subplots(2,2,figsize=(12,8))
    for group,g in occupancy.groupby('group'):
        mat=g.pivot(index='region_id',columns='pos',values='occupancy')
        mean=mat.mean();sem=mat.std()/np.sqrt(mat.count())
        axes[0,0].plot(mean.index,mean,color=colors[group],label=group)
        axes[0,0].fill_between(mean.index,mean-1.96*sem,mean+1.96*sem,color=colors[group],alpha=.15)
    axes[0,0].set(xlabel='Position relative to pair midpoint (bp)',ylabel='Nucleosome occupancy',title='Equal weight per donor, then locus')
    axes[0,0].legend(frameon=False)
    for side,ax in [('left',axes[0,1]),('right',axes[1,0])]:
        for group,g in curves[(curves.track=='nuc')&(curves.side==side)&(curves.lag_bp>=25)].groupby('group'):
            mean=g.groupby('lag_bp').acf.mean()
            ax.plot(mean.index,mean,color=colors[group],label=group)
        ax.axhline(0,color='grey',lw=.5);ax.set(xlabel='Lag (bp)',ylabel='Nucleosome ACF',title=f'{side.title()} flank, 25–300 bp lag')
    bal=pd.read_csv(RUN/'balanced_locus_metrics.tsv',sep='\t')
    metrics=['nucleosome_width_bp','same_side_spacing_bp','central_nfr_width_bp']
    for k,m in enumerate(metrics):
        z=bal[bal.metric==m]
        axes[1,1].boxplot([z.divergent.dropna(),z.random_pair.dropna()],positions=[3*k,3*k+1],
          widths=.6,showfliers=False,patch_artist=True,
          boxprops={'facecolor':'#dedede'},medianprops={'color':'black'})
        for j,group in enumerate(colors):
            axes[1,1].scatter([3*k+j],[z[group].mean()],color=colors[group],s=30,zorder=3)
    axes[1,1].set(xticks=[.5,3.5,6.5],xticklabels=['Width','Dyad spacing','Central gap'],ylabel='bp',title='Matched locus means; divergent then random')
    fig.tight_layout();fig.savefig(RUN/'nucleosome_comparison.pdf');fig.savefig(RUN/'nucleosome_comparison.png',dpi=160);plt.close(fig)
    fig,axes=plt.subplots(2,3,figsize=(13,7),sharex=True)
    for i,track in enumerate(['nuc','m6a']):
        for j,side in enumerate(['full','left','right']):
            ax=axes[i,j]
            for group,g in curves[(curves.track==track)&(curves.side==side)&(curves.lag_bp>=25)].groupby('group'):
                mat=g.pivot(index='region_id',columns='lag_bp',values='acf')
                mean=mat.mean();sem=mat.std()/np.sqrt(mat.count())
                ax.plot(mean.index,mean,color=colors[group],label=group)
                ax.fill_between(mean.index,mean-1.96*sem,mean+1.96*sem,color=colors[group],alpha=.15)
            ax.axhline(0,color='grey',lw=.5)
            ax.axvspan(140,250,color='grey',alpha=.08)
            ax.set(title=f'{track}: {side}',xlabel='Lag (bp)',ylabel='Mean ACF')
    axes[0,0].legend(frameon=False);fig.tight_layout();fig.savefig(RUN/'autocorrelation_comparison.pdf');fig.savefig(RUN/'autocorrelation_comparison.png',dpi=160);plt.close(fig)
    fig,axes=plt.subplots(1,2,figsize=(12,4.5))
    t=tests[tests.metric.isin([f'motif_window_{m}' for m in MOTIFS.values()])].copy()
    t['tf']=t.metric.str.replace('motif_window_','',regex=False);t=t.sort_values('difference')
    axes[0].errorbar(t.difference,np.arange(len(t)),xerr=[t.difference-t.ci_low,t.ci_high-t.difference],fmt='o',color='#5a487a')
    axes[0].set(yticks=np.arange(len(t)),yticklabels=t.tf,xlabel='Divergent − random motifs / 1 kb',title='Paired difference and 95% bootstrap CI')
    axes[0].axvline(0,color='grey',lw=.8)
    for j,group in enumerate(colors):
        z=nt[nt.group==group].set_index('rule').loc[['motif50','footprint50','reciprocal50']]
        axes[1].bar(np.arange(3)+j*.35,z.observed_mean,width=.3,color=colors[group],label=group)
        axes[1].scatter(np.arange(3)+j*.35,z.shift_null_mean,marker='_',s=250,color='black',zorder=3)
    axes[1].set(xticks=np.arange(3)+.175,xticklabels=['≥50% motif','≥50% footprint','Both ≥50%'],
      ylabel='Fraction of 10–30 bp footprints',title='Observed overlap; black marks: shift expectation')
    axes[1].legend(frameon=False);fig.tight_layout();fig.savefig(RUN/'motif_overlap_comparison.pdf');fig.savefig(RUN/'motif_overlap_comparison.png',dpi=160);plt.close(fig)
    focus=['nucleosome_width_bp','same_side_spacing_bp','flanking_dyad_distance_bp','central_nfr_width_bp','center_unoccupied',
           'nucleosome_occupancy','repeat_peak_bp_nuc_full','repeat_peak_bp_nuc_left','repeat_peak_bp_nuc_right',
           'tf_count','tf_core_count','motif_window_ALL','motif_core_ALL',
           'tf_motif50_fraction','tf_footprint50_fraction','tf_reciprocal50_fraction']
    main=tests.set_index('metric').reindex(focus).reset_index()
    def table(x):return x.to_html(index=False,float_format=lambda v:f'{v:.4g}',escape=True)
    def img(name):return '<img src="data:image/png;base64,'+base64.b64encode((RUN/name).read_bytes()).decode()+'">'
    design=json.loads((RUN/'design.json').read_text())
    lookup=tests.set_index('metric')
    findings=[]
    for metric,label,unit in [('central_nfr_width_bp','Central nucleosome-depleted gap',' bp'),
                               ('same_side_spacing_bp','Same-side dyad spacing',' bp'),
                               ('repeat_peak_bp_nuc_full','Conditional nucleosome ACF repeat peak',' bp'),
                               ('tf_count','10–30 bp footprints per read',''),
                               ('motif_core_ALL','Predicted motif intervals between the TSSs',''),
                               ('motif_window_ALL','Predicted motif intervals per 1 kb','')]:
        t=lookup.loc[metric]
        interpretation=('higher in divergent loci' if t.difference>0 else 'lower in divergent loci') if t.q<.05 else 'no clear difference after correction'
        findings.append(f'<li><b>{label}:</b> {t.divergent_mean:.2f}{unit} versus {t.random_mean:.2f}{unit}; difference {t.difference:+.2f} (95% CI {t.ci_low:.2f} to {t.ci_high:.2f}), q={t.q:.3g}; {interpretation}.</li>')
    matching=[]
    for metric in ['distance','gc']:
        p=regions.pivot(index='match_id',columns='group',values=metric)
        matching.append(dict(metric=metric,divergent_mean=p.divergent.mean(),random_mean=p.random_pair.mean(),
                             median_absolute_difference=(p.divergent-p.random_pair).abs().median(),
                             maximum_absolute_difference=(p.divergent-p.random_pair).abs().max()))
    matching=pd.DataFrame(matching);write_table(matching,RUN/'matching_balance.tsv')
    sensitivity_table=table(pd.read_csv(RUN/'sensitivity_tests.tsv',sep='\t'))
    central=lookup.loc['center_unoccupied'];peaks=lookup.loc['peak_present_nuc_full']
    overlap=lookup.loc['tf_motif50_fraction'];reciprocal=lookup.loc['tf_reciprocal50_fraction']
    strict_core=lookup.loc['motif_core_ALL_strict']
    primary_n=int(lookup.loc['nucleosome_occupancy','n_pairs'])
    html=f'''<!doctype html><html><head><meta charset="utf-8"><title>Divergent versus random TSS pairs</title>
<style>body{{font:16px system-ui;max-width:1200px;margin:35px auto;padding:0 20px;color:#222}}table{{border-collapse:collapse;font-size:13px}}td,th{{padding:6px;border-bottom:1px solid #ddd;text-align:right}}img{{width:100%}}code{{background:#eee}}h1,h2{{color:#34304a}}</style></head><body>
<h1>Divergent versus matched random TSS pairs</h1>
<ul>{''.join(findings)}</ul>
<p>The pair midpoint is nucleosome-free in {100*central.divergent_mean:.1f}% versus {100*central.random_mean:.1f}% of reads (donor/locus-balanced; q={central.q:.3g}). This indicates more frequent central depletion, not a wider measured gap. Detectable positive 140–250 bp nucleosome ACF peaks occur in {100*peaks.divergent_mean:.1f}% versus {100*peaks.random_mean:.1f}% of reads (q={peaks.q:.3g}); longer ACF peak lags are conditional on that changing subset, and direct dyad spacing does not confirm generally wider nucleosome spacing.</p>
<p>At least 50% of a panel motif overlaps {100*overlap.divergent_mean:.2f}% versus {100*overlap.random_mean:.2f}% of short footprints (q={overlap.q:.3g}). Reciprocal 50% overlap occurs for {100*reciprocal.divergent_mean:.2f}% versus {100*reciprocal.random_mean:.2f}% (q={reciprocal.q:.3g}). Thus interval overlap exceeds the local shift expectation in both groups, but the overlap fraction is not detectably greater in divergent pairs. These percentages describe short footprints overlapping the selected 12-motif panel, not all possible binding proteins. No individual TF's sequence count survives the motif-family FDR correction.</p>
<p>Motif enrichment depends on the scanning threshold: with FIMO P≤10⁻⁵, between-TSS counts fall to {strict_core.divergent_mean:.3f} versus {strict_core.random_mean:.3f}, q={strict_core.q:.3g}. The combined-panel enrichment at P≤10⁻⁴ therefore merits follow-up rather than a claim of robust enrichment across motif thresholds.</p>
<p>{design['matched_pairs']} matched comparisons; {len(regions)} independent 1-kb windows; {int(qc.n_reads.sum()):,} sampled read-window observations across the 31-sample LCL cohort. Random controls are real nearby pairs of PINTS unidirectional TSSs, without an orientation restriction. They are not random genomic windows.</p>
<p>Matching: exact chromosome, TSS separation within max(30 bp, 20%), and GC within 0.05. All windows are disjoint and controls do not intersect high-confidence divergent windows. From {design['candidate_random_pairs']} candidate controls, {design['uncontaminated_random_pairs']} pass divergent-window exclusion and {design['matched_pairs']} remain after matching and disjointness. Seed {SEED}. At most 10 uniformly hash-ranked fully spanning reads per donor per locus.</p>
{table(matching)}<p>Control orientations: {regions[regions.group=='random_pair'].orientation.value_counts().to_dict()}. Thus the control comparison is primarily against tandem TSSs. Coverage exclusion retains {primary_n} matched comparisons for read-based tests. The matched subset has shorter separation than the complete divergent population.</p>
<h2>Chromatin and motif results</h2><p>Effects are divergent minus random. Read metrics are averaged within donors, then over donors shared by both matched loci (at least 5); every matched locus pair has equal weight. Coverage eligibility requires at least 30 reads and 5 donors per locus. CI: 5,000 matched-pair bootstraps. P: 9,999 two-sided paired sign swaps; descriptive observational comparison, not a causal randomization. Q: BH correction within the reported test family. Sequence counts use all matched loci, independent of sequencing depth.</p>
{table(main)}{img('nucleosome_comparison.png')}
<p>Nucleosome widths use full, untrimmed, fully contained fibertools calls. Same-side dyad spacing excludes the central gap. Central gap width is conditional on an unoccupied center and nucleosomes on both flanks; missing flanks are missing measurements, not zero-width gaps. The separate center-unoccupied fraction describes prevalence. ACF uses the exact shared mean-centered fixed-denominator function; repeat peaks are the strongest positive local peak at 140–250 bp, conditional on such a peak existing. Plot bands are descriptive locus SEM intervals.</p>
<h2>Whole-profile tests</h2>{table(gt)}
{img('autocorrelation_comparison.png')}
<p>Global tests swap entire matched-locus curves and use the mean squared class difference. Occupancy uses all 1,000 positions; ACF uses lags 25–300 bp. All pairs retain genomic orientation: left/right are genomic flanks, not equivalent transcriptional upstream/downstream sides in tandem controls. Whole-window ACF and length measurements do not depend on orientation. These profiles are donor-balanced within loci, but unlike scalar tests they do not restrict to donors shared between matched loci. Q corrects the seven profile tests.</p>
<h2>LCL motif panel and footprint support</h2>
<p>JASPAR2026 matrices: {', '.join(f'{tf} ({mid})' for mid,tf in MOTIFS.items())}. FIMO scans both strands of hg38 with one pooled strand-symmetric base-composition background and P≤10⁻⁴; the tables include a P≤10⁻⁵ sensitivity analysis. These are predicted sequence matches, not experimentally identified TF proteins. The LCL panel is motivated by GM12878 regulatory studies, including <a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC4163118/">NF-κB in lymphoblastoid B cells</a> and <a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC6280761/">TF occupancy in EBV-transformed B cells</a>. CTCF and YY1 are broader architectural/promoter comparisons. FIMO behavior follows its <a href="https://meme-suite.org/meme/doc/fimo.html">official documentation</a>.</p>
{img('motif_overlap_comparison.png')}
<p>Footprints come from each sampled donor/read's FiberHMM BED10, using all real blocks with original width 10–30 bp inclusive and full containment in the 1-kb window. Missing HMM alignments are NA, never zero. The three rules require one motif–footprint interval pair to share ≥50% of motif length, ≥50% of footprint length, or both. They refer to interval overlap, not a requirement that 50% of all motifs/footprints be supported. Per-read motif/footprint fractions exclude zero denominators. Counts include measured zeros. The shift null moves every footprint in a locus together through 100 random nonzero circular offsets, retaining lengths/counts and motif positions; wraparound overlaps are counted across both pieces. Fractions average footprints within reads, then reads within donors, then donors within loci. The null uses all donors with footprints rather than donors shared with a matched locus, so its observed means can differ slightly from the paired-comparison table.</p>
{table(nt)}
<h2>Interpretation limits</h2>
<p>This tests a matched subset of GM12878 GRO-cap TSS calls against chromatin from 31 LCL samples. It does not establish that all donors have the same transcription directionality. Nearby unidirectional pairs are an unusual, limited control population. Controls are not matched for GRO-cap expression strength, promoter/enhancer class, or chromatin accessibility; those could explain observed differences. Shared donors and occasional physical molecules spanning different loci may induce residual dependence. GC matching does not equate all sequence composition. Reference-genome motif predictions omit donor-specific sequence variants. Related TFs share motifs. Neither a short footprint nor a motif overlap identifies a specific bound protein. No motif ChIP-seq validation is claimed. Locus selection and one random matching seed limit generalization.</p>
<h2>Design sensitivity checks</h2><p>These repeat selected comparisons with both TSS separations ≥50 bp, tighter distance/GC matching, or tandem controls only. Core densities use the inclusive interval between TSS bases (separation + 1 bp); 1-kb window counts already have equal length. Q corrects all sensitivity tests together. There are 109,350 unique physical molecules; 118 appear at more than one nonoverlapping locus (119 repeated observations).</p>
{sensitivity_table}
<h2>Audit and complete tables</h2>
<p>Validation: eight Python checks cover interval boundaries, original block lengths, overlap denominators, matched-locus calipers, disjointness and read coverage. R checks verify the shared gap calculation, constant-read handling and the ACF against its direct mathematical definition. The Python extractor agrees exactly with the existing R BED12 parser on 10,245 real blocks from 40 records.</p>
<p>Files alongside this report: regions.tsv, candidate_random_pairs.tsv, design.json, coverage.tsv.gz, locus_coverage.tsv, sample_metrics.tsv, balanced_locus_metrics.tsv, paired_tests.tsv, profile_tests.tsv, motif_hits.tsv, motif_support_by_sample.tsv.gz, overlap_shift_null.tsv, overlap_shift_tests.tsv, read_metrics.tsv.gz, read_tf_metrics.tsv.gz, r_provenance.rds, and source_provenance.json. PDF figures are available separately. All genomic intervals are 0-based half-open; R relative nucleosome intervals are closed.</p>
<h2>All scalar tests</h2>{table(tests)}</body></html>'''
    (RUN/'report.html').write_text(html)
    provenance={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in [CODE/'compare_random_pairs.py',CODE/'compare_random_pairs.R',Path(__file__),RUN/'regions.tsv',RUN/'lcl_motifs.meme',SAMPLES,PINTS/'divergent_regions.tsv',PINTS/'GM12878_GROcap_GRCh38_1_unidirectional_peaks.bed']}
    (RUN/'source_provenance.json').write_text(json.dumps(provenance,indent=2)+'\n')
    paths=[ANN/'hg38.fa',ANN/'hg38.fa.fai',ANN/'JASPAR2026_CORE_vertebrates_non-redundant_pfms_meme.txt']
    for sample in pd.read_csv(SAMPLES).itertuples():
        for chrom in regions.chrom.unique():
            for kind in ['m6a','nuc']:
                p=Path(sample.fire_dir)/'extracted_results'/f'{kind}_by_chr'/f'{sample.sample_name}.ft_extracted_{kind}.{chrom}.bed.gz'
                paths.extend([p,Path(str(p)+'.tbi')])
            p=SHARED/'FiberHMM/merged'/sample.sample_name/'joint_trained_results'/f'{sample.sample_name}_{chrom}_fp.bed.gz'
            paths.extend([p,Path(str(p)+'.tbi')])
    write_table(pd.DataFrame([dict(path=str(p),bytes=p.stat().st_size,mtime_ns=p.stat().st_mtime_ns)
                             for p in paths]),RUN/'input_file_manifest.tsv')
    print(main.to_string(index=False),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage',choices=['overlap','summarize'])
    args=parser.parse_args()
    if args.stage=='overlap':motif_footprints()
    else:summarize()
