# Molecule-cluster entropy


Run `bash code/Pol2/PolII/run_gene_examples.sh code/entropy/molecule_cluster/molecule_cluster_entropy.R`.
Outputs go exclusively to `LCL_project/entropy/molecule_cluster_entropy/<run>/{tables,plots}`,
one folder per clustering run: `k10_n1_non_consensus` (default, the original clusters below),
`consensus_k<K>_n<R>` (env `CONSENSUS_K`, `CONSENSUS_RESOLUTION`: consensus clusters of
`LCL_project/Leiden_manhattan/parameters_test/tables/consensus_cluster_k<K>_n<R>`) and
`tss_1kb_consensus_k<K>_n<R>` (plus `CONSENSUS_FLANK=500`: consensus clusters of every read
spanning TSS +/-500 bp). The script writes tables and standalone sequence-association figures;
set `MOLECULE_RUN=<run>` for the notebook's other figures. The shared `../entropy_features.rmd` reads these
tables to generate PDFs; run its chunks after calculation. This calculation does not read or rewrite nucleosome entropy outputs.

The script uses original `recurrent_patterns/tables/<group>/<gene>_read_clusters.tsv`
assignments for the example gene list. These represent the original full-span promoter
clustering cohort (TSS +/-1000 bp). No new clustering or resampling is performed.
The downstream recurrent-family `eligible` flag is not a read eligibility filter:
small original clusters are retained. The saved read-feature cohort is used only
to identify missing assignments; assigned reads outside that cohort are also retained.
Reads are deduplicated within genes using sample-qualified IDs. Identical repeated
labels count once, conflicting valid labels are excluded as ambiguous, and missing
or invalid labels are excluded from assigned-read denominators. A valid label with
an additional invalid duplicate is retained. Unresolvable read identities cannot
enter unique-read denominators. Missing assignment files are not reconstructed from families.

Raw entropy is `-sum(p*log2(p))`, normalized entropy is `H/log2(K)` for K>=2,
and effective states are `2^H`. For K=1, H=0 and normalized entropy is NA; for
no assigned reads all entropy measures are NA. Proportions are validated to sum
to one.

Tables include gene estimates, cluster counts/proportions and group summaries
(one observation per gene, no adjustment for depth or clustering resolution).
PDFs show raw/normalized entropy by group and entropy versus cluster count.
No session information or run metadata are generated.

## Promoter sequence features

Each run also writes `tables/promoter_sequence_features.tsv` and
`tables/sequence_entropy_correlations.tsv`. The first joins the entropy estimates to
sequence features, saved TSS coordinates/source, exact window bounds, base counts,
sequence quality status and GM12878 mean TPM. The second tests raw Shannon entropy
against three features:

| Feature | Definition |
|---|---|
| `gc_fraction` | (C + G) / window length |
| `cpg_per_kb` | 1000 x number of CG dinucleotides / window length |
| `cpg_oe` | CG count x window length / (C count x G count); NA if C or G is absent |

These are reference-sequence features, not methylation levels or motif-binding calls.
`extract_sequence_features(regions, genome)` accepts any table with `chrom`, `start1`
and `end1` (1-based inclusive), retaining identifiers such as promoter, gene and
transcript IDs. It uses the indexed hg38 FASTA with Rsamtools/Biostrings. Features are
unchanged by reverse complementation. Missing contigs, out-of-bounds windows and
non-ACGT sequence are flagged and excluded from correlations; windows are not clipped.
The output also includes equivalent BED coordinates `start0 = start1 - 1`, `end0 = end1`.

The current panel uses the anchors saved with the original clustering. With
`CONSENSUS_FLANK`, sequence extraction uses that exact symmetric window; otherwise it
uses the saved `analysis_start` and `analysis_end`. Inclusive +/-500 and +/-250 bp
windows contain 1001 and 501 bases, respectively. The existing entropy, cluster and
group-summary tables retain their definitions and filters.

Spearman correlations use genes with `status == 'valid'` and usable sequence.
Pearson r is also reported descriptively for literature comparisons. The adjusted
model is `rank(H) ~ rank(feature) + group + log2(n_assigned_reads) + log1p(tpm_mean)`,
fit separately for each feature on complete cases; the group term is omitted if
only one group is present. Its coefficient is a rank-regression slope, not a partial
correlation. Unestimable models return NA. Benjamini-Hochberg FDR is applied across
the three features within each run, separately for Spearman and adjusted-model tests.
For a joint claim across multiple windows or clustering runs, recompute FDR over
the corresponding combined test family. Effective states `2^H` have the same ranks
as H, so testing their Spearman associations again would duplicate the tests.

`plot_sequence_entropy()` writes three standalone scatterplots to each run's `plots/`
folder, as PDF only: `09_entropy_vs_gc_fraction`, `10_entropy_vs_cpg_per_kb`, and
`11_entropy_vs_cpg_oe`. Each shows raw entropy against the feature, with one point per
valid gene colored blue, the pooled Spearman correlation and FDR, and a
descriptive pooled linear fit with a 95% confidence band. These figures are not
included in either Rmd notebook.

For example, to regenerate the 1 kb sequence analysis together with its entropy tables:

```bash
CONSENSUS_K=15 CONSENSUS_RESOLUTION=0.5 CONSENSUS_FLANK=500 \
  bash code/Pol2/PolII/run_gene_examples.sh code/entropy/molecule_cluster/molecule_cluster_entropy.R
```

Use `CONSENSUS_FLANK=250` for the existing 500 bp run. The standalone sequence extractor
can process a larger TSS table, but the main entropy runner still uses the current
150-gene panel and existing cluster assignments; it does not perform genome-wide clustering.

### Coordinates for a future genome-wide analysis

Use all transcript records from the existing hg38 GENCODE v46 GTF. The annotated TSS
is transcript `start` on `+` and transcript `end` on `-`, both 1-based inclusive.
Represent a TSS at position t as `[t-1, t)` in BED. Use one consistent annotated-TSS
catalogue for the primary analysis and retain CAGE support as a separate annotation,
rather than replacing some annotated starts with dominant CAGE sites. Preserve gene
and transcript mappings, collapse identical genomic TSS coordinates/strand for
sequence extraction, and do not treat transcripts sharing one start as independent
promoters. Nearby/overlapping windows also need dependence-aware statistical analysis.
The existing `gencode.v46.annotation_all_tss.bed` has padded 20 bp intervals, so derive
exact starts from the GTF rather than treating a BED boundary as the TSS.

For genome-wide inference, also assess read-depth and clustering-resolution sensitivity,
sample composition, and annotation/activity support. The current validity filter excludes
K=1 loci; a future all-promoter diversity analysis should retain sufficiently covered
single-cluster promoters (H=0, effective states=1) rather than excluding this endpoint.

### Related sequence-entropy literature

- [Fang et al., 2023, Nucleic Acids Research](https://doi.org/10.1093/nar/gkad050), Figure 3C:
  Pearson r=-0.21 between CpG observed/expected ratio and normalized CpG-methylation
  entropy in 250 bp regions within 20 kb of TSSs. Their normalization is by the number
  of CpG sites, not the observed cluster count. Compare this predictor with `cpg_oe`,
  not `cpg_per_kb`. Their assay, entropy definition, sampling and windows differ here.
- [Tanaka et al., 2010, Chromosoma](https://doi.org/10.1007/s00412-010-0264-y):
  Pearson r=-0.243 between genome-wide nucleosome positional entropy and GC content,
  using seven yeast nucleosome maps. This is a related but different measure of
  chromatin heterogeneity, not a direct benchmark for human Fiber-seq cluster entropy.
- [Xie et al., 2011, Nucleic Acids Research](https://doi.org/10.1093/nar/gkr017), Table 2:
  higher Alu methylation entropy was associated with higher GC content and lower CpG
  observed/expected ratio. The sequence comparisons use group tests rather than a
  directly comparable correlation coefficient, and the loci are Alu repeats.

## Findings from the current LCL cohort

149 of 150 genes have valid assignments: 75,276 assigned gene/fiber observations
across 795 original clusters. SLC44A4 has no valid assignments. CLEC12B is included
because this analysis does not require nucleosome calls. One gene has only one
cluster, so normalized entropy is available for 148 genes.

| Group | Genes | Median H (bits) | Median normalized H | Median effective states | Median K | Median assigned fibers |
|---|---:|---:|---:|---:|---:|---:|
| Housekeeping | 50 | 2.4491 | 0.9727 | 5.4607 | 6 | 544 |
| Cell-type-specific | 50 | 2.2519 | 0.9583 | 4.7632 | 5 | 516.5 |
| Nonexpressed | 49 | 2.2573 | 0.9722 | 4.7809 | 5 | 558 |

Housekeeping genes have the highest median raw entropy; cell-type-specific and
nonexpressed genes have similar medians. Median normalized entropy is similar in
all three groups, and the high values indicate relatively even read proportions
across each gene's observed clusters.

Raw entropy strongly tracks observed cluster count (Spearman rho=0.951), but
has little association with assigned-read depth (rho=0.061).
Normalized entropy has little association with cluster count (rho=-0.047). The higher housekeeping raw entropy is therefore consistent with
more observed states rather than a strong difference in cluster evenness.
This is descriptive: normalized entropy does not remove clustering-resolution
or read-depth effects, and these cluster states are not direct counts of
biochemically distinct promoter states.
