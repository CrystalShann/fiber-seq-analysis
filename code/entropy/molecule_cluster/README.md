# Molecule-cluster entropy

Calculates promoter entropy for the curated example-gene panel from saved molecule-cluster assignments.

## Input paths

- Gene list: `/project/spott/cshan/fiber-seq/code/Pol2/PolII/example_gene_list.tsv`
- Original assignments and promoter coordinates: `/project/spott/cshan/fiber-seq/LCL_project/Pol2/PolII/recurrent_patterns/tables/<group>/<gene>_read_clusters.tsv` and `<gene>_clustering.rds`
- Saved read cohort: `/project/spott/cshan/fiber-seq/LCL_project/Pol2/PolII/read_features/tables/read_features.tsv.gz`
- Expression: `/project/spott/cshan/fiber-seq/LCL_project/Pol2/PolII/read_features/tables/gene_features.tsv`
- Consensus assignments: `/project/spott/cshan/fiber-seq/LCL_project/Leiden_manhattan/parameters_test/tables/<assignment-run>/<group>/<gene>_read_clusters.tsv`
- Reference: `/project/spott/cshan/annotations/hg38.fa` and its `.fai` index.

| Settings | Consensus `<assignment-run>` | Output `<run>` |
| --- | --- | --- |
| Default, original assignments | Uses original-assignment path above | `tss_2kb_k10_n1_non_consensus` |
| `CONSENSUS_K=10`, `CONSENSUS_RESOLUTION=1` | `consensus_cluster` | `tss_2kb_consensus_k10_n1` |
| Other k/resolution, no flank override | `consensus_cluster_k<K>_n<R>` | `tss_2kb_consensus_k<K>_n<R>` |
| Also `CONSENSUS_FLANK=500` | `tss_1kb_consensus_k<K>_n<R>` | Same as assignment run |
| Also `CONSENSUS_FLANK=250` | `tss_500bp_consensus_k<K>_n<R>` | Same as assignment run |

`K` in folder names means nearest neighbors and `R` means Leiden resolution. Inclusive TSS ±500 and ±250 bp windows contain 1,001 and 501 bases. Flank-specific runs use their own assignments as the read cohort.

## Calculation

1. Load each gene's assignments. Identify molecules by sample and original read ID; count repeated identical assignments once. Exclude unresolved identities, invalid labels, and conflicting cluster assignments.
2. Count molecules in each cluster and calculate `p_i = n_i / N`, where `N` is the gene's total assigned molecules. Every assigned molecule has equal weight; small clusters are retained.
3. Calculate Shannon entropy in bits: `H = -sum(p_i * log2(p_i))`. More evenly populated clusters give higher entropy. Two equally populated clusters give `H = 1` bit.
4. Calculate normalized entropy `H / log2(C)` and effective states `2^H`, where `C` is the number of occupied clusters. One cluster gives `H = 0`, effective states `1`, and normalized entropy `NA`; no assignments gives all three measures `NA`.
5. Keep all genes in the table, but mark a gene `valid` only with **more than 20 assigned molecules and more than one cluster**. Group summaries and sequence comparisons use valid genes.
6. Extract the exact promoter sequence. Calculate GC fraction `(C+G)/L`, CpGs per kb `1000*CG/L`, and CpG observed/expected `CG*L/(C*G)`, where `L` is sequence length and `CG` counts CG dinucleotides. Flag missing or ambiguous sequence.

The script reuses saved clusters without reclustering or downsampling. Sequence comparisons include Spearman and Pearson correlations and a rank regression adjusted for gene group, read count, and expression. Existing significance calculations apply BH correction across the three sequence features within each run.

## Output paths

Root: `/project/spott/cshan/fiber-seq/LCL_project/entropy/molecule_cluster_entropy/<run>/`

- `tables/gene_molecule_cluster_entropy.tsv`: entropy, molecule counts, cluster counts, and status for each gene.
- `tables/cluster_proportions.tsv`: counts and proportions per gene and cluster.
- `tables/gene_group_summary.tsv`: entropy summaries for valid genes in each group.
- `tables/promoter_sequence_features.tsv`: sequence features, entropy, coordinates, and expression.
- `tables/sequence_entropy_correlations.tsv`: correlations and adjusted model results.
- `plots/09_entropy_vs_gc_fraction.pdf`, `plots/10_entropy_vs_cpg_per_kb.pdf`, and `plots/11_entropy_vs_cpg_oe.pdf`: entropy versus each sequence feature, with a linear fit and confidence band.

Additional entropy distributions, rankings, cluster-count comparisons, and example heatmaps are drawn by `../archive/shannon_cluster_entropy.rmd` and the molecule-entropy section of `../archive/entropy_features.rmd`.

## Script and run

- `molecule_cluster_entropy.R`: calculates entropy from existing assignments, summarizes gene groups, extracts promoter sequence features, and saves sequence comparisons and PDFs.

From `/project/spott/cshan/fiber-seq`:

```bash
bash code/Pol2/PolII/run_gene_examples.sh code/entropy/molecule_cluster/molecule_cluster_entropy.R
```

Set `CONSENSUS_K`, `CONSENSUS_RESOLUTION`, and optionally `CONSENSUS_FLANK` to select another existing assignment run.
