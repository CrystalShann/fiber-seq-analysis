# Genome-wide canonical-promoter entropy

## Input paths

- Sample metadata: `/project/spott/1_Shared_projects/LCL_Fiber_seq/Data/LCL_sample_metatable_merged_samples_31samples.csv`
- Phased-sample metadata: `/project/spott/1_Shared_projects/LCL_Fiber_seq/Data/LCL_sample_metatable_merged_phased_27samples.csv`
- Canonical TSSs: `/project/spott/cshan/annotations/gencodev46_Ensembl_canonical_TSS.bed`
- Gene annotation: `/project/spott/cshan/annotations/gencode.v46.annotation.gtf.gz`
- Reference genome: `/project/spott/cshan/annotations/hg38.fa` and `/project/spott/cshan/annotations/hg38.fa.fai`
- m6A calls: `/project/spott/1_Shared_projects/LCL_Fiber_seq/FIRE/results/<sample>/extracted_results/m6a_by_chr/<sample>.ft_extracted_m6a.<chrom>.bed.gz`
- FIRE elements: `/project/spott/1_Shared_projects/LCL_Fiber_seq/FIRE/results/<sample>/additional-outputs-v0.1/fire-peaks/<sample>-v0.1-fire-elements.bed.gz`
- FiberHMM footprints: `/project/spott/1_Shared_projects/LCL_Fiber_seq/FiberHMM/merged/<sample>/joint_trained_results/<sample>_<chrom>_fp.bed.gz`
- Combined footprints for example panels: `/project/spott/1_Shared_projects/LCL_Fiber_seq/FiberHMM/merged/combined/joint_trained_tracks/<chrom>/combined_<chrom>_<size-bin>_fps.bed.gz`
- Nucleosome calls for example panels: `/project/spott/1_Shared_projects/LCL_Fiber_seq/FIRE/results/<sample>/extracted_results/nuc_by_chr/<sample>.ft_extracted_nuc.<chrom>.bed.gz`
- Puffin weights: `/project/spott/cshan/envs/puffin/puffin_src/resources/puffin.pth`
- DNase peaks: `/project/spott/cshan/annotations/LCL_public_data/DNase_ENCFF073ORT.bed`
- DNase signal: `/project/spott/cshan/annotations/LCL_public_data/DNase.ENCFF743ULW.bigWig`
- ENCODE expression: `/project/spott/cshan/annotations/LCL_public_data/gene_quan_ENCSR820PHH/ENCFF873VWU.gene_quan.tsv` and `/project/spott/cshan/annotations/LCL_public_data/gene_quan_ENCSR820PHH/ENCFF345SHY.gene_quan.tsv`
- Expression dispersion: `/project/spott/cshan/annotations/LCL_public_data/Einarsson_2022_eLife_80943/supplementary_file_2.tsv`
- ChromHMM states: `/project/spott/cshan/annotations/LCL_public_data/roadmap_E116_chromHMM/hg38lift/E116_18_core_K27ac_hg38lift_mnemonics.bed.gz`
- ChromHMM labels: `/project/spott/cshan/annotations/LCL_public_data/roadmap_E116_chromHMM/model/labelmap_18_core_K27ac.tab`
- Histone track paths: `/project/spott/cshan/annotations/LCL_public_data/histone_chip/files.tsv`
- Published QTL files: `/project/spott/cshan/annotations/LCL_public_data/QTL/`
- Coordinate-conversion chains: `/project/spott/cshan/annotations/hg18ToHg38.over.chain.gz` and `/project/spott/cshan/annotations/hg19ToHg38.over.chain`
- YRI genotypes: `/project/spott/reference/YRI_genotypes/human.YRI.hg38.all.AF.gencode.filtered.vcf.gz`
- Phasing files for example panels: `/project/spott/1_Shared_projects/LCL_Fiber_seq/preprocess_final_merged_samples/<sample>/`

Existing downstream inputs, relative to the run directory below:

- `tables/entropy_quartile_genes.tsv`
- `tables/entropy_quartile_enrichment.tsv`
- `tables/entropy_enrichment_background.tsv`
- `histone_chip/encode_file_metadata.json`

## Output paths

Run directory: `/project/spott/cshan/fiber-seq/LCL_project/entropy/molecule_cluster_entropy/gencode_v46_autosomal_tss_1kb/consensus_k15_n0.5/`

All outputs within `gencode_v46_autosomal_tss_1kb` now live in this run directory. Paths below are relative to the run directory. Downstream scripts also read the saved entropy, sample and assignment files listed here.

- Prepared inputs and original summary tables: `source_tables/genes.tsv`, `source_tables/samples.tsv`, `source_tables/gene_molecule_cluster_entropy.tsv`, `source_tables/read_qc.tsv`, `source_tables/valid_gene_summary.tsv`
- Saved configuration: `config.rds`
- Gene sets: `gene_sets/*.gmt`
- Gene checkpoints: `per_gene/<chrom>/<gene_id>.rds`
- Report entropy: `tables/gene_molecule_cluster_entropy.tsv`
- Cluster assignments: `tables/assignments/<chrom>/<gene_id>_read_clusters.tsv`
- Cluster proportions: `tables/cluster_proportions.tsv`
- Sequence and Puffin: `sequence_motifs/parameters.json`, `sequence_motifs/tables/*.tsv`
- Accessibility: `accessibility/tables/gene_entropy_accessibility.tsv`, `accessibility/tables/accessibility_entropy_correlations.tsv`, `accessibility/tables/accessibility_by_entropy_group.tsv`, `accessibility/tables/entropy_by_dnase_peak.tsv`
- Footprint counts: `footprints/tables/gene_footprint_counts.tsv`
- Footprint correlations: `footprints/tables/descriptive_correlations.tsv`
- Footprint entropy groups: `footprints/tables/entropy_group_summary.tsv`
- Expression: `expression/tables/gene_entropy_expression.tsv`, `expression/tables/expression_entropy_correlations.tsv`, `expression/tables/expression_by_entropy_group.tsv`
- ChromHMM: `chromhmm_r/tables/*.tsv`, `chromhmm_r/parameters.json`
- QTL annotations: `tables/window_qtl_variants.tsv`
- Histone extraction: `histone_chip/tss_entropy_ordered.bed`, `histone_chip/tss_histone_matrix.gz`, `histone_chip/genes.tsv`, `histone_chip/signal_coverage.tsv`, `histone_chip/extraction_parameters.json`
- Histone summaries: `histone_chip/average_profiles.tsv`, `histone_chip/display_scales.tsv`, `histone_chip/parameters.json`
- Summary figures: `plots/*.pdf`
- Footprint figure: `plots/footprints_vs_entropy.pdf`
- Example figures: `plots/examples/<gene>_<gene_id>/*.pdf`, `plots/qtl_genes/<gene>_<gene_id>/*.pdf`
- Slurm logs: `logs/*.log`
- Output-move audit (original paths and file checksums): `logs/output_reorganization_20261208.json`

Rendered report: `/project/spott/cshan/fiber-seq/docs/annotate_promoter_cluster/all_protein_coding_TSS_entropy.html`

The HTML contains all R Markdown chunks, folded by default, and offers a source download. Gene tables precede the example plotting chunks. A final knit check requires all 32 default example figures to be embedded: two each for ZC2HC1A, C18orf21, YWHAG, TMEM244, PCDHA1 and ACTL8; 14 for POU2AF1; and six for IL21R.

Render the complete report on Slurm with:

```bash
sbatch code/entropy/genomewide_canonical/render_genomewide_report.sh
```

The clustering launcher now treats `--out` / `GENOMEWIDE_OUT` as the run directory itself, with prepared and collected source tables under `source_tables/`. Saved configurations and checkpoint contents retain their original provenance; the existing source-hash checks still apply when resuming clustering.

## Scripts

- `genomewide_canonical_entropy.R`: Prepares the canonical TSS cohort, clusters the spanning fibers for each gene, and calculates entropy. Collects the saved per-gene results into tables.
- `run_genomewide_entropy.sh`: Sets the R environment and runs the prepare, run or collect step of the entropy calculation.
- `submit_genomewide_entropy.sh`: Submits the gene batches to Slurm. Submits a collection job after those batches finish.
- `analyze_genomewide_entropy.R`: Calculates sequence, accessibility, footprint, expression, ChromHMM, QTL and histone summaries. Footprints use low/middle/high entropy groups and descriptive Spearman correlations.
- `run_genomewide_analysis.sh`: Sets the R environment and runs selected analysis stages. Provides the shared Slurm settings.
- `submit_footprint_entropy.sh`: Submits TF-footprint entropy-group summaries as one Slurm job. Reuses saved counts in the selected output directory (or `--input` TSV) when available. Missing counts are built from existing FiberHMM BED calls; `--recount` explicitly repeats that counting. No BAM extraction or footprint calling runs.
- `score_sequence_motifs.py`: Extracts reference-sequence features and runs the Puffin model. Saves motif scores for the R analysis.
- `extract_accessibility_features.py`: Reads DNase peaks and signal. Measures FIRE coverage on the fibers used for entropy.
- `extract_footprint_features.py`: Counts FiberHMM footprints in the 10-<30, 30-<60 and 60-80 bp size bins within TSS ±500 bp. Keeps the saved entropy fibers and records missing footprint data.
- `extract_histone_profiles.py`: Uses deepTools to extract histone signal around each TSS. Saves the signal matrix and coverage information.
- `render_genomewide_report.sh`: Knits the complete report and replaces the local HTML only after success. Uses the run directory for Slurm logs and temporary render files.
- `all_protein_coding_TSS_entropy.rmd`: Reads the saved analysis tables and creates the report and PDF figures. Shows footprint abundance as boxplots across entropy groups.
