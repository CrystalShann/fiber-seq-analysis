# Curated Pol II example genes

## Scripts

- `01_run_gene_examples.R`: extracts fully spanning promoter reads, clusters m6A patterns, and saves read/footprint examples and assignments.
- `02_extract_read_features.R`: extracts per-read and per-gene chromatin features directly from the source data.
- `03_promoter_cpg.R`: calculates promoter CpG methylation for the saved full-span read cohort.
- `04_gene_body_pol2.R`: counts 30–60 bp footprint candidates within annotated gene bodies and summarizes their overlap with Pol II peaks.
- `pol2_pausing_functions.r`: shared paths, input extraction, feature calculations, and example plotting functions.
- `run_gene_examples.sh`: sets the project R environment and runs the supplied R script; defaults to `01_run_gene_examples.R`.
- `summarize_recurrent_patterns.Rmd`: presents read features, recurring cluster patterns, promoter annotations, and gene summaries.
- [recurrent_cluster_features](recurrent_cluster_features/README.md): summaries of existing clusters and recurring profiles.
- [promoter_annotation](promoter_annotation/README.md): Puffin motifs, CpG preparation, and expression annotations.

## Input/output paths

- Genes: `/project/spott/cshan/fiber-seq/code/Pol2/PolII/example_gene_list.tsv`
- Samples: `/project/spott/1_Shared_projects/LCL_Fiber_seq/Data/LCL_sample_metatable_merged_samples_31samples.csv`
- m6A/nucleosomes: `/project/spott/1_Shared_projects/LCL_Fiber_seq/FIRE/results/<sample>/extracted_results/`
- TF footprints: `/project/spott/1_Shared_projects/LCL_Fiber_seq/FiberHMM/merged/combined/joint_trained_tracks/`
- TSSs: `/project/spott/cshan/annotations/fantom5_LCL/fantom5.hg38.LCL.dominant_TSS.bed.gz` and `/project/spott/cshan/annotations/gencodev46_Ensembl_canonical_TSS.bed`
- Public annotations/signals: `/project/spott/cshan/annotations/LCL_public_data/`; gene models: `/project/spott/cshan/annotations/gencode.v46.annotation.gtf.gz`.
- Output root: `/project/spott/cshan/fiber-seq/LCL_project/Pol2/PolII/`
- Key outputs: `recurrent_patterns/tables/<group>/<gene>_read_clusters.tsv`, `<gene>_clustering.rds`, `read_features/tables/read_features.tsv.gz`, `read_features/tables/gene_features.tsv`, `read_features/bins/`, and `gene_body_pol2/tables/`, relative to the output root.

## Run order

From the project root, use `bash code/Pol2/PolII/run_gene_examples.sh code/Pol2/PolII/<script>.R` in the project compute environment. Run `01_run_gene_examples.R` and `02_extract_read_features.R`, then `03_promoter_cpg.R` and the recurrent-cluster workflow. `04_gene_body_pol2.R` is a separate gene-body analysis. Run required promoter-annotation steps before rendering `summarize_recurrent_patterns.Rmd`.
