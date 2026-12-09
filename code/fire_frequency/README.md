# FIRE frequency and TF motif enrichment

Measures FIRE frequency across the four macrophage LPS timepoints (0, 5, 10, and 15 minutes). Frequency is the fraction of fully spanning reads with one FIRE element covering at least half of the region.

## Input paths

- FIRE peaks, elements, and filtered CRAMs: `/project/spott/lizarraga/pacbio_analysis/macrophage_project/merged_hifi_bams/FIRE/<sample>/`
- CRAM reference: `/project/spott/reference/human/GRCh38/hg38.fa`
- Sequence-extraction reference: `/project/spott/cshan/annotations/hg38.fa`
- Motifs: `/project/spott/cshan/annotations/JASPAR2026_CORE_vertebrates_non-redundant_pfms_meme.txt`
- RNA sample sheet/counts: `/project/spott/lizarraga/pacbio_analysis/macrophage_project/rna_seq/aligned/` (`sample_names.txt` and STAR `ReadsPerGene.out.tab` files).
- RNA gene annotation: `/project/spott/lizarraga/human_references/gencode.v46.annotation.gtf`
- TF footprints: `/project/spott/cshan/fiber-seq/macrophage_project/FiberHMM/extract/firehmm_tf/<LPS0|LPS5|LPS10|LPS15>/`
- m6A for example figures: `/project/spott/cshan/fiber-seq/macrophage_project/FiberHMM/extract/ft_result_dir/`

## Scripts

- `01_make_fire_universe.sh`: merges FIRE peaks from all four timepoints into one shared set of regions.
- `02_read_spans.sh`: extracts and indexes primary aligned read spans for each timepoint.
- `03_fire_frequency.py`: counts spanning reads and FIRE-positive reads and calculates frequency per region/timepoint.
- `run_fire_frequency.sh`: submits the frequency calculation to Slurm.
- `04_pairwise_differential.R`: compares FIRE/non-FIRE read counts for all six timepoint pairs using Fisher tests and flags regions passing the coverage filter.
- `05_vis_fire_freq.Rmd`: plots FIRE-frequency comparisons and example regions.
- `motif_fimo_scan.sh`: scans differential/background region sequences with JASPAR motifs using FIMO. Existing results are reused unless `--force` is supplied.
- `motif_footprint_overlap.py`: identifies motif hits supported by high-scoring 10–80 bp footprints inside FIRE elements on the same molecule; used by the notebook.
- `TF_enrichment.ipynb`: described below.

## TF_enrichment.ipynb

The notebook compares TF motif presence in differential FIRE regions with a nonoverlapping background, and separately examines gains and losses between 0 and 15 minutes. It combines FIMO hits with footprint support and retains motifs whose TFs pass an RNA-expression filter (mean CPM at least 5 in an included timepoint). It calculates Fisher/BH enrichment results and produces motif logos, enrichment and expression plots, GO summaries, and selected single-molecule Leiden/footprint examples. Its final section exports an HTML report.

## Run steps

Run from `/project/spott/cshan/fiber-seq`, using the project Python/R environments.

1. Create `results/logs/`, then run `bash code/fire_frequency/01_make_fire_universe.sh`.
2. Submit `sbatch code/fire_frequency/02_read_spans.sh` and wait for all four array tasks.
3. Submit `sbatch code/fire_frequency/run_fire_frequency.sh` and wait for completion.
4. Run `Rscript code/fire_frequency/04_pairwise_differential.R`, then render `05_vis_fire_freq.Rmd` for frequency plots.
5. Open `TF_enrichment.ipynb` and run its input/sequence-preparation sections. Submit `sbatch code/fire_frequency/motif_fimo_scan.sh`, wait for FIMO, then continue the enrichment and plotting sections. The notebook includes a cell that rewrites the scan script, so review it before executing that cell.

## Output paths

Root: `/project/spott/cshan/fiber-seq/macrophage_project/fire_frequency/`

- `universe/fire_peaks_union.bed`: shared region universe.
- `<sample>/<sample>.read_spans.bed.gz` and `.tbi`: indexed read spans.
- `fire_frequency_long.tsv.gz` and `fire_frequency_wide.tsv.gz`: frequency tables.
- `pairwise_fisher.tsv.gz`: pairwise timepoint comparisons.
- `FIRE_region_fasta/`: differential/background sequences and coordinate tables.
- `tf_motif/fimo_differential/` and `tf_motif/fimo_background/`: FIMO hits.
- `tf_motif/enrichment/tables/` and `figures/`: pooled motif results and PDFs.
- `tf_motif/0_vs_15_min/`: gain/loss comparisons and example-region figures.
- `region_plots/`: extracted region data and display outputs.
- `top10_example_plots/`: combined m6A, footprint, clustering, and composition PDFs from the frequency notebook.
- HTML: `/project/spott/cshan/fiber-seq/docs/fire_frequency/TF_enrichment.html`
- Frequency-job logs: `/project/spott/cshan/fiber-seq/results/logs/`; FIMO logs: `/project/spott/cshan/fiber-seq/code/fire_frequency/fimo_*.out` and `.err`.
