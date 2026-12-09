# Intergenic versus promoter Pol II

- `pol2_consensus_fire_footprints.py`: counts spanning reads, FIRE accessibility, and 30–60 bp footprints at intergenic Pol II consensus sites, then pools samples.
- `intergenic_vs_tss_pol2_chromatin_states.r`: annotates intergenic/promoter windows with cCREs and ChromHMM states, extracts m6A by chromosome, and summarizes frequency-ranked groups.
- `plot_intergenic_pol2_examples.R`: draws consensus-clustered example regions and summary figures; `--bars-only` skips example clustering.
- `run_intergenic_vs_tss_pol2_chromatin_states.sh`: submits the calculation stages with Slurm dependencies.

## Paths

- Intergenic atlas: `/project/spott/cshan/annotations/LCL_public_data/intergenic_pol2_Langen_2023/`
- Sample manifest: `/project/spott/cshan/fiber-seq/LCL_project/co-accessibility/CRE_co-accessibility_FIRE/universe/sample_manifest.tsv`
- Samples: `/project/spott/1_Shared_projects/LCL_Fiber_seq/Data/LCL_sample_metatable_merged_samples_31samples.csv`
- LCL source data: `/project/spott/1_Shared_projects/LCL_Fiber_seq/FIRE/results/` and `/project/spott/1_Shared_projects/LCL_Fiber_seq/FiberHMM/FiberHMM_v2/results/results_v1_trained_model/`
- Pol II peaks: `/project/spott/cshan/annotations/LCL_public_data/Pol2_chip/ENCFF886PSD.bed.gz`
- TSS/cCRE annotation: `/project/spott/cshan/annotations/gencodev46_Ensembl_canonical_TSS.bed` and `/project/spott/cshan/annotations/GRCh38-cCREs.bed`
- ChromHMM: `/project/spott/cshan/annotations/LCL_public_data/roadmap_E116_chromHMM/hg38lift/E116_18_core_K27ac_hg38lift_dense.bed.gz`
- Results: `/project/spott/cshan/fiber-seq/LCL_project/Pol2/intergenic_Pol2/`; tables include `tables/pooled_per_peak.tsv.gz`, `chromatin_regions.tsv.gz`, chromosome m6A tables, and summary TSVs; figures are under `plots/`.
- Logs: `/project/spott/cshan/fiber-seq/results/logs/`

## Run order

Use `bash code/Pol2/intergenic_Pol2/run_intergenic_vs_tss_pol2_chromatin_states.sh <stage>` from the project root. For a fresh run, submit `fire_fp`, wait, submit `fire_fp_summary`, wait, then run the wrapper without a stage to submit `states -> m6a array -> summarize`. Submit `plots` after those finish. The `rank` shortcut reruns counting, ranking, and plots while reusing existing chromosome m6A tables.
