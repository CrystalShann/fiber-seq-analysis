# LCL cCRE co-accessibility

## Scripts

- `LCL_fire_universe.sh`: creates the pooled FIRE/cCRE universe, gene links, and sample manifest.
- `LCL_read_spans.sh`: extracts primary aligned blocks per sample so deletions and skipped regions do not count as covered bases.
- `LCL_coaccess_cres.py`: counts the four joint accessibility states per cCRE pair and pools the 31 samples.
- `LCL_run_coaccess.sh`: submits the pooled calculation.
- `LCL_coaccess_noXCI.py`: recomputes the comparison using male samples on chrX and saves inferred sample-sex metadata.
- `LCL_co-access.Rmd`: summarizes pooled/noXCI results and draws top-pair molecule figures.
- `LCL_co-access_v2_perm_methy_prop.Rmd`: examines donor accessibility and methylation proportions with permutation comparisons for selected pairs.
- `LCL_fit_v3_donor_log_reg.R`: fits donor-adjusted logistic models and writes result tables.
- `LCL_run_v3_donor_log_reg.sh`: submits donor-adjusted fitting.
- `LCL_co-access_v3_donor_log_reg.rmd`: loads the saved donor-adjusted results and plots comparisons.

## Paths

- Samples: `/project/spott/1_Shared_projects/LCL_Fiber_seq/Data/LCL_sample_metatable_merged_samples_31samples.csv`
- FIRE inputs: `/project/spott/1_Shared_projects/LCL_Fiber_seq/FIRE/results/<sample>/`
- cCREs/TSSs: `/project/spott/cshan/annotations/GRCh38-cCREs.bed` and `/project/spott/cshan/annotations/gencodev46_Ensembl_canonical_TSS.bed`
- CRAM reference: `/project/spott/reference/human/GRCh38.p14/hg38.fa`
- Root: `/project/spott/cshan/fiber-seq/LCL_project/co-accessibility/CRE_co-accessibility_FIRE/`
- Outputs under that root: `universe/`, `<sample>/<sample>.aligned_blocks.bed.gz`, `coaccess/LCL_coaccess_pairs.tsv.gz`, `coaccess/LCL_pair_sample_counts.tsv.gz`, `coaccess/noXCI/`, and `coaccess/donor_adjusted/`.
- Logs: `/project/spott/cshan/fiber-seq/results/logs/`

## Run order

Build the universe, finish the read-block array, and then submit pooled co-accessibility. Run `LCL_coaccess_noXCI.py` before the donor-adjusted model, which reads its sample-sex table. Render the corresponding notebooks after their calculations finish. Exact commands and counting rules are in the [main co-accessibility README](../../README.md).
