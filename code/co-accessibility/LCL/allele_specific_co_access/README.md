# Allele-specific LCL co-accessibility

## Scripts

- `allele_specific_co_access_functions.py`: shared variant, read-allele, accessibility-counting, and testing functions.
- `LCL_allele_specific_co_access_pool.py`: prepares pooled comparisons for the phased cohort and the corresponding noXCI view.
- `LCL_allele_specific_co_access_run.py`: calculates allele-specific accessibility/co-accessibility results and writes summary tables.
- `LCL_run_allele_specific_co_access.sh`: runs both calculation scripts in a Slurm job.
- `hap_sele_access_plots.r`: prepares and draws phased-molecule, clustering, ACF, and domain figures.
- `haplotype_selective_chromatin_accessibility_LCL.Rmd`: assembles the saved results and figures into the report.

Inputs include `/project/spott/1_Shared_projects/LCL_Fiber_seq/Data/LCL_sample_metatable_merged_phased_27samples.csv` and the upstream tables under `/project/spott/cshan/fiber-seq/LCL_project/co-accessibility/CRE_co-accessibility_FIRE/`. Results are under `/project/spott/cshan/fiber-seq/LCL_project/co-accessibility/allele_specific_co_access/`; reports are rendered to `/project/spott/cshan/fiber-seq/docs/co_accessibility/`.

## Run order

1. Open the repository and create the log directory.

   ```bash
   cd /project/spott/cshan/fiber-seq
   mkdir -p results/logs
   ```

2. Complete the upstream LCL co-accessibility workflow before the allele-specific co-access run. Check that its required outputs exist.

   ```bash
   for file in \
     LCL_project/co-accessibility/CRE_co-accessibility_FIRE/universe/cre_universe.bed \
     LCL_project/co-accessibility/CRE_co-accessibility_FIRE/coaccess/LCL_coaccess_pairs.tsv.gz \
     LCL_project/co-accessibility/CRE_co-accessibility_FIRE/coaccess/LCL_pair_sample_counts.tsv.gz
   do
     test -s "$file" || { echo "Missing upstream output: $file"; break; }
   done
   ```

3. Submit the full allele-specific co-access run. The wrapper runs `LCL_allele_specific_co_access_pool.py` and `LCL_allele_specific_co_access_run.py`. It writes the four REF/ALT test tables plus the 27-sample pooled/noXCI comparisons and cohort/sex manifests under `LCL_project/co-accessibility/allele_specific_co_access/outputs/`.

   ```bash
   allele_specific_job=$(sbatch --parsable code/co-accessibility/LCL/allele_specific_co_access/LCL_run_allele_specific_co_access.sh)
   echo "$allele_specific_job"
   ```

4. Wait until the job reports `COMPLETED` with exit code `0:0`. Check the error log if it fails.

   ```bash
   sacct -j "$allele_specific_job" --format=JobID,State,ExitCode,Elapsed
   tail -n 30 "results/logs/LCL_allele_specific_co_access_${allele_specific_job}.err"
   ```

5. In an R session on a compute node, render the report after the allele-specific co-access job completes. This includes the molecule, clustering, ACF, and domain/CTCF figures. The notebook sources `hap_sele_access_plots.r` automatically. All tests and molecule figures use `LCL_sample_metatable_merged_phased_27samples.csv`; the 31-sample upstream data supply coordinates and per-sample counts only. Re-run the wrapper and render all figures after this cohort change; existing PDFs are not updated by editing the scripts.

   ```r
   rmarkdown::render(
     "/project/spott/cshan/fiber-seq/code/co-accessibility/LCL/allele_specific_co_access/haplotype_selective_chromatin_accessibility_LCL.Rmd",
     output_dir = "/project/spott/cshan/fiber-seq/docs/co_accessibility",
     params = list(make_molecule_plots = TRUE)
   )
   ```

6. Open `/project/spott/cshan/fiber-seq/docs/co_accessibility/haplotype_selective_chromatin_accessibility_LCL.html`.

REF/ALT tests use the same coverage threshold throughout: at least 10 REF reads and
10 ALT reads per donor and cCRE/pair. Pooled tests sum only donor/unit rows meeting
that threshold. H1/H2 tests and FIRE haplotype-peak intersections are no longer run.
Phasing remains available for assigning REF/ALT labels in molecule figures.

Donor genotypes in `pair_genotype_calls()` now come from the donor's `cell_line`
column in `phased_vcf_file`, at the exact chromosome, position, REF and ALT.
Only PASS biallelic SNVs qualify. Diploid 0/1 and 1/0 are heterozygous whether
phased or unphased; 0/0 and 1/1 are homozygous. Missing or ineligible records
are uncalled, never inferred from read counts. Individual molecules of
heterozygous donors are labelled REF or ALT by their HiPhase haplotag (a haplotag
in the phase block holding the SNV, where the GT is phased 0|1 or 1|0), as in
`lcl_filter_focal_heterozygotes()`; REF/ALT read counts are these phased reads and
remain diagnostics. The statistical tests use the same HiPhase rule
(`read_alleles()` in `allele_specific_co_access_functions.py`, from each sample's
`blocks.tsv`, `read-level-phasing.tsv` and phased VCF) and retain their separate
minimum of 10 reads per allele.

For this genotype-source change, rerun the report
`haplotype_selective_chromatin_accessibility_LCL.Rmd` with
`make_molecule_plots = TRUE`. This refreshes the domain/CTCF figures and genotype
summaries for CLASP1, SLFN5, LZIC and LINC00462, plus the GTEx lead-eQTL m6A
table. In an existing R session, source `hap_sele_access_plots.r` and
`parsing_functions/plotting_functions.r` again before rerunning those chunks.
The domain/CTCF figure is drawn by `plot_m6a_read_figure()` in
`plotting_functions.r`, which also holds the gene-model and Rao loaders and the track
functions; the Pol II clustering report uses it too. The step-5 statistical tables already use VCF genotypes:
neither `LCL_run_allele_specific_co_access.sh` nor upstream co-accessibility needs rerunning solely
for this change. The separate phased-molecule/clustering panels retain their
VCF phasing requirement for assigning alleles; that is a molecule-assignment
filter, not a read-count genotype call.
