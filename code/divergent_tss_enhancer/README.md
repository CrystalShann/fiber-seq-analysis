# Divergent and unidirectional TSSs

Calls TSSs from GM12878 GRO-cap data, compares their single-molecule chromatin patterns, and adds Puffin sequence predictions.

## Input paths

- GRO-cap manifest: `/project/spott/cshan/fiber-seq/code/divergent_tss_enhancer/inputs.tsv`
- Plus-strand GRO-cap: `/project/spott/cshan/annotations/LCL_public_data/GRO-cap/GRO_cap_ENCFF799JUK.bigWig`
- Minus-strand GRO-cap: `/project/spott/cshan/annotations/LCL_public_data/GRO-cap/ENCFF368RBW.bigWig`
- Chromosome sizes: `/project/spott/cshan/annotations/hg38.chrom.sizes`
- Sample metadata and BAM paths: `/project/spott/1_Shared_projects/LCL_Fiber_seq/Data/LCL_sample_metatable_merged_samples_31samples.csv` (`fire_dir` and `merged_bam_file` columns).
- m6A/nucleosome calls: `/project/spott/1_Shared_projects/LCL_Fiber_seq/FIRE/results/<sample>/extracted_results/{m6a,nuc}_by_chr/`
- PINTS installation: `/project/spott/cshan/tools/PINTS/`
- Puffin source/model resources: `/project/spott/cshan/envs/puffin/puffin_src/`

## Scripts

- `get_divergent_tss_pints.py`: checks GRO-cap inputs and converts PINTS divergent calls into region and TSS tables.
- `run_pints.sh`: runs PINTS and exports those tables in a Slurm job.
- `cluster_divergent_unidirectional_tss.R`: samples 5,000 read-window observations from each class and clusters them together. It uses oriented 1-kb windows, 25-bp m6A features, Manhattan distance, and consensus Leiden (`k=15`, resolution `0.5`, 100 seeds).
- `divergent_unidirectional_nuc_pos.R`: extracts nucleosome footprints for the saved clustered reads and plots occupancy.
- `divergent_unidirectional_autocorrelation.R`: calculates nucleosome-occupancy ACF upstream and downstream of the window center and summarizes repeat peaks.
- `plot_tss_anchor_profiles.R`: redraws m6A/nucleosome profiles relative to the actual TSSs using existing clusters.
- `puffin_read_pilot.py`: scores a small selection of actual BAM read sequences with Puffin.
- `run_puffin_read_pilot.sh`: submits the optional pilot to Slurm.
- `puffin_all_clustered_reads.py`: scores the existing 10,000 clustered observations and summarizes motif effects without changing assignments.
- `run_puffin_all_clustered_reads.sh`: submits scoring of all clustered reads.
- `puffin_effect_profiles.py`: calculates position-specific Puffin effects in array tasks and combines their summaries.
- `run_puffin_effect_profiles.sh`: submits an effect-profile task or the combine step.
- `plot_puffin_effect_profiles.R`: plots saved Puffin effect tracks alongside observed GRO-cap signal.

## Run steps

Run from `/project/spott/cshan/fiber-seq`. Use the existing project R environment on a compute node for the R scripts. Finish each upstream stage before starting its dependents.

1. Create `LCL_project/divergent_tss_enhancer/GM12878_GROcap_PINTS_outputs/`, then submit `sbatch code/divergent_tss_enhancer/run_pints.sh`.
2. After PINTS finishes, run `Rscript code/divergent_tss_enhancer/cluster_divergent_unidirectional_tss.R`.
3. Run `Rscript code/divergent_tss_enhancer/divergent_unidirectional_nuc_pos.R` and `Rscript code/divergent_tss_enhancer/divergent_unidirectional_autocorrelation.R`. Then run `Rscript code/divergent_tss_enhancer/plot_tss_anchor_profiles.R`.
4. For sequence predictions, create `LCL_project/divergent_tss_enhancer/puffin_all_clustered_reads/`, then submit `sbatch code/divergent_tss_enhancer/run_puffin_all_clustered_reads.sh`. The separate pilot is optional and needs its `puffin_read_pilot/` log directory created before submission.
5. After scoring finishes, calculate and combine effect profiles:

```bash
mkdir -p /scratch/midway3/cshan/puffin_effect_profile_logs
profile_job=$(sbatch --parsable --array=0-15 code/divergent_tss_enhancer/run_puffin_effect_profiles.sh --tasks 16)
sbatch --dependency=afterok:"$profile_job" \
  --output=/project/spott/cshan/fiber-seq/LCL_project/divergent_tss_enhancer/puffin_all_clustered_reads/effect_profiles_job.log \
  code/divergent_tss_enhancer/run_puffin_effect_profiles.sh --tasks 16 --combine
```

6. After the combine job finishes, run `Rscript code/divergent_tss_enhancer/plot_puffin_effect_profiles.R`. This plotting script needs the project's R/rtracklayer environment with the newer libcurl described at the top of the script.

## Output paths

Root: `/project/spott/cshan/fiber-seq/LCL_project/divergent_tss_enhancer/`

- `GM12878_GROcap_PINTS_outputs/`: native PINTS peaks, `divergent_regions.tsv`, exported BEDs, summary, and Slurm logs.
- `clustering_results/tables/`: `clustering.rds`, `read_assignments.tsv`, and `cluster_composition.tsv`; figures are in `clustering_results/plots/`.
- `nucleosome_positioning/tables/`: footprints, occupancy profiles, and actual-TSS profiles; figures are in `nucleosome_positioning/plots/`.
- `autocorrelation/tables/`: molecule ACF arrays, cluster curves, and peak tables; `autocorrelation/plots/` contains ACF-curve and repeat-peak PDFs.
- `puffin_read_pilot/`: optional pilot sequences, scores, profiles, summaries, and log.
- `puffin_all_clustered_reads/read_sequences.fasta.gz`: scored read sequences.
- `puffin_all_clustered_reads/table/`: scoring status, TSS scores, predicted profiles, motif summaries, and `puffin_effect_profiles.tsv.gz`.
- `puffin_all_clustered_reads/plots/`: per-cluster and divergent-versus-unidirectional effect-track PDFs.
- Temporary array parts: `/scratch/midway3/cshan/puffin_effect_profile_parts/`; array logs: `/scratch/midway3/cshan/puffin_effect_profile_logs/`.

## Divergent versus matched random TSS pairs

`run_random_pair_comparison.sh` runs a separate comparison against real nearby
pairs of PINTS unidirectional TSSs. It preserves the earlier clustering outputs.
The controls are sampled without an orientation restriction and matched to
high-confidence divergent loci by chromosome, separation (within 30 bp or 20%,
whichever is larger), and 1-kb GC content (within 0.05). All selected windows are
disjoint; controls cannot intersect a high-confidence divergent window. The
seed is 20261208. This yields 189 matched comparisons (378 loci), mostly with
tandem unidirectional controls, and therefore describes a matched subset rather
than all divergent loci.

The analysis prioritizes same-side nucleosome dyad spacing and the central
nucleosome-depleted gap. It also measures footprint width, occupancy, m6A and
nucleosome ACF, and 10–30 bp FiberHMM footprints. The R stage directly reuses
`autocorrelations()`, `repeat_peak()`, and `read_position_summary()` from the
existing autocorrelation and nucleosome-positioning code. Nucleosome width
retains original boundaries; the central gap is conditional on an unoccupied
midpoint with observed nucleosomes on both sides. ACF peaks remain conditional
on a positive local peak at 140–250 bp.
Pair windows retain genomic orientation; left/right ACF refers to genomic
flanks, not equivalent transcriptional upstream/downstream sides for tandem
controls. Whole-window ACF and length summaries do not depend on orientation.

Up to 10 fully spanning reads are sampled per donor/locus from the 31-sample
LCL cohort, retaining zero-call reads. Missing HMM/m6A records remain missing.
Scalar comparisons average reads within donors, then shared donors within
matched loci, with loci as statistical units. Confidence intervals resample
matched locus pairs, and paired sign swaps test differences. BH correction is
applied within the reported families of tests. One locus has only 16 spanning
reads, so its matched comparison is excluded from coverage-dependent tests.

The JASPAR2026 panel includes EBF1, PAX5, SPI1, IRF4, BATF, NFKB1, RELA,
RBPJ, POU2F2, RUNX3, CTCF and YY1. FIMO uses a pooled GC background, both
strands, and P ≤ 1e-4, with P ≤ 1e-5 count sensitivity results. Predictions use
hg38 reference sequence. Overlap tables distinguish ≥50% of motif length,
≥50% of footprint length, and reciprocal ≥50%. A 100-shift within-locus null
checks whether overlap exceeds that expected from the observed counts and
lengths. Short footprints and motif matches are candidate binding evidence;
they do not identify a bound protein.

Run from the repository root on the project compute environment:

```bash
bash code/divergent_tss_enhancer/run_random_pair_comparison.sh test
sbatch code/divergent_tss_enhancer/run_random_pair_comparison.sh all
```

Individual stages are `prepare`, `motifs`, `extract`, `chromatin`, `overlap`, and
`report`. Stages overwrite their own files; run dependents after their inputs
finish. The scripts are `compare_random_pairs.py`, `compare_random_pairs.R`,
and `compare_random_pairs_report.py`. Results, the self-contained `report.html`,
PDF/PNG figures, per-read/sample/locus tables, matching diagnostics, motif hits,
statistical tests and provenance are under
`LCL_project/divergent_tss_enhancer/random_pair_comparison/`.

The comparison is observational: GRO-cap comes from GM12878 while Fiber-seq
comes from 31 LCL samples. Controls are not matched for transcription strength,
promoter/enhancer class or accessibility. The report records these limitations
and distinguishes conditional gap/ACF measurements from their prevalence.
