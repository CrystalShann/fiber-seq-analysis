#!/usr/bin/env Rscript
# Downstream analyses of the saved canonical-promoter entropy cohort.
# Usage: run_genomewide_analysis.sh <stage|all> [options]
# Stages: sequence, accessibility, footprints, expression, chromhmm, qtl, histone.
# Scientific summaries live here; Python helpers handle Puffin and indexed I/O.
# Figures remain in all_protein_coding_TSS_entropy.rmd. Sourcing defines functions
# without running analyses. The original clustering workflow is separate.
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)

PROJECT <- "/project/spott/cshan/fiber-seq"
ROOT <- file.path(PROJECT, "LCL_project/entropy/molecule_cluster_entropy/gencode_v46_autosomal_tss_1kb")
RUN <- file.path(ROOT, "consensus_k15_n0.5")
SOURCE_TABLES <- file.path(RUN, "source_tables")
PUBLIC <- file.path(dirname(PROJECT), "annotations/LCL_public_data")
CODE <- file.path(PROJECT, "code/entropy/genomewide_canonical")
SCRIPT <- file.path(CODE, "analyze_genomewide_entropy.R")
STAGES <- c("sequence", "accessibility", "footprints", "expression", "chromhmm", "qtl", "histone")
DEFAULT_OUTPUTS <- c(sequence = file.path(RUN, "sequence_motifs"),
  accessibility = file.path(RUN, "accessibility/tables"),
  footprints = file.path(RUN, "footprints/tables"),
  expression = file.path(RUN, "expression/tables"), chromhmm = file.path(RUN, "chromhmm_r"),
  qtl = file.path(RUN, "tables"), histone = file.path(RUN, "histone_chip"))
PYTHON <- "/project/spott/cshan/envs/Jupyter-notebook/bin/python3"
PUFFIN_PYTHON <- "/project/spott/cshan/envs/puffin/bin/python"
GROUPS <- c("low", "middle", "high")
FOOTPRINT_BINS <- c("10-<30 bp", "30-<60 bp", "60-80 bp")
FOOTPRINT_SAMPLES <- "/project/spott/1_Shared_projects/LCL_Fiber_seq/Data/LCL_sample_metatable_merged_samples_31samples.csv"

###########
# Parse the command-line options
##########
# 1. Start from the default options and input paths; with no arguments, return help
# 2. Read the stage name(s): one stage, a comma-separated list, or "all"
# 3. Read each --option; on/off flags take no value, numeric options must be whole numbers
# 4. Stop on invalid combinations (e.g. --output or --input with more than one stage)
parse_analysis_args <- function(argv = commandArgs(trailingOnly = TRUE)) {
  args <- list(stages = character(), output = NULL, workers = 1L, help = FALSE,
    check = FALSE, reuse_features = FALSE, input = NULL, sequence_only = FALSE,
    chromhmm = file.path(PUBLIC, "roadmap_E116_chromHMM/hg38lift/E116_18_core_K27ac_hg38lift_mnemonics.bed.gz"),
    dnase_peaks = file.path(PUBLIC, "DNase_ENCFF073ORT.bed"),
    dnase_bigwig = file.path(PUBLIC, "DNase.ENCFF743ULW.bigWig"),
    chip = file.path(PUBLIC, "histone_chip"),
    encode_metadata = file.path(DEFAULT_OUTPUTS[["histone"]], "encode_file_metadata.json"),
    bootstrap_replicates = 0L, block_bp = 1000000L, seed = 20261204L, validate_only = FALSE)
  if (!length(argv)) { args$help <- TRUE; return(args) }
  if (!startsWith(argv[1L], "--")) {
    args$stages <- if (argv[1L] == "all") STAGES else strsplit(argv[1L], ",", fixed = TRUE)[[1L]]
    argv <- argv[-1L]
  }
  boolean <- c("help", "check", "reuse_features", "sequence_only", "validate_only")
  numeric <- c("workers", "bootstrap_replicates", "block_bp", "seed")
  i <- 1L
  while (i <= length(argv)) {
    flag <- argv[i]
    option <- gsub("-", "_", sub("^--", "", flag), fixed = TRUE)
    if (!startsWith(flag, "--") || !option %in% setdiff(names(args), "stages")) stop("Unknown option: ", flag)
    if (option %in% boolean) args[[option]] <- TRUE else {
      i <- i + 1L
      if (i > length(argv) || startsWith(argv[i], "--")) stop("Missing value for ", flag)
      value <- argv[i]
      if (option %in% numeric) {
        if (!grepl("^[0-9]+$", value)) stop("Expected a nonnegative integer for ", flag)
        value <- suppressWarnings(as.integer(value))
        if (is.na(value)) stop("Integer outside R's supported range: ", flag)
      }
      args[[option]] <- value
    }
    i <- i + 1L
  }
  if (args$help) return(args)
  if (!length(args$stages) || any(!args$stages %in% STAGES) || anyDuplicated(args$stages))
    stop("Choose unique stages from: ", paste(STAGES, collapse = ", "), ", or all")
  if ((!is.null(args$output) || !is.null(args$input)) && length(args$stages) != 1L)
    stop("--output and --input require a single stage")
  if (!is.null(args$input) && !args$reuse_features) stop("--input requires --reuse-features")
  if (args$reuse_features && any(!args$stages %in% c("sequence", "accessibility", "footprints", "histone")))
    stop("--reuse-features supports only sequence, accessibility, footprints and histone")
  if (args$sequence_only && !identical(args$stages, "sequence")) stop("--sequence-only requires the sequence stage")
  if (args$validate_only && !identical(args$stages, "chromhmm")) stop("--validate-only requires the chromhmm stage")
  if (args$bootstrap_replicates > 0L && !identical(args$stages, "chromhmm"))
    stop("Optional bootstrap requires the chromhmm stage explicitly")
  if (args$workers < 1L || args$block_bp < 1001L ||
      (args$bootstrap_replicates > 0L && args$bootstrap_replicates < 99L))
    stop("Require workers >=1, block bp >=1001 and bootstrap replicates =0 or >=99")
  args
}

###########
# Print the help message
##########
# 1. Print the usage, stage names and every option; reads no data and writes no files
analysis_help <- function() {
  cat("Usage: bash code/entropy/genomewide_canonical/run_genomewide_analysis.sh <stage|all> [options]\n",
    "Stages: sequence, accessibility, footprints, expression, chromhmm, qtl, histone\n",
    "Use comma-separated stages to run a subset sequentially.\n",
    "  --workers N          Extraction/bootstrap workers (launcher uses allocated CPUs)\n",
    "  --output DIRECTORY   Override output for one stage; existing filenames are preserved\n",
    "  --check              Check required inputs/tools and print outputs; write nothing\n",
    "  --reuse-features     Rebuild sequence/accessibility/footprints/histone summaries from saved features\n",
    "  --input PATH         Saved feature directory, or accessibility/footprints TSV, with --reuse-features\n",
    "  --sequence-only      Sequence counts without Puffin scoring (sequence stage)\n",
    "  --dnase-peaks PATH --dnase-bigwig PATH     Accessibility input overrides\n",
    "  --chip DIRECTORY --encode-metadata PATH  Histone input overrides\n",
    "  --chromhmm PATH      Roadmap segmentation override\n",
    "  --validate-only      Full ChromHMM annotation validation without writing outputs\n",
    "  --bootstrap-replicates N  Default 0; optional chromhmm-only N >=99\n",
    "  --block-bp N --seed N    Optional bootstrap settings (1000000, 20261204)\n",
    "No stage is executed when this file is sourced or called without a stage.\n", sep = "")
}

###########
# Read and check the saved entropy cohort
##########
# 1. Read tables/gene_molecule_cluster_entropy.tsv
# 2. Check 19,130 unique autosomal protein-coding genes, k = 15, resolution = 0.5
# 3. Check every window is TSS -500..+500 (1,001 bp)
read_entropy_cohort <- function() {
  x <- fread(file.path(RUN, "tables/gene_molecule_cluster_entropy.tsv"), na.strings = "NA")
  stopifnot(nrow(x) == 19130L, !anyDuplicated(x$gene_id), all(x$gene_type == "protein_coding"),
    all(x$chrom %in% paste0("chr", 1:22)), all(x$k == 15L), all(x$resolution == .5),
    all(x$window_bp == 1001L), all(x$start1 == x$tss1 - 500L), all(x$end1 == x$tss1 + 500L))
  x
}

###########
# Assign low/middle/high entropy groups
##########
# 1. Cutoffs = 25th and 75th percentiles of raw entropy over all valid genes
# 2. Low <= 25th, high >= 75th, middle in between; genes without valid entropy are "excluded"
assign_entropy_groups <- function(cohort) {
  frame <- copy(cohort)
  cuts <- quantile(frame[status == "valid", shannon_entropy_bits], c(.25, .75), names = FALSE, type = 7)
  frame[, entropy_group := fcase(status != "valid", "excluded",
    shannon_entropy_bits <= cuts[1L], "low", shannon_entropy_bits >= cuts[2L], "high", default = "middle")]
  frame
}

###########
# Write a TSV atomically
##########
# 1. Write to a temporary file next to the target, NA as "NA"
# 2. Rename it over the target, so a failed run never leaves a partial table
write_analysis_table <- function(table, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  temporary <- tempfile(pattern = paste0(basename(path), "."), tmpdir = dirname(path))
  on.exit(unlink(temporary))
  fwrite(table, temporary, sep = "\t", na = "NA")
  if (!file.rename(temporary, path)) stop("Cannot replace ", path)
}

###########
# Run an external extraction tool
##########
# 1. Quote every argument and run the program (e.g. one of the Python helpers)
# 2. Stop with an error if the program fails
run_extractor <- function(executable, arguments) {
  status <- system2(executable, vapply(as.character(arguments), shQuote, character(1)))
  if (!identical(status, 0L)) stop("Extraction failed with status ", status, ": ", executable)
  invisible(status)
}

###########
# Check a reused feature table matches the cohort
##########
# 1. Check the table has the same 19,130 genes as the saved cohort
# 2. Check chrom, TSS, strand, status, entropy and read counts are identical
validate_feature_cohort <- function(frame) {
  cohort <- read_entropy_cohort()
  stopifnot(nrow(frame) == nrow(cohort), !anyDuplicated(frame$gene_id), setequal(frame$gene_id, cohort$gene_id))
  ordered <- frame[match(cohort$gene_id, frame$gene_id)]
  for (field in c("chrom", "tss1", "strand", "status", "shannon_entropy_bits", "n_assigned_reads"))
    stopifnot(isTRUE(all.equal(ordered[[field]], cohort[[field]], tolerance = 1e-12, check.attributes = FALSE)))
  invisible(TRUE)
}

###########
# Check inputs and tools for each stage
##########
# 1. Read the cohort once to confirm it is intact
# 2. For each requested stage, list the input files, tools and R packages it needs
# 3. Stop if any are missing; otherwise print the stage's output folder (nothing is written)
check_analysis_inputs <- function(args) {
  read_entropy_cohort()
  for (stage in args$stages) {
    output <- if (is.null(args$output)) DEFAULT_OUTPUTS[[stage]] else args$output
    input <- if (is.null(args$input)) output else args$input
    files <- character()
    packages <- "data.table"
    if (stage == "sequence") {
      files <- if (args$reuse_features) c(file.path(input, "tables/sequence_features.tsv"),
        if (!args$sequence_only) file.path(input, "tables/puffin_motif_scores.tsv")) else
        c(PUFFIN_PYTHON, file.path(CODE, "score_sequence_motifs.py"),
          file.path(dirname(PROJECT), "annotations/hg38.fa"),
          file.path(dirname(PROJECT), "envs/puffin/puffin_src/resources/puffin.pth"))
    } else if (stage == "accessibility") {
      files <- if (args$reuse_features) {
        if (is.null(args$input)) file.path(output, "gene_entropy_accessibility.tsv") else args$input
      } else c(PYTHON, file.path(CODE, "extract_accessibility_features.py"),
        args$dnase_peaks, args$dnase_bigwig, file.path(SOURCE_TABLES, "samples.tsv"))
    } else if (stage == "footprints") {
      files <- if (args$reuse_features) {
        if (is.null(args$input)) file.path(output, "gene_footprint_counts.tsv") else args$input
      } else {
        samples <- fread(FOOTPRINT_SAMPLES, select = "sample_name")$sample_name
        pairs <- CJ(sample = samples, chrom = paste0("chr", 1:22))
        c(PYTHON, file.path(CODE, "extract_footprint_features.py"), FOOTPRINT_SAMPLES,
          file.path(SOURCE_TABLES, "samples.tsv"),
          file.path("/project/spott/1_Shared_projects/LCL_Fiber_seq/FiberHMM/merged",
            pairs$sample, "joint_trained_results", paste0(pairs$sample, "_", pairs$chrom, "_fp.bed.gz")))
      }
    } else if (stage == "expression") {
      files <- c(file.path(PUBLIC, "Einarsson_2022_eLife_80943/supplementary_file_2.tsv"),
        file.path(PUBLIC, "gene_quan_ENCSR820PHH", paste0(c("ENCFF873VWU", "ENCFF345SHY"), ".gene_quan.tsv")))
    } else if (stage == "chromhmm") {
      files <- c(args$chromhmm, file.path(PUBLIC, "roadmap_E116_chromHMM/model/labelmap_18_core_K27ac.tab"),
        file.path(RUN, "tables/entropy_quartile_genes.tsv"))
      packages <- c(packages, "R.utils", "jsonlite", "digest")
    } else if (stage == "qtl") {
      files <- c(file.path(SOURCE_TABLES, "genes.tsv"), file.path(PUBLIC, "QTL"),
        "/project/spott/cshan/tools/liftOver", "/project/spott/cshan/envs/bedtools/bin/bcftools",
        "/project/spott/reference/YRI_genotypes/human.YRI.hg38.all.AF.gencode.filtered.vcf.gz")
      packages <- c(packages, "readxl")
    } else if (stage == "histone") {
      files <- if (args$reuse_features) file.path(input, c("genes.tsv", "signal_coverage.tsv", "tss_histone_matrix.gz")) else
        c(PYTHON, file.path(CODE, "extract_histone_profiles.py"), args$encode_metadata,
          file.path(args$chip, "files.tsv"), "/project/spott/cshan/envs/deeptools/bin/computeMatrix")
      packages <- c(packages, "R.utils", "jsonlite", "digest")
    }
    missing <- files[!file.exists(files)]
    if (length(missing)) stop(stage, ": missing inputs/tools: ", paste(missing, collapse = ", "))
    for (package in packages) if (!requireNamespace(package, quietly = TRUE)) stop("Missing R package: ", package)
    cat(sprintf("%s: inputs present; output %s\n", stage, output))
  }
  invisible(TRUE)
}

# ---- Sequence and Puffin summaries -----------------------------------------

###########
# Count categories per entropy group
##########
# 1. For each entropy group (low/middle/high), count genes in each category, keeping zero counts
# 2. Add the group total and the percent of the group in each category
sequence_category_counts <- function(frame, column, categories) {
  out <- data.table(category = categories)
  setnames(out, "category", column)
  for (group in GROUPS) {
    values <- frame[entropy_group == group][[column]]
    counts <- as.integer(table(factor(values, levels = categories)))
    stopifnot(sum(counts) == length(values))
    out[, (paste0(group, c("_count", "_total", "_percent"))) :=
      list(counts, length(values), if (length(values)) 100 * counts / length(values) else rep(NA_real_, length(counts)))]
  }
  out
}

###########
# Count sequence-feature quartiles per entropy group
##########
# 1. For each feature (GC, CpG density and o/e, longest A/T run, CG trinucleotides), keep genes with a finite value
# 2. Split genes into quartiles Q1-Q4 of that feature (a value equal to a cutoff goes to the lower bin)
# 3. Count genes in each quartile per entropy group and record the cutoffs
sequence_feature_counts <- function(frame) {
  features <- c("gc_fraction", "core_gc_fraction", "cpg_per_kb", "cpg_oe", "max_at_homopolymer",
    "acg_per_kb", "ccg_per_kb", "gcg_per_kb", "tcg_per_kb")
  rbindlist(lapply(features, function(feature) {
    selected <- copy(frame[is.finite(frame[[feature]])])
    cuts <- quantile(selected[[feature]], c(.25, .5, .75), names = FALSE, type = 7)
    values <- selected[[feature]]
    selected[, feature_bin := fcase(values <= cuts[1L], "Q1", values <= cuts[2L], "Q2",
      values <= cuts[3L], "Q3", default = "Q4")]
    out <- sequence_category_counts(selected, "feature_bin", paste0("Q", 1:4))
    out[, `:=`(feature = feature, feature_q25 = cuts[1L], feature_q50 = cuts[2L], feature_q75 = cuts[3L])]
    setcolorder(out, c("feature", setdiff(names(out), "feature")))
    out
  }))
}

###########
# Sequence and Puffin stage
##########
# 1. Unless --reuse-features, run score_sequence_motifs.py (sequence features + Puffin scores)
# 2. Join the sequence features to the cohort and assign entropy groups
# 3. Join the Puffin motif scores (skipped with --sequence-only)
# 4. Count-eligible genes: valid entropy, no unknown bases and complete Puffin input
# 5. Write the gene table, feature-quartile counts and dominant-motif counts
run_sequence_analysis <- function(args) {
  input <- if (is.null(args$input)) args$output else args$input
  if (!args$reuse_features) run_extractor(PUFFIN_PYTHON, c("-u", file.path(CODE, "score_sequence_motifs.py"),
    if (args$sequence_only) "prepare" else "score", "--output", args$output, "--workers", args$workers))
  cohort <- read_entropy_cohort()
  features <- fread(file.path(input, "tables/sequence_features.tsv"))
  stopifnot(!anyDuplicated(features$gene_id), setequal(features$gene_id, cohort$gene_id))
  frame <- merge(cohort, features, by = c("gene_id", "gene_name", "chrom", "tss1", "strand"), sort = FALSE)
  stopifnot(nrow(frame) == nrow(cohort))
  frame <- assign_entropy_groups(frame)
  if (!args$sequence_only) {
    scores <- fread(file.path(input, "tables/puffin_motif_scores.tsv"))
    stopifnot(!anyDuplicated(scores$gene_id),
      setequal(scores$gene_id, features[as.logical(puffin_input_complete), gene_id]))
    frame <- merge(frame, scores, by = c("gene_id", "puffin_sequence_sha256"), all.x = TRUE, sort = FALSE)
    stopifnot(all(frame[as.logical(puffin_input_complete), puffin_tss0 == tss1 - 1L]))
  }
  frame <- frame[match(cohort$gene_id, frame$gene_id)]
  frame[, count_eligible := status == "valid" & unknown_bases == 0L]
  if (!args$sequence_only) frame[, count_eligible := count_eligible &
    as.logical(puffin_input_complete) & puffin_unknown_bases == 0L]
  columns <- c(names(cohort), setdiff(names(features), names(cohort)), "entropy_group",
    if (!args$sequence_only) setdiff(names(scores), union(names(cohort), names(features))), "count_eligible")
  setcolorder(frame, columns)
  prefix <- if (args$sequence_only) "sequence_only_" else ""
  tables <- file.path(args$output, "tables")
  write_analysis_table(frame, file.path(tables, paste0(prefix, "gene_entropy_sequence_motifs.tsv")))
  eligible <- frame[count_eligible == TRUE]
  write_analysis_table(sequence_feature_counts(eligible), file.path(tables, paste0(prefix, "sequence_feature_counts.tsv")))
  if (!args$sequence_only) {
    families <- c("TATA", "YY1", "SP1", "ETS", "NFY", "CREB", "NRF1", "ZNF143")
    write_analysis_table(sequence_category_counts(eligible, "group_excl_U1", families),
      file.path(tables, "dominant_motif_counts.tsv"))
    write_analysis_table(sequence_category_counts(eligible, "dominant_motif_excl_U1", sort(unique(eligible$dominant_motif_excl_U1))),
      file.path(tables, "dominant_motif_orientation_counts.tsv"))
  }
  cat(sprintf("Sequence: %d genes; %d count-eligible; saved %s\n", nrow(frame), nrow(eligible), tables))
  invisible(frame)
}

# ---- DNase and FIRE accessibility summaries --------------------------------

###########
# One correlation coefficient with a status
##########
# 1. Status says whether a correlation can be calculated:
#    "insufficient_genes": fewer than 2 genes, too few to correlate
#    "constant_input": every gene has the same accessibility value (or the same entropy),
#                      so there is no variation and the correlation is undefined
#    "ok": enough genes with varying values, so the correlation is calculated
# 2. If ok, return the Spearman or Pearson correlation (Pearson also for point-biserial); otherwise NA
accessibility_coefficient <- function(x, y, method) {
  status <- if (length(x) < 2L) "insufficient_genes" else if (uniqueN(x) < 2L || uniqueN(y) < 2L)
    "constant_input" else "ok"
  list(coefficient = if (status == "ok") cor(x, y,
    method = if (method == "spearman") "spearman" else "pearson") else NA_real_, association_status = status)
}

###########
# Genes usable for one accessibility metric
##########
# 1. Keep valid-entropy genes whose metric value is finite; missing values are dropped, not set to 0
accessibility_finite_genes <- function(frame, metric) {
  frame[status == "valid" & is.finite(shannon_entropy_bits) & is.finite(frame[[metric]])]
}

###########
# Median and quartiles
##########
# 1. Return the median, 25th and 75th percentiles; NA for an empty group
accessibility_quantiles <- function(values) {
  q <- if (length(values)) quantile(values, c(.5, .25, .75), names = FALSE, type = 7) else rep(NA_real_, 3L)
  as.list(setNames(q, c("median_value", "q25_value", "q75_value")))
}

###########
# Correlate accessibility with entropy
##########
# 1. Six correlations: DNase signal (Spearman, Pearson, Pearson on log10(signal + 1)),
#    FIRE fraction (Spearman, Pearson) and DNase peak presence (point-biserial)
# 2. Each uses the genes with valid entropy and a finite value
# 3. Record the gene count, zero-value count and the coefficient with its status
accessibility_associations <- function(frame) {
  specs <- data.table(metric = c(rep("mean_dnase_signal", 3L), rep("mean_fire_fraction", 2L), "dnase_peak_present"),
    transform = c("none", "none", "log10(value + 1)", rep("none", 3L)),
    method = c("spearman", "pearson", "pearson", "spearman", "pearson", "point_biserial"))
  rbindlist(lapply(seq_len(nrow(specs)), function(i) {
    selected <- accessibility_finite_genes(frame, specs$metric[i])
    x <- selected[[specs$metric[i]]]
    if (specs$transform[i] != "none") x <- log10(x + 1)
    as.data.table(c(as.list(specs[i]), list(outcome = "shannon_entropy_bits", n_genes = nrow(selected),
      n_zero_values = sum(selected[[specs$metric[i]]] == 0)),
      accessibility_coefficient(x, selected$shannon_entropy_bits, specs$method[i])))
  }))
}

###########
# Summarize accessibility by entropy group
##########
# 1. For DNase peak presence, DNase signal and FIRE fraction, split genes by entropy group
# 2. Peak presence: number and percent of genes with a peak
# 3. DNase signal and FIRE fraction: median and quartiles
# 4. Record how many genes in each group had a missing value
accessibility_group_summaries <- function(frame) {
  rows <- list()
  for (metric in c("dnase_peak_present", "mean_dnase_signal", "mean_fire_fraction")) {
    selected <- accessibility_finite_genes(frame, metric)
    for (group in GROUPS) {
      values <- selected[entropy_group == group][[metric]]
      row <- as.data.table(c(list(metric = metric, entropy_group = group, n_genes = length(values),
        n_missing = frame[status == "valid" & entropy_group == group, .N] - length(values),
        peak_positive_count = NA_real_, peak_positive_percent = NA_real_), accessibility_quantiles(numeric())))
      if (metric == "dnase_peak_present") row[, `:=`(peak_positive_count = sum(values),
        peak_positive_percent = if (length(values)) 100 * mean(values) else NA_real_)]
      else row[, c("median_value", "q25_value", "q75_value") := accessibility_quantiles(values)]
      rows[[length(rows) + 1L]] <- row
    }
  }
  rbindlist(rows)
}

###########
# Accessibility stage
##########
# 1. Unless --reuse-features, run extract_accessibility_features.py for per-gene DNase peaks, DNase signal and FIRE fraction
# 2. Check the table matches the cohort and assign entropy groups
# 3. Check FIRE used the same fibers as clustering and every fraction is between 0 and 1
# 4. Correlations, entropy-group summaries, and entropy of genes with vs without a DNase peak
# 5. Write the four tables
run_accessibility_analysis <- function(args) {
  if (!args$reuse_features) {
    temporary <- tempfile(pattern = "accessibility-features-", fileext = ".tsv")
    on.exit(unlink(temporary))
    run_extractor(PYTHON, c("-u", file.path(CODE, "extract_accessibility_features.py"),
      "--workers", args$workers, "--output", temporary,
      "--dnase-peaks", args$dnase_peaks, "--dnase-bigwig", args$dnase_bigwig))
    input <- temporary
  } else input <- if (is.null(args$input)) file.path(args$output, "gene_entropy_accessibility.tsv") else args$input
  frame <- fread(input, na.strings = "NA")
  validate_feature_cohort(frame)
  frame <- assign_entropy_groups(frame)
  leading_columns <- c(names(read_entropy_cohort()), "entropy_group")
  setcolorder(frame, c(leading_columns, setdiff(names(frame), leading_columns)))
  selected <- frame[status == "valid"]
  stopifnot(all(selected$fire_n_fibers == selected$n_assigned_reads),
    all(is.finite(selected$mean_fire_fraction)), all(selected$mean_fire_fraction >= 0 & selected$mean_fire_fraction <= 1))
  correlations <- accessibility_associations(frame)
  grouped <- accessibility_group_summaries(frame)
  selected <- accessibility_finite_genes(frame, "dnase_peak_present")
  peak_groups <- rbindlist(lapply(0:1, function(presence) {
    values <- selected[dnase_peak_present == presence, shannon_entropy_bits]
    as.data.table(c(list(dnase_peak_present = presence, n_genes = length(values), metric = "shannon_entropy_bits"),
      accessibility_quantiles(values)))
  }))
  for (metric_name in unique(grouped$metric)) stopifnot(
    sum(grouped[metric == metric_name, n_genes]) == nrow(accessibility_finite_genes(frame, metric_name)))
  stopifnot(sum(peak_groups$n_genes) == nrow(selected))
  results <- list(gene_entropy_accessibility.tsv = frame, accessibility_entropy_correlations.tsv = correlations,
    accessibility_by_entropy_group.tsv = grouped, entropy_by_dnase_peak.tsv = peak_groups)
  for (name in names(results)) write_analysis_table(results[[name]], file.path(args$output, name))
  print(correlations)
  invisible(results)
}

# ---- TF-footprint counts and entropy groups ---------------------------------

###########
# Check saved footprint counts before reusing them
##########
# 1. Require exactly three size-bin rows per target gene and the original entropy cohort
# 2. The denominator is the saved assigned fibers; matched + missing must equal it
# 3. Missing records and excluded-entropy genes have NA counts, never fabricated zeros
validate_footprint_features <- function(frame) {
  required <- c("gene_id", "footprint_size_bin", "n_assigned_fibers", "n_matched_fibers",
    "n_missing_fibers", "footprint_status", "total_footprints")
  stopifnot(all(required %in% names(frame)),
    setequal(unique(frame$footprint_size_bin), FOOTPRINT_BINS),
    !anyDuplicated(frame[, .(gene_id, footprint_size_bin)]))
  for (bin in FOOTPRINT_BINS) validate_feature_cohort(frame[footprint_size_bin == bin])
  selected <- frame[status == "valid"]
  stopifnot(all(selected$n_assigned_fibers == selected$n_assigned_reads),
    all(selected$n_assigned_fibers > 0), all(selected$n_matched_fibers >= 0),
    all(selected$n_missing_fibers >= 0),
    all(selected$n_assigned_fibers == selected$n_matched_fibers + selected$n_missing_fibers),
    all(selected$footprint_status == ifelse(selected$n_missing_fibers == 0, "complete", "missing_fiber_records")))
  complete <- selected[footprint_status == "complete"]
  stopifnot(all(is.finite(complete$total_footprints)), all(complete$total_footprints >= 0),
    all(complete$total_footprints == floor(complete$total_footprints)),
    all(is.na(frame[footprint_status != "complete", total_footprints])),
    all(frame[status != "valid", footprint_status] == "excluded_entropy"))
  invisible(TRUE)
}

###########
# Describe the relationship for each footprint size
##########
# 1. Use all complete, valid genes, including H = 0; each gene has equal weight
# 2. Spearman correlations use continuous entropy with raw counts and counts/fiber
# 3. Summarize counts/fiber within the existing low/middle/high entropy groups
# 4. Report means, medians and quartiles. No smoothing, p-values or tests.
footprint_entropy_relationship <- function(frame) {
  correlations <- grouped <- list()
  for (bin in FOOTPRINT_BINS) {
    selected <- frame[status == "valid" & footprint_status == "complete" & footprint_size_bin == bin]
    for (metric in c("total_footprints", "footprints_per_fiber")) {
      coefficient <- accessibility_coefficient(selected$shannon_entropy_bits, selected[[metric]], "spearman")
      correlations[[length(correlations) + 1L]] <- data.table(footprint_size_bin = bin,
        metric = metric, n_genes = nrow(selected), spearman_rho = coefficient$coefficient,
        association_status = coefficient$association_status)
    }
    for (group in GROUPS) {
      subset <- selected[entropy_group == group]
      values <- subset$footprints_per_fiber
      quartiles <- if (length(values)) quantile(values, c(.25, .75), names = FALSE) else c(NA_real_, NA_real_)
      grouped[[length(grouped) + 1L]] <- data.table(footprint_size_bin = bin,
        entropy_group = group, n_genes = nrow(subset), total_footprints = sum(subset$total_footprints),
        total_assigned_fibers = sum(subset$n_assigned_fibers),
        mean_footprints_per_fiber = if (length(values)) mean(values) else NA_real_,
        median_footprints_per_fiber = if (length(values)) median(values) else NA_real_,
        q25_footprints_per_fiber = quartiles[1L], q75_footprints_per_fiber = quartiles[2L],
        pooled_footprints_per_fiber = if (length(values))
          sum(subset$total_footprints) / sum(subset$n_assigned_fibers) else NA_real_,
        median_total_footprints = if (length(values)) median(subset$total_footprints) else NA_real_)
    }
  }
  list(correlations = rbindlist(correlations), grouped = rbindlist(grouped))
}

###########
# Footprint stage
##########
# 1. Extract FiberHMM BED10 counts on the assigned fibers, or read a saved count TSV
# 2. Divide each gene's count by its assigned fibers (including fibers with zero calls)
# 3. Assign low <= Q25, high >= Q75, middle otherwise, using all valid genes
#    once when calculating cutoffs, before excluding missing footprint records
# 4. Save correlations and entropy-group summaries; the Rmd draws boxplots
#    No smoothing, reclustering, or downsampling is performed.
run_footprint_analysis <- function(args) {
  if (!args$reuse_features) {
    input <- tempfile(pattern = "footprint-counts-", fileext = ".tsv")
    on.exit(unlink(input))
    run_extractor(PYTHON, c("-u", file.path(CODE, "extract_footprint_features.py"),
      "--workers", args$workers, "--output", input))
  } else input <- if (is.null(args$input)) file.path(args$output, "gene_footprint_counts.tsv") else args$input
  frame <- fread(input, na.strings = "NA")
  validate_footprint_features(frame)
  groups <- assign_entropy_groups(read_entropy_cohort())[, .(gene_id, entropy_group)]
  frame[, entropy_group := groups$entropy_group[match(gene_id, groups$gene_id)]]
  frame[, footprints_per_fiber := fifelse(footprint_status == "complete",
    total_footprints / n_assigned_fibers, NA_real_)]
  summaries <- footprint_entropy_relationship(frame)
  results <- list(gene_footprint_counts.tsv = frame,
    descriptive_correlations.tsv = summaries$correlations, entropy_group_summary.tsv = summaries$grouped)
  for (name in names(results)) write_analysis_table(results[[name]], file.path(args$output, name))
  print(unique(frame[, .(gene_id, footprint_status)])[, .N, by = footprint_status])
  print(summaries$correlations)
  invisible(results)
}

# ---- Expression and expression dispersion -----------------------------------

###########
# Expression stage
##########
# 1. Read the cohort and assign entropy groups
# 2. Add ENCODE GM12878 gene TPM and Einarsson 2022 promoter expression and dispersion
# 3. Correlate each expression/dispersion metric with entropy and summarize it by entropy group
# 4. Write the gene table, correlations and group summaries
run_expression_analysis <- function(args) {
  ELIFE <- file.path(PUBLIC, "Einarsson_2022_eLife_80943/supplementary_file_2.tsv")
  ENCODE <- file.path(PUBLIC, "gene_quan_ENCSR820PHH")
  OUTPUT <- args$output
  ###########
  # Drop the Ensembl version suffix
  ##########
  # 1. Remove a trailing ".<digits>" (ENSG00000123.4 -> ENSG00000123)
  stable_ids <- function(ids) sub("\\.[0-9]+$", "", ids)

  ###########
  # Read and check the saved entropy cohort
  ##########
  # 1. Read tables/gene_molecule_cluster_entropy.tsv
  # 2. Check 19,130 unique autosomal protein-coding genes, k = 15, resolution = 0.5
  # 3. Check every window is TSS -500..+500 (1,001 bp)
  read_cohort <- read_entropy_cohort

  ###########
  # Write a TSV atomically
  ##########
  # 1. Write to a temporary file next to the target, NA as "NA"
  # 2. Rename it over the target, so a failed run never leaves a partial table
  write_table <- write_analysis_table

  ###########
  # Add ENCODE GM12878 gene TPM
  ##########
  # 1. For each replicate (ENCFF873VWU, ENCFF345SHY), keep versioned ENSG gene rows
  # 2. Check unique stable IDs and finite, nonnegative TPM
  # 3. Join by stable gene ID as gene_id_<accession> and tpm_<accession>; unmatched genes get NA
  # 4. encode_mean_tpm = mean of both replicates, NA unless both are present
  add_encode <- function(cohort) {
    frame <- copy(cohort)
    columns <- character()
    for (accession in c("ENCFF873VWU", "ENCFF345SHY")) {
      expression <- fread(file.path(ENCODE, paste0(accession, ".gene_quan.tsv")), select = c("gene_id", "TPM"))
      expression <- expression[grepl("^ENSG[0-9]+\\.[0-9]+$", gene_id)]
      expression[, stable_gene_id := stable_ids(gene_id)]
      stopifnot(!anyDuplicated(expression$stable_gene_id), all(is.finite(expression$TPM)), all(expression$TPM >= 0))
      column <- paste0("tpm_", accession)
      columns <- c(columns, column)
      frame[expression, on = "stable_gene_id", c(paste0("gene_id_", accession), column) := .(i.gene_id, i.TPM)]
    }
    frame[, encode_mean_tpm := rowMeans(.SD), .SDcols = columns]
    frame
  }

  ###########
  # Add Einarsson 2022 promoter expression and dispersion
  ##########
  # 1. Read supplementary file 2; parse each promoter ID "chr:start-end;strand"
  # 2. Check log10_CV2 = log10(CV^2) and rename the columns with an elife_ prefix
  # 3. Candidates: promoters of the same gene and strand whose interval contains the canonical TSS
  # 4. Keep genes with exactly one candidate; label each gene matched, ambiguous (>1) or unmatched (0)
  # 5. Add elife_cv2 = CV^2
  add_elife <- function(cohort) {
    published <- fread(ELIFE)
    setnames(published, 1L, "published_promoter")
    stopifnot(!anyDuplicated(published$published_promoter))
    pattern <- "^(chr[^:]+):([0-9]+)-([0-9]+);([+-])$"
    stopifnot(all(grepl(pattern, published$published_promoter)))
    published[, `:=`(chrom = sub(pattern, "\\1", published_promoter),
      published_start1 = as.integer(sub(pattern, "\\2", published_promoter)),
      published_end1 = as.integer(sub(pattern, "\\3", published_promoter)),
      strand = sub(pattern, "\\4", published_promoter))]
    stopifnot(all(published$published_start1 <= published$published_end1))
    published[, stable_gene_id := stable_ids(geneID)]
    expected <- log10(published$CV^2)
    stopifnot(all(abs(published$log10_CV2 - expected) <= 1e-12 + 1e-12 * abs(expected)))
    setnames(published, c("geneID", "mean", "median", "CV", "log10_CV2", "adjusted_log10_CV2", "adjusted_quartile"),
      c("elife_gene_id", "elife_mean_tpm", "elife_median_tpm", "elife_cv", "elife_log10_cv2",
        "elife_published_adjusted_log10_cv2", "elife_adjusted_quartile"))
    keys <- c("stable_gene_id", "chrom", "strand")
    candidates <- merge(cohort[, c("gene_id", "tss1", keys), with = FALSE], published, by = keys, sort = FALSE)
    candidates <- candidates[published_start1 <= tss1 & published_end1 >= tss1]
    counts <- candidates[, .N, by = gene_id]
    selected <- candidates[gene_id %in% counts[N == 1L, gene_id]]
    added <- setdiff(names(published), keys)
    frame <- copy(cohort)
    frame[selected, on = "gene_id", (added) := mget(paste0("i.", added))]
    frame[, elife_candidate_count := 0L][counts, on = "gene_id", elife_candidate_count := i.N]
    frame[, elife_match := fcase(elife_candidate_count == 1L, "matched", elife_candidate_count > 1L, "ambiguous",
      default = "unmatched")]
    frame[, elife_cv2 := elife_cv^2]
    frame
  }

  ###########
  # Entropy correlations and group summaries
  ##########
  # 1. For each expression/dispersion metric, keep valid-entropy genes with a finite value
  # 2. Pearson r and Spearman rho with raw entropy; mean TPMs also on log10(value + 1)
  # 3. ENCODE TPM is also correlated within the Einarsson-matched genes
  # 4. Median and quartiles of each metric per entropy group (low/middle/high)
  correlations <- function(frame) {
    metrics <- data.table(
      dataset = c("ENCSR820PHH", rep("Einarsson_2022", 5L)),
      metric = c("encode_mean_tpm", "elife_mean_tpm", "elife_cv", "elife_cv2", "elife_log10_cv2",
        "elife_published_adjusted_log10_cv2"),
      description = c("Mean gene TPM across two GM12878 replicates", "Mean promoter CAGE TPM across 108 LCLs",
        "Published raw coefficient of variation", "Raw dispersion: CV squared",
        "Published log10(CV squared), without expression adjustment",
        "Published expression-adjusted log10(CV squared); not refitted"))
    records <- list()
    summaries <- list()
    for (i in seq_len(nrow(metrics))) {
      dataset <- metrics$dataset[i]
      metric <- metrics$metric[i]
      selected <- frame[status == "valid" & is.finite(frame[[metric]]) & is.finite(shannon_entropy_bits)]
      stopifnot(nrow(selected) > 2L, !anyDuplicated(selected$gene_id))
      transforms <- if (endsWith(metric, "mean_tpm")) c("none", "log10(value + 1)") else "none"
      subsets <- list(all_valid_matches = selected)
      if (dataset == "ENCSR820PHH") subsets$Einarsson_promoter_matched <- selected[elife_match == "matched"]
      for (subset_name in names(subsets)) {
        subset <- subsets[[subset_name]]
        for (transform in transforms) {
          values <- if (transform != "none") log10(subset[[metric]] + 1) else subset[[metric]]
          records[[length(records) + 1L]] <- data.table(dataset = dataset, metric = metric,
            description = metrics$description[i], subset = subset_name, transform = transform,
            n_genes = nrow(subset), n_zero_values = sum(subset[[metric]] == 0),
            pearson_r = cor(values, subset$shannon_entropy_bits),
            spearman_rho = cor(values, subset$shannon_entropy_bits, method = "spearman"))
        }
      }
      for (group in unique(selected$entropy_group)) {
        values <- selected[entropy_group == group][[metric]]
        summaries[[length(summaries) + 1L]] <- data.table(dataset = dataset, metric = metric,
          entropy_group = group, n_genes = length(values), median_value = median(values),
          q25_value = quantile(values, 0.25, names = FALSE), q75_value = quantile(values, 0.75, names = FALSE))
      }
    }
    list(results = rbindlist(records), summaries = rbindlist(summaries))
  }

  # Entropy groups: quartiles of all valid genes (low <= 25th percentile, high >= 75th)
  cohort <- read_cohort()
  cohort[, stable_gene_id := stable_ids(gene_id)]
  stopifnot(!anyDuplicated(cohort$stable_gene_id))
  cutoffs <- quantile(cohort[status == "valid", shannon_entropy_bits], c(0.25, 0.75), names = FALSE)
  cohort[, entropy_group := fcase(status != "valid", "excluded", shannon_entropy_bits <= cutoffs[1L], "low",
    shannon_entropy_bits >= cutoffs[2L], "high", default = "middle")]
  frame <- add_elife(add_encode(cohort))
  stopifnot(nrow(frame) == nrow(cohort), !anyDuplicated(frame$gene_id))
  tables <- correlations(frame)
  write_table(frame, file.path(OUTPUT, "gene_entropy_expression.tsv"))
  write_table(tables$results, file.path(OUTPUT, "expression_entropy_correlations.tsv"))
  write_table(tables$summaries, file.path(OUTPUT, "expression_by_entropy_group.tsv"))
  print(tables$results, nrows = Inf)
  cat("\nValid-entropy Einarsson promoter matches:\n")
  print(table(frame[status == "valid", elife_match]))
  cat("Valid-entropy genes without two-replicate ENCODE TPM:", frame[status == "valid" & is.na(encode_mean_tpm), .N], "\n\n")
  print(tables$summaries[entropy_group %in% c("low", "high")], nrows = Inf)
  cat(sprintf("\nSaved tables to %s. No new covariate adjustment, plots or HTML.\n", OUTPUT))
}

# ---- Roadmap E116 ChromHMM ---------------------------------------------------

###########
# ChromHMM stage
##########
# 1. Read the 18 state names, the cohort (with entropy groups) and the Roadmap E116 segmentation
# 2. For each window, count the bases in each state and record the state at the TSS
#    (--validate-only stops here without writing)
# 3. Spearman correlation between each state's window fraction and entropy
#    (an optional block bootstrap for CIs/p-values is off by default)
# 4. Summarize states by entropy group and entropy by TSS state
# 5. Write five tables and parameters.json; stop if an existing output used different inputs
run_chromhmm_analysis <- function(args) {
  SUMMARY <- file.path(RUN, "tables/gene_molecule_cluster_entropy.tsv")
  QUARTILES <- file.path(RUN, "tables/entropy_quartile_genes.tsv")
  LABELMAP <- file.path(PUBLIC, "roadmap_E116_chromHMM/model/labelmap_18_core_K27ac.tab")
  ###########
  # Read and check the saved entropy cohort
  ##########
  # 1. Read tables/gene_molecule_cluster_entropy.tsv
  # 2. Check 19,130 unique autosomal protein-coding genes, k = 15, resolution = 0.5
  # 3. Check every window is TSS -500..+500 (1,001 bp)
  read_cohort <- read_entropy_cohort

  ###########
  # Read the 18 ChromHMM state names
  ##########
  # 1. Read the Roadmap label map and check the states are numbered 1-18
  # 2. Return names such as "1_TssA"
  read_states <- function() {
    labels <- fread(LABELMAP, header = FALSE, col.names = c("id", "label"))
    numbers <- as.integer(sub("^E", "", labels$id))
    stopifnot(identical(numbers, 1:18))
    paste(numbers, labels$label, sep = "_")
  }

  ###########
  # Assign entropy groups and check them
  ##########
  # 1. Check valid genes: entropy finite and >= 0, > 20 reads, entropy <= log2(clusters), single-cluster genes = 0
  # 2. Low/middle/high by the 25th/75th percentiles of all valid genes
  # 3. Check the low/high genes match the saved entropy_quartile_genes.tsv
  # 4. Return the table and the two cutoffs
  entropy_groups <- function(cohort) {
    frame <- copy(cohort)
    valid <- frame$status == "valid"
    entropy <- frame$shannon_entropy_bits[valid]
    stopifnot(all(is.finite(entropy)), all(entropy >= 0),
      all(frame$n_assigned_reads[valid] > 20L),
      all(entropy <= log2(frame$n_clusters[valid]) + 1e-10))
    single <- valid & !is.na(frame$n_clusters) & frame$n_clusters == 1L
    stopifnot(all(frame$shannon_entropy_bits[single] == 0))
    cutoffs <- quantile(entropy, c(0.25, 0.75), names = FALSE, type = 7)
    frame[, entropy_group := fcase(!valid, "excluded",
      shannon_entropy_bits <= cutoffs[1L], "low",
      shannon_entropy_bits >= cutoffs[2L], "high", default = "middle")]
    saved <- fread(QUARTILES, select = c("gene_id", "entropy_group"))
    expected <- frame[entropy_group %in% c("low", "high"), .(gene_id, entropy_group)]
    stopifnot(!anyDuplicated(saved$gene_id), nrow(saved) == nrow(expected),
      nrow(fsetdiff(saved, expected)) == 0L, nrow(fsetdiff(expected, saved)) == 0L)
    cat(sprintf("Cohort: %d genes; %d valid; %d valid single-cluster genes; quartiles %.15g, %.15g\n",
      nrow(frame), sum(valid), sum(single), cutoffs[1L], cutoffs[2L]))
    list(frame = frame, cutoffs = list(low_max_bits = cutoffs[1L], high_min_bits = cutoffs[2L]))
  }

  ###########
  # Read the ChromHMM segmentation
  ##########
  # 1. Read the hg38-lifted BED (chrom, start, end, state) and check the states and coordinates
  # 2. Split it by chromosome, sorted by position
  # 3. Stop if a chromosome is missing, runs past the chromosome end, or has overlapping segments
  read_segmentation <- function(path, cohort, states) {
    hmm <- fread(path, header = FALSE, select = 1:4, col.names = c("chrom", "start", "end", "state"))
    stopifnot(setequal(hmm$state, states), all(hmm$state %in% states),
      all(is.finite(hmm$start)), all(is.finite(hmm$end)),
      all(hmm$start == floor(hmm$start)), all(hmm$end == floor(hmm$end)),
      all(hmm$start >= 0), all(hmm$end > hmm$start))
    groups <- list()
    for (chromosome in unique(cohort$chrom)) {
      selected <- hmm[chrom == chromosome][order(start, end)]
      lengths <- unique(cohort[chrom == chromosome, chromosome_length])
      if (!nrow(selected) || length(lengths) != 1L || max(selected$end) > lengths) {
        stop("Missing chromosome or GRCh38 length mismatch: ", chromosome)
      }
      if (nrow(selected) > 1L && any(selected$start[-1L] < head(selected$end, -1L))) {
        stop("Overlapping ChromHMM segments on ", chromosome)
      }
      selected[, state_id := match(state, states)]
      groups[[chromosome]] <- selected
    }
    groups
  }

  ###########
  # Annotate each window with ChromHMM states
  ##########
  # 1. For each window, add up the bases covered by each state (bp_<state>)
  # 2. fraction_<state> = state bases / 1,001; unannotated gaps stay missing but count in the denominator
  # 3. Record the state at the TSS base
  # 4. Label windows complete, partial or missing, and flag genes usable for window and TSS summaries
  annotate <- function(cohort, segments, states) {
    frame <- copy(cohort)
    counts <- matrix(0L, nrow(frame), length(states))
    centers <- rep(NA_integer_, nrow(frame))
    for (chromosome in unique(frame$chrom)) {
      rows <- which(frame$chrom == chromosome)
      segment <- segments[[chromosome]]
      left <- frame$start1[rows] - 1L
      right <- frame$end1[rows]
      tss <- frame$tss1[rows] - 1L
      first <- findInterval(left, segment$end) + 1L
      last <- findInterval(right, segment$start, left.open = TRUE)
      center <- findInterval(tss, segment$start)
      for (j in seq_along(rows)) {
        row <- rows[j]
        if (first[j] <= last[j]) {
          indices <- seq.int(first[j], last[j])
          lengths <- pmin(segment$end[indices], right[j]) - pmax(segment$start[indices], left[j])
          stopifnot(all(lengths > 0L))
          # A state can occur in multiple disjoint segments inside one window.
          for (k in seq_along(indices)) {
            state_id <- segment$state_id[indices[k]]
            counts[row, state_id] <- counts[row, state_id] + lengths[k]
          }
        }
        if (center[j] > 0L && tss[j] < segment$end[center[j]]) {
          centers[row] <- segment$state_id[center[j]]
        }
      }
    }
    widths <- frame$end1 - frame$start1 + 1L
    covered <- rowSums(counts)
    stopifnot(all(covered <= widths))
    frame[, `:=`(chromhmm_tss_state = states[centers], chromhmm_covered_bp = covered,
      chromhmm_missing_bp = widths - covered, chromhmm_missing_fraction = (widths - covered) / widths,
      chromhmm_annotation_status = fcase(covered == widths, "complete", covered == 0, "missing", default = "partial"),
      chromhmm_primary_eligible = status == "valid" & covered == widths,
      chromhmm_tss_eligible = status == "valid" & !is.na(centers))]
    for (i in seq_along(states)) {
      set(frame, j = paste0("bp_", states[i]), value = counts[, i])
      set(frame, j = paste0("fraction_", states[i]), value = counts[, i] / widths)
    }
    stopifnot(all(abs(rowSums(counts) / widths + frame$chromhmm_missing_fraction - 1) < 1e-12))
    frame
  }

  ###########
  # Spearman correlation per state
  ##########
  # 1. For each state, correlate its window fraction with entropy across genes (each gene counts once)
  # 2. No test; NA when an input is constant or there are fewer than 2 genes
  point_correlations <- function(frame, states) {
    records <- vector("list", length(states))
    for (i in seq_along(states)) {
      x <- frame[[paste0("fraction_", states[i])]]
      y <- frame$shannon_entropy_bits
      status <- if (length(x) < 2L) "insufficient_genes" else if (length(unique(x)) < 2L ||
        length(unique(y)) < 2L) "constant_input" else "ok"
      rho <- if (status == "ok") cor(x, y, method = "spearman") else NA_real_
      records[[i]] <- data.table(state = states[i], n_genes = nrow(frame),
        n_genes_with_state = sum(x > 0), spearman_rho = rho, association_status = status)
    }
    rbindlist(records)
  }

  ###########
  # Group genes into genomic blocks (bootstrap only)
  ##########
  # 1. Walk along each chromosome and cut it into blocks of block_bp (default 1 Mb)
  # 2. Extend a block when a promoter window crosses its edge, so overlapping promoters stay together
  # 3. Only used when --bootstrap-replicates > 0
  assign_blocks <- function(frame, block_bp) {
    result <- copy(frame)
    ids <- character(nrow(result))
    for (chromosome in unique(result$chrom)) {
      rows <- which(result$chrom == chromosome)
      rows <- rows[order(result$start1[rows], result$end1[rows], result$gene_id[rows])]
      right_edge <- -1
      serial <- -1L
      for (row in rows) {
        start <- result$start1[row] - 1L
        end <- result$end1[row]
        if (start >= right_edge) {
          serial <- serial + 1L
          right_edge <- (start %/% block_bp + 1) * block_bp
        }
        right_edge <- max(right_edge, end)
        ids[row] <- paste(chromosome, serial, sep = ":")
      }
    }
    result[, bootstrap_block := ids]
    result
  }

  ###########
  # Block lookup for the bootstrap
  ##########
  # 1. Map each gene to its block and list the blocks on each chromosome
  # 2. Stop if a chromosome has fewer than two blocks
  block_layout <- function(frame) {
    labels <- unique(frame[, .(chrom, bootstrap_block)])
    strata <- split(seq_len(nrow(labels)), factor(labels$chrom, levels = unique(labels$chrom)))
    if (any(lengths(strata) < 2L)) stop("Each chromosome needs at least two eligible blocks")
    list(gene_blocks = match(frame$bootstrap_block, labels$bootstrap_block), strata = strata,
      n_blocks = nrow(labels))
  }

  ###########
  # Precompute sort order and ties (bootstrap only)
  ##########
  # 1. For each column, store the sort order, where each run of tied values ends, and each row's tie group
  # 2. Lets the bootstrap recompute ranks without sorting again
  rank_codes <- function(values) {
    result <- vector("list", ncol(values))
    for (i in seq_len(ncol(values))) {
      ordering <- order(values[, i])
      runs <- rle(values[ordering, i])
      result[[i]] <- list(order = ordering, ends = cumsum(runs$lengths),
        inverse = match(values[, i], runs$values))
    }
    result
  }

  ###########
  # Spearman correlation with row weights
  ##########
  # 1. A row's weight = how many times it was drawn (same as duplicating the row)
  # 2. Convert each column to weighted midranks, handling ties
  # 3. Correlate every state column with the last column (entropy)
  weighted_spearman <- function(codes, weights) {
    total <- sum(weights)
    if (total < 2) return(rep(NA_real_, length(codes) - 1L))
    centered <- vector("list", length(codes))
    for (i in seq_along(codes)) {
      code <- codes[[i]]
      cumulative <- cumsum(weights[code$order])
      mass <- diff(c(0, cumulative[code$ends]))
      midranks <- (cumsum(mass) - 0.5 * mass) / total
      centered[[i]] <- midranks[code$inverse] - 0.5
    }
    y <- centered[[length(codes)]]
    weighted_y <- weights * y
    variance_y <- sum(weighted_y * y)
    result <- rep(NA_real_, length(codes) - 1L)
    for (i in seq_along(result)) {
      x <- centered[[i]]
      denominator <- sqrt(sum(weights * x * x) * variance_y)
      if (denominator > 0) result[i] <- max(-1, min(1, sum(x * weighted_y) / denominator))
    }
    result
  }

  ###########
  # Random seeds for each bootstrap replicate
  ##########
  # 1. Make one independent random stream per replicate from the seed, so results do not depend on worker count
  # 2. Restore the previous random-number settings afterwards
  bootstrap_seeds <- function(repeats, seed) {
    old_kind <- RNGkind()
    had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
    on.exit({
      do.call(RNGkind, as.list(old_kind))
      if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
      else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
    })
    RNGkind("L'Ecuyer-CMRG")
    set.seed(seed)
    seeds <- vector("list", repeats)
    seeds[[1L]] <- get(".Random.seed", envir = .GlobalEnv)
    if (repeats > 1L) for (i in 2:repeats) seeds[[i]] <- parallel::nextRNGStream(seeds[[i - 1L]])
    seeds
  }

  ###########
  # Run a batch of bootstrap replicates
  ##########
  # 1. For each replicate, resample blocks with replacement within each chromosome
  # 2. Turn block counts into gene weights and recompute every state's Spearman correlation
  bootstrap_batch <- function(indices, codes, layout, seeds) {
    result <- matrix(NA_real_, length(indices), length(codes) - 1L)
    for (i in seq_along(indices)) {
      assign(".Random.seed", seeds[[indices[i]]], envir = .GlobalEnv)
      multiplicities <- integer(layout$n_blocks)
      for (blocks in layout$strata) {
        multiplicities[blocks] <- as.vector(rmultinom(1L, length(blocks), rep(1 / length(blocks), length(blocks))))
      }
      result[i, ] <- weighted_spearman(codes, multiplicities[layout$gene_blocks])
    }
    result
  }

  ###########
  # Block bootstrap of the state correlations (optional)
  ##########
  # 1. Precompute ranks and check the unweighted result equals cor(method = "spearman")
  # 2. Build blocks and seeds, then run replicates in batches of 100 on parallel workers
  # 3. Return the observed and all replicate correlations
  #    (R and NumPy random numbers differ, so intervals need not match the old Python version)
  bootstrap_correlations <- function(frame, states, repeats, workers, seed) {
    values <- as.matrix(frame[, c(paste0("fraction_", states), "shannon_entropy_bits"), with = FALSE])
    codes <- rank_codes(values)
    observed <- weighted_spearman(codes, rep(1, nrow(frame)))
    reference <- point_correlations(frame, states)$spearman_rho
    stopifnot(isTRUE(all.equal(observed, reference, tolerance = 1e-12)))
    layout <- block_layout(frame)
    seeds <- bootstrap_seeds(repeats, seed)
    batches <- split(seq_len(repeats), ceiling(seq_len(repeats) / 100L))
    cat(sprintf("Bootstrap: %d genes in %d blocks; %d replicates, %d workers\n",
      nrow(frame), layout$n_blocks, repeats, workers))
    samples <- parallel::mclapply(batches, bootstrap_batch, codes = codes, layout = layout,
      seeds = seeds, mc.cores = min(workers, length(batches)), mc.set.seed = FALSE)
    if (any(vapply(samples, inherits, logical(1), what = "try-error"))) stop("A bootstrap worker failed")
    list(observed = observed, replicates = do.call(rbind, samples), n_blocks = layout$n_blocks)
  }

  ###########
  # Benjamini-Hochberg FDR over the 18 states
  ##########
  # 1. Untestable states count as p = 1 for the family size
  # 2. Return BH-adjusted values, NA for untestable states
  bh_fdr <- function(pvalues) {
    finite <- is.finite(pvalues)
    adjusted <- p.adjust(replace(pvalues, !finite, 1), method = "BH")
    adjusted[!finite] <- NA_real_
    adjusted
  }

  ###########
  # Bootstrap results table
  ##########
  # 1. For each state: observed rho, 95% percentile interval and two-sided bootstrap p-value
  # 2. States with constant input or failed resamples are flagged and get no interval or p-value
  # 3. Add BH q-values across the 18 states
  association_table <- function(frame, states, bootstrap, args) {
    records <- vector("list", length(states))
    for (i in seq_along(states)) {
      x <- frame[[paste0("fraction_", states[i])]]
      samples <- bootstrap$replicates[, i]
      observed <- bootstrap$observed[i]
      finite <- is.finite(samples)
      row <- data.table(state = states[i], n_genes = nrow(frame), n_blocks = bootstrap$n_blocks,
        n_genes_with_state = sum(x > 0), n_blocks_with_state = uniqueN(frame$bootstrap_block[x > 0]),
        spearman_rho = observed, ci95_low = NA_real_, ci95_high = NA_real_,
        p_bootstrap_two_sided = NA_real_, bootstrap_replicates = length(samples),
        bootstrap_finite_replicates = sum(finite), block_bp = args$block_bp, seed = args$seed,
        test_status = "ok")
      if (!is.finite(observed)) row[, test_status := "constant_input"]
      else if (!all(finite)) row[, test_status := "degenerate_bootstrap"]
      else {
        limits <- quantile(samples, c(0.025, 0.975), names = FALSE, type = 7)
        row[, `:=`(ci95_low = limits[1L], ci95_high = limits[2L],
          p_bootstrap_two_sided = (1 + sum(abs(samples - observed) >= abs(observed))) / (length(samples) + 1))]
      }
      records[[i]] <- row
    }
    result <- rbindlist(records)
    result[, `:=`(q_bh_18_states = bh_fdr(p_bootstrap_two_sided),
      ci_method = "percentile_chromosome_stratified_genomic_block_bootstrap",
      p_method = "two_sided_centered_bootstrap_error_plus_one")]
    result
  }

  ###########
  # Mean, median and quartiles
  ##########
  # 1. Return the mean, median, 25th and 75th percentiles with a name prefix; NA for an empty group
  distribution <- function(values, prefix) {
    estimates <- if (!length(values)) rep(NA_real_, 4L) else
      c(mean(values), median(values), quantile(values, c(0.25, 0.75), names = FALSE, type = 7))
    as.list(setNames(estimates, paste0(prefix, c("_mean", "_median", "_q25", "_q75"))))
  }

  ###########
  # Descriptive ChromHMM summaries
  ##########
  # 1. Per entropy group and state: distribution of window fractions (fully annotated windows only)
  # 2. Per entropy group and state: number and percent of genes whose TSS is in that state
  # 3. Per TSS state (plus unannotated): entropy distribution
  descriptive_tables <- function(frame, states) {
    window_rows <- center_rows <- entropy_rows <- list()
    valid <- frame[status == "valid"]
    for (group in GROUPS) {
      genes <- valid[entropy_group == group]
      windows <- genes[chromhmm_primary_eligible == TRUE]
      centers <- genes[chromhmm_tss_eligible == TRUE]
      for (state_name in states) {
        fractions <- windows[[paste0("fraction_", state_name)]]
        window_rows[[length(window_rows) + 1L]] <- as.data.table(c(list(
          entropy_group = group, state = state_name, n_valid_genes = nrow(genes),
          n_complete_windows = nrow(windows),
          n_partial_windows = sum(genes$chromhmm_annotation_status == "partial"),
          n_unannotated_windows = sum(genes$chromhmm_annotation_status == "missing"),
          n_genes_with_state = sum(fractions > 0)), distribution(fractions, "window_fraction")))
        count <- sum(centers$chromhmm_tss_state == state_name)
        center_rows[[length(center_rows) + 1L]] <- data.table(entropy_group = group, state = state_name,
          n_valid_genes = nrow(genes), n_annotated_tss = nrow(centers), n_missing_tss = nrow(genes) - nrow(centers),
          n_genes_in_state = count, percent_of_annotated_tss = if (nrow(centers)) 100 * count / nrow(centers) else NA_real_)
      }
    }
    for (state_name in c(states, "unannotated")) {
      selected <- if (state_name == "unannotated") valid[is.na(chromhmm_tss_state)] else
        valid[chromhmm_tss_state == state_name]
      entropy_rows[[length(entropy_rows) + 1L]] <- as.data.table(c(list(state = state_name,
        n_genes = nrow(selected), n_single_cluster_genes = sum(selected$n_clusters == 1L)),
        distribution(selected$shannon_entropy_bits, "entropy_bits")))
    }
    list(windows = rbindlist(window_rows), centers = rbindlist(center_rows), entropy = rbindlist(entropy_rows))
  }

  ###########
  # Record run settings for parameters.json
  ##########
  # 1. Store input and script file hashes, assembly, states, window size and entropy cutoffs
  # 2. Store gene counts and note that no CI, p-value or adjustment was calculated
  # 3. If the bootstrap ran, also store its seed, block size and methods
  analysis_parameters <- function(args, frame, primary, states, cutoffs) {
    parameters <- list(entropy_table = SUMMARY, entropy_sha256 = digest::digest(file = SUMMARY, algo = "sha256"),
      quartile_groups_sha256 = digest::digest(file = QUARTILES, algo = "sha256"),
      chromhmm = args$chromhmm, chromhmm_sha256 = digest::digest(file = args$chromhmm, algo = "sha256"),
      labelmap_sha256 = digest::digest(file = LABELMAP, algo = "sha256"),
      script_sha256 = digest::digest(file = SCRIPT, algo = "sha256"), implementation = "R",
      assembly = "GRCh38; Roadmap liftOver from hg19", states = states,
      outcome = "shannon_entropy_bits", window_bp = 1001L, entropy_cutoffs = cutoffs,
      primary_eligibility = "valid entropy and all 1001 bp annotated",
      n_target_genes = nrow(frame), n_valid_genes = sum(frame$status == "valid"), n_primary_genes = nrow(primary),
      bootstrap_replicates = args$bootstrap_replicates, ci = "not calculated", p_value = "not calculated",
      multiple_testing = "not calculated", covariate_adjustment = "none", mark_signature_scores = "not calculated")
    if (args$bootstrap_replicates > 0L) {
      parameters$n_primary_blocks <- block_layout(primary)$n_blocks
      parameters$seed <- args$seed
      parameters$rng <- "R L'Ecuyer-CMRG; one nextRNGStream per replicate; differs from NumPy"
      parameters$nominal_block_bp <- args$block_bp
      parameters$block_definition <- "genomic bins of nominal_block_bp, extended through overlapping promoter windows; defined before exclusions"
      parameters$resampling <- "paired occupied blocks sampled with replacement within each chromosome; rerank each sample"
      parameters$ci <- "95% percentile block bootstrap"
      parameters$p_value <- "(1 + count(abs(rho_boot - rho_observed) >= abs(rho_observed))) / (B + 1)"
      parameters$multiple_testing <- "Benjamini-Hochberg; planned family of 18 states; untestable states counted as p=1"
      parameters$inference_note <- "Approximate spatial block-bootstrap inference; assumes dependence between blocks is weak"
    }
    parameters
  }

  ###########
  # Write a TSV atomically
  ##########
  # 1. Write to a temporary file next to the target, NA as "NA"
  # 2. Rename it over the target, so a failed run never leaves a partial table
  write_table <- write_analysis_table
  states <- read_states()
  cohort <- entropy_groups(read_cohort())
  segments <- read_segmentation(args$chromhmm, cohort$frame, states)
  frame <- annotate(cohort$frame, segments, states)
  if (args$bootstrap_replicates > 0L) frame <- assign_blocks(frame, args$block_bp)
  primary <- frame[chromhmm_primary_eligible == TRUE]
  stopifnot(nrow(primary) >= 3L, uniqueN(primary$shannon_entropy_bits) >= 2L)
  print(frame[, .N, by = .(entropy_group, chromhmm_annotation_status)])
  cat(sprintf("Fully annotated valid genes: %d; valid genes with annotated TSS: %d\n",
    nrow(primary), sum(frame$chromhmm_tss_eligible)))
  if (args$validate_only) {
    cat("Input validation passed; no results written.\n")
    return(invisible(NULL))
  }
  parameters <- analysis_parameters(args, frame, primary, states, cohort$cutoffs)
  parameter_path <- file.path(args$output, "parameters.json")
  serialized <- jsonlite::toJSON(parameters, auto_unbox = TRUE, pretty = TRUE, digits = NA)
  if (file.exists(parameter_path)) {
    previous <- jsonlite::fromJSON(parameter_path, simplifyVector = FALSE)
    current <- jsonlite::fromJSON(serialized, simplifyVector = FALSE)
    # Accept the verified, unchanged legacy calculation once after consolidation.
    # All scientific input/settings hashes must match; future source mismatches fail.
    previous_comparable <- previous
    current_comparable <- current
    legacy_source <- identical(previous$script_sha256, "642db04ed8560c95f241c30f909c9ab6ea588669bf0d27f6975c8e62be236fab")
    if (legacy_source) {
      previous_comparable$script_sha256 <- NULL
      current_comparable$script_sha256 <- NULL
    }
    if (!isTRUE(all.equal(previous_comparable, current_comparable, tolerance = 0))) {
      stop("Existing output has different inputs/settings; select another --output directory")
    }
    if (legacy_source) message("Updating ChromHMM source provenance to the consolidated R script")
  }
  if (args$bootstrap_replicates > 0L) {
    bootstrap <- bootstrap_correlations(primary, states, args$bootstrap_replicates, args$workers, args$seed)
    correlations <- association_table(primary, states, bootstrap, args)
  } else {
    cat("Descriptive analysis: bootstrap, confidence intervals, p-values and FDR are disabled.\n")
    correlations <- point_correlations(primary, states)
  }
  summaries <- descriptive_tables(frame, states)
  tables <- list(gene_entropy_chromhmm.tsv = frame, chromhmm_entropy_correlations.tsv = correlations,
    chromhmm_window_by_entropy_group.tsv = summaries$windows, chromhmm_tss_by_entropy_group.tsv = summaries$centers,
    entropy_by_chromhmm_tss.tsv = summaries$entropy)
  for (name in names(tables)) write_table(tables[[name]], file.path(args$output, "tables", name))
  temporary <- paste0(parameter_path, ".tmp")
  writeLines(serialized, temporary)
  if (!file.rename(temporary, parameter_path)) stop("Cannot replace analysis parameters")
  print(correlations)
  cat("Saved five tables and analysis parameters to ", args$output, "\n", sep = "")
  invisible(tables)
}

# ---- Published QTL annotation -----------------------------------------------

###########
# QTL stage
##########
# 1. Read the published LCL QTL tables and lift their positions to hg38
# 2. Keep QTL variants inside a gene's TSS -500..+500 window
# 3. Add genotype counts of the 27 phased donors (GTEx alleles must match the VCF); keep variants
#    with at least one heterozygous donor or both homozygotes
# 4. Add the TSS offset, whether the QTL targets this gene, and a readable label
# 5. Write window_qtl_variants.tsv (annotation only, no testing)
run_qtl_analysis <- function(args) {
  suppressPackageStartupMessages(library(readxl))
  ANNOTATIONS <- file.path(dirname(PROJECT), "annotations")
  QTL <- file.path(PUBLIC, "QTL")
  OUTPUT <- SOURCE_TABLES
  LIFTOVER <- "/project/spott/cshan/tools/liftOver"
  BCFTOOLS <- "/project/spott/cshan/envs/bedtools/bin/bcftools"
  CHAINS <- c(hg18 = file.path(ANNOTATIONS, "hg18ToHg38.over.chain.gz"), hg19 = file.path(ANNOTATIONS, "hg19ToHg38.over.chain"))
  YRI_VCF <- "/project/spott/reference/YRI_genotypes/human.YRI.hg38.all.AF.gencode.filtered.vcf.gz"
  DONORS <- "/project/spott/1_Shared_projects/LCL_Fiber_seq/Data/LCL_sample_metatable_merged_phased_27samples.csv"
  ###########
  # Drop the Ensembl gene version
  ##########
  # 1. Remove everything from the first "." (ENSG00000123.4 -> ENSG00000123)
  unversion <- function(x) sub("\\..*$", "", x)

  ###########
  # Read all published LCL QTL tables
  ##########
  # 1. GTEx v8 LCL eQTL and sQTL (hg38, with REF/ALT)
  # 2. Degner 2012 DNase QTLs, and DNase QTLs that are also eQTLs (hg18)
  # 3. Banovich 2014 methylation, Pai 2012 RNA-decay, Battle 2015 e/ribosome/protein QTLs (hg18)
  # 4. del Rosario 2015 H3K27ac and Grubert 2015 local + distal histone/DHS/RNA QTLs (hg19)
  # 5. Stack them: one row per published association with source, assay, build, chrom, 1-based pos,
  #    alleles (GTEx only), target gene (where published) and p
  read_qtls <- function() {
    ###########
    # Read one GTEx significant-pairs file
    ##########
    # 1. Split variant_id (chr_pos_ref_alt_b38) into chrom, pos, REF and ALT
    # 2. Get the target gene with `gene` and drop its version
    # 3. Keep the nominal p-value
    gtex <- function(file, assay, gene) {
      x <- fread(file.path(QTL, file))
      parts <- tstrsplit(x$variant_id, "_", fixed = TRUE)
      data.table(source = "GTEx", assay = assay, build = "hg38", chrom = parts[[1]], pos = as.integer(parts[[2]]),
        ref = parts[[3]], alt = parts[[4]], target_gene = unversion(gene(x)), p = x$pval_nominal)
    }
    ###########
    # Read one Degner 2012 GEO table
    ##########
    # 1. Read GSE31388_<table>.txt.gz (hg18 chrom and SNP position)
    # 2. Take the target gene only if the table has geneId
    # 3. p = eQTL p for the eQTL table, otherwise the DNase QTL Pr(>|t|)
    degner <- function(table, assay) {
      x <- fread(file.path(QTL, "Degner_2012_Nature_dsQTL", paste0("GSE31388_", table, ".txt.gz")))
      data.table(source = "Degner_2012", assay = assay, build = "hg18", chrom = x$Chr, pos = as.integer(x$SNP),
        target_gene = if ("geneId" %in% names(x)) x$geneId else NA_character_, p = if (assay == "dsQTL_eQTL") x$eQTL.p else x[["Pr(>|t|)"]])
    }
    banovich <- fread(file.path(QTL, "Banovich_2014_PLoSGenet_meQTL/meQTL_summary_table.txt"), skip = 1, header = FALSE)
    stopifnot(ncol(banovich) == 8L, all(is.na(banovich$V3)))
    rosario <- as.data.table(read_excel(file.path(QTL, "delRosario_2015_NatMethods_H3K27ac_haQTL/41592_2015_BFnmeth3326_MOESM187_ESM.xlsx"),
      "SuppTable_3_delrosario"))
    pai <- fread(file.path(QTL, "Pai_2012_PLoSGenet_rdQTL/pgen.1003000.s020.txt"))
    battle <- rbindlist(lapply(c("eQTLs", "rQTLs", "pQTLs"), function(sheet) {
      x <- as.data.table(read_excel(file.path(QTL, "Battle_2015_Science_eQTL_rQTL_pQTL/1260793_DatafileS1.xlsx"), sheet))
      data.table(source = "Battle_2015", assay = sub("s$", "", sheet), build = "hg18", chrom = x$chr,
        pos = as.integer(x$hg18.pos), target_gene = x$ENSG, p = as.numeric(x$snp.pvalue))
    }))
    grubert <- rbindlist(lapply(c(local = "local QTLs", distal = "distal QTLs", distal = "distal QTLs (no HiC)"), function(sheet) {
      x <- as.data.table(read_excel(file.path(QTL, "Grubert_2015_Cell_hQTL/1-s2.0-S0092867415009642-mmc3.xlsx"), sheet))
      data.table(source = "Grubert_2015", assay = paste(x$Feature, if (sheet == "local QTLs") "local" else "distal"),
        build = "hg19", chrom = paste0("chr", x$Chromosome), pos = as.integer(x$SNP_position), p = as.numeric(x$P.value))
    }))
    rbindlist(fill = TRUE, list(
      gtex("GTEx_Analysis_v8_eQTL/Cells_EBV-transformed_lymphocytes.v8.signif_variant_gene_pairs.txt.gz", "eQTL", function(x) x$gene_id),
      gtex("GTEx_Analysis_v8_sQTL/Cells_EBV-transformed_lymphocytes.v8.sqtl_signifpairs.txt.gz", "sQTL",
        function(x) sub(".*:", "", x$phenotype_id)),
      degner("dsQtlTable", "dsQTL"), degner("dsQtlTableLong", "dsQTL"), degner("eQtlTable", "dsQTL_eQTL"),
      data.table(source = "Banovich_2014", assay = "meQTL", build = "hg18", chrom = banovich$V1, pos = as.integer(banovich$V2), p = banovich$V8),
      data.table(source = "delRosario_2015", assay = "H3K27ac", build = "hg19", chrom = rosario$chr, pos = as.integer(rosario$pos),
        p = rosario[["Raw Pval"]]),
      data.table(source = "Pai_2012", assay = "rdQTL", build = "hg18", chrom = pai$Chr, pos = as.integer(pai$SNP_location), p = pai$rdQTL_pvalue),
      battle, grubert))
  }

  ###########
  # Lift hg18/hg19 QTL positions to hg38
  ##########
  # 1. Number every row; hg38 (GTEx) rows keep their position
  # 2. For hg18 and hg19, write the SNVs as 1-bp BED and run UCSC liftOver with that build's chain
  # 3. Copy the lifted chrom and position back by row number
  # 4. Drop rows that did not lift
  lift_to_hg38 <- function(qtls) {
    qtls[, `:=`(row = .I, pos_hg38 = fifelse(build == "hg38", pos, NA_integer_))]
    for (build_name in names(CHAINS)) {
      bed <- tempfile(fileext = ".bed"); lifted <- tempfile(fileext = ".bed")
      fwrite(qtls[build == build_name, .(chrom, start0 = as.integer(pos - 1L), end = as.integer(pos), row)], bed,
        sep = "\t", col.names = FALSE)
      stopifnot(system2(LIFTOVER, c(bed, CHAINS[[build_name]], lifted, tempfile()), stdout = FALSE, stderr = FALSE) == 0L)
      mapped <- fread(lifted, header = FALSE, col.names = c("chrom_hg38", "start0", "end", "row"))
      qtls[mapped, on = "row", `:=`(chrom = i.chrom_hg38, pos_hg38 = i.end)]
    }
    qtls[!is.na(pos_hg38)][, row := NULL][]
  }

  ###########
  # Donor genotype counts at QTL positions
  ##########
  # 1. Read the 27 phased donor names
  # 2. Pull their genotypes at the positions from the YRI hg38 VCF with bcftools
  # 3. Keep biallelic SNV records; drop positions with more than one record
  # 4. Count ALT copies per donor (a missing GT "." counts as 0, i.e. hom REF)
  # 5. Count donors per SNV: het, hom REF, hom ALT
  donor_genotypes <- function(positions) {
    donors <- fread(DONORS)$cell_line
    regions <- tempfile(fileext = ".tsv")
    fwrite(unique(positions)[order(chrom, pos_hg38)], regions, sep = "\t", col.names = FALSE)
    command <- sprintf("%s view -R %s -s %s %s | %s query -f '%%CHROM\\t%%POS\\t%%ID\\t%%REF\\t%%ALT[\\t%%GT]\\n'",
      BCFTOOLS, regions, paste(donors, collapse = ","), YRI_VCF, BCFTOOLS)
    genotypes <- fread(cmd = command, header = FALSE, col.names = c("chrom", "pos_hg38", "rsid", "vcf_ref", "vcf_alt", donors))
    genotypes <- genotypes[nchar(vcf_ref) == 1L & nchar(vcf_alt) == 1L]
    genotypes <- genotypes[!(duplicated(genotypes[, .(chrom, pos_hg38)]) | duplicated(genotypes[, .(chrom, pos_hg38)], fromLast = TRUE))]
    copies <- as.matrix(genotypes[, ..donors])
    copies <- (substr(copies, 1, 1) == "1") + (substr(copies, 3, 3) == "1")
    genotypes[, `:=`(n_het = rowSums(copies == 1L), n_hom_ref = rowSums(copies == 0L), n_hom_alt = rowSums(copies == 2L))]
    genotypes[, c("chrom", "pos_hg38", "rsid", "vcf_ref", "vcf_alt", "n_het", "n_hom_ref", "n_hom_alt")]
  }

  ###########
  # Readable figure label per QTL
  ##########
  # 1. GTEx, Degner eQTL and Battle labels end in "(this gene)" or "(other gene)" from own_gene
  # 2. Other sources get a fixed name, e.g. "DNase QTL", "methylation QTL", "RNA-decay QTL"
  # 3. Grubert labels name the mark (H3K27ac, H3K4me1, H3K4me3, DHS, expression) and add "distal" if distal
  qtl_label <- function(source, assay, own_gene) {
    target <- fifelse(own_gene, " (this gene)", " (other gene)")
    grubert <- c(H3K27AC = "H3K27ac", H3K4ME1 = "H3K4me1", H3K4ME3 = "H3K4me3", dhs = "DHS", RNA = "expression")
    fcase(source == "GTEx", paste0("GTEx ", assay, target),
      source == "Degner_2012" & assay == "dsQTL", "DNase QTL",
      source == "Degner_2012", paste0("DNase QTL + eQTL", target),
      source == "Banovich_2014", "methylation QTL",
      source == "delRosario_2015", "H3K27ac QTL (del Rosario)",
      source == "Pai_2012", "RNA-decay QTL",
      source == "Battle_2015", paste0("Battle ", c(eQTL = "eQTL", rQTL = "ribosome QTL", pQTL = "protein QTL")[assay], target),
      source == "Grubert_2015", paste0(grubert[sub(" .*$", "", assay)], " QTL (Grubert", fifelse(grepl("distal$", assay), ", distal)", ")")))
  }

  genes <- fread(file.path(OUTPUT, "genes.tsv"))[, .(gene_id, gene_name, chrom, start = start1, end = end1, tss1, strand)]
  setkey(genes, chrom, start, end)
  qtls <- lift_to_hg38(read_qtls())
  hits <- foverlaps(qtls[, .(source, assay, chrom, start = pos_hg38, end = pos_hg38, ref, alt, target_gene, p)], genes, nomatch = NULL)
  hits <- hits[, .(gene_id, gene_name, chrom, pos_hg38 = i.start, tss1, strand, source, assay, ref, alt, target_gene, p)]
  hits <- merge(hits, donor_genotypes(unique(hits[, .(chrom, pos_hg38)])), by = c("chrom", "pos_hg38"))
  # GTEx rows carry alleles: keep only SNVs that are the VCF record; other sources are matched by position
  hits <- hits[is.na(ref) | (ref == vcf_ref & alt == vcf_alt)]
  hits <- hits[n_het > 0L | (n_hom_ref > 0L & n_hom_alt > 0L)]
  hits[, `:=`(tss_offset = fifelse(strand == "+", pos_hg38 - tss1, tss1 - pos_hg38),
    own_gene = !is.na(target_gene) & target_gene == unversion(gene_id))]
  hits[, qtl := qtl_label(source, assay, own_gene)]
  stopifnot(!anyNA(hits$qtl), all(abs(hits$tss_offset) <= 500L))
  result <- hits[, .(gene_id, gene_name, chrom, pos = pos_hg38, tss_offset, rsid, ref = vcf_ref, alt = vcf_alt,
    source, assay, qtl, target_gene, own_gene, p, n_het, n_hom_ref, n_hom_alt)]
  setorder(result, chrom, pos, gene_id, qtl)
  path <- file.path(args$output, "window_qtl_variants.tsv")
  dir.create(args$output, recursive = TRUE, showWarnings = FALSE)
  fwrite(result, path, sep = "\t", na = "NA")
  cat(sprintf("%d associations, %d SNVs, %d genes -> %s\n", nrow(result), uniqueN(result[, .(chrom, pos)]), uniqueN(result$gene_id), path))
}

# ---- Histone ChIP-seq summaries from deepTools -------------------------------

###########
# Histone stage
##########
# 1. Unless --reuse-features, run extract_histone_profiles.py (deepTools matrix: 4 marks, TSS +/-2 kb, 50 bp bins)
# 2. Check the matrix rows are the valid genes ordered by entropy and plotted genes have full signal
# 3. Per mark: color cap = 99th percentile of log2(1 + signal)
# 4. Per mark and entropy group: mean raw fold change in each bin (each promoter counts once)
# 5. Write average_profiles.tsv, display_scales.tsv and parameters.json
run_histone_analysis <- function(args) {
  input <- if (is.null(args$input)) args$output else args$input
  if (!args$reuse_features) run_extractor(PYTHON, c("-u", file.path(CODE, "extract_histone_profiles.py"),
    "--run", RUN, "--chip", args$chip, "--output", args$output,
    "--encode-metadata", args$encode_metadata, "--workers", args$workers))
  parameter_file <- file.path(input, "extraction_parameters.json")
  if (!file.exists(parameter_file)) parameter_file <- file.path(input, "parameters.json")
  parameters <- jsonlite::fromJSON(parameter_file, simplifyVector = FALSE)
  stopifnot(identical(parameters$entropy_sha256,
    digest::digest(file = file.path(RUN, "tables/gene_molecule_cluster_entropy.tsv"), algo = "sha256")),
    parameters$flank_bp == 2000L, parameters$bin_bp == 50L, parameters$bins_per_mark == 80L)
  genes <- fread(file.path(input, "genes.tsv"))
  qc <- fread(file.path(input, "signal_coverage.tsv"))
  expected <- assign_entropy_groups(read_entropy_cohort())[status == "valid"][order(shannon_entropy_bits, gene_id)]
  stopifnot(identical(genes$gene_id, expected$gene_id), identical(genes$entropy_group, expected$entropy_group),
    isTRUE(all.equal(genes$shannon_entropy_bits, expected$shannon_entropy_bits, tolerance = 1e-12)))
  raw <- fread(file.path(input, "tss_histone_matrix.gz"), skip = 1L, header = FALSE)
  stopifnot(nrow(raw) == nrow(genes), ncol(raw) == 326L, identical(raw[[4L]], genes$gene_id),
    identical(raw[[1L]], genes$chrom), identical(raw[[6L]], genes$strand),
    all(raw[[2L]] == genes$tss1 - 1L), all(raw[[3L]] == genes$tss1))
  matrix <- as.matrix(raw[, 7:326, with = FALSE])
  marks <- c("H3K4me3", "H3K27ac", "H3K27me3", "H3K9me3")
  stopifnot(identical(unlist(parameters$marks, use.names = FALSE), marks),
    nrow(qc) == 4L * nrow(genes), !anyDuplicated(qc[, .(gene_id, mark)]))
  eligible <- as.logical(genes$plot_eligible)
  stopifnot(any(eligible), all(is.finite(matrix[eligible, ])), all(matrix[eligible, ] >= 0),
    sum(eligible) == parameters$n_plot_genes,
    identical(eligible, Reduce(`&`, lapply(marks, function(mark) as.logical(genes[[paste0(mark, "_complete")]])))))
  profiles <- scales <- list()
  for (i in seq_along(marks)) {
    mark_name <- marks[i]
    audit <- qc[mark == mark_name][match(genes$gene_id, gene_id)]
    stopifnot(identical(audit$gene_id, genes$gene_id), all(audit$expected_bp == 4000L),
      all(as.logical(genes[[paste0(mark_name, "_complete")]]) == (audit$observed_bp == 4000L)),
      all(audit$max_bin_validation_error <= 5.1e-7, na.rm = TRUE))
    values <- matrix[, (i - 1L) * 80L + seq_len(80L), drop = FALSE]
    transformed <- log2(1 + values[eligible, , drop = FALSE])
    cap <- quantile(transformed, .99, names = FALSE, type = 7)
    stopifnot(is.finite(cap), cap > 0)
    scales[[i]] <- data.table(mark = mark_name, transform = "log2(1 + fold_change)", color_min = 0,
      color_max_p99 = cap, fraction_cells_above_color_max = mean(transformed > cap))
    for (group in GROUPS) {
      chosen <- eligible & genes$entropy_group == group
      stopifnot(any(chosen))
      profiles[[length(profiles) + 1L]] <- data.table(mark = mark_name, entropy_group = group,
        bin_start = seq(-2000L, 1950L, 50L), bin_end = seq(-1950L, 2000L, 50L),
        bin_center = seq(-1975L, 1975L, 50L), n_genes = sum(chosen),
        mean_fold_change = colMeans(values[chosen, , drop = FALSE]))
    }
  }
  dir.create(args$output, recursive = TRUE, showWarnings = FALSE)
  # A redirected summary run carries its inputs forward so the new directory is
  # usable by the Rmd. Existing extraction files in the same directory are reused.
  if (normalizePath(input) != normalizePath(args$output)) {
    for (name in c("genes.tsv", "signal_coverage.tsv", "tss_histone_matrix.gz", "tss_entropy_ordered.bed",
                   "encode_file_metadata.json", "extraction_parameters.json")) {
      path <- file.path(input, name)
      if (file.exists(path) && !file.copy(path, file.path(args$output, name), overwrite = TRUE)) stop("Cannot copy ", path)
    }
  }
  write_analysis_table(rbindlist(profiles), file.path(args$output, "average_profiles.tsv"))
  write_analysis_table(rbindlist(scales), file.path(args$output, "display_scales.tsv"))
  parameters$summary_script_sha256 <- digest::digest(file = SCRIPT, algo = "sha256")
  temporary <- tempfile(pattern = "parameters-", tmpdir = args$output)
  on.exit(unlink(temporary), add = TRUE)
  writeLines(jsonlite::toJSON(parameters, auto_unbox = TRUE, pretty = TRUE, digits = NA), temporary)
  if (!file.rename(temporary, file.path(args$output, "parameters.json"))) stop("Cannot publish histone parameters")
  cat(sprintf("Histone: %d promoters; raw-signal profiles and display limits saved to %s\n", sum(eligible), args$output))
  invisible(list(profiles = rbindlist(profiles), scales = rbindlist(scales)))
}

###########
# Run the requested stages
##########
# 1. Parse the options; print help if no stage is given
# 2. Check inputs (stop here with --check)
# 3. Run each stage in order with its output folder; stop on the first error
main <- function(argv = commandArgs(trailingOnly = TRUE)) {
  args <- parse_analysis_args(argv)
  if (args$help) return(invisible(analysis_help()))
  check_analysis_inputs(args)
  if (args$check) return(invisible(NULL))
  runners <- list(sequence = run_sequence_analysis, accessibility = run_accessibility_analysis,
    footprints = run_footprint_analysis,
    expression = run_expression_analysis, chromhmm = run_chromhmm_analysis,
    qtl = run_qtl_analysis, histone = run_histone_analysis)
  for (stage in args$stages) {
    options <- args
    options$output <- if (is.null(args$output)) DEFAULT_OUTPUTS[[stage]] else args$output
    message("Starting ", stage, " -> ", options$output)
    runners[[stage]](options)
    message("Finished ", stage)
  }
  invisible(NULL)
}

if (sys.nframe() == 0L) main()
