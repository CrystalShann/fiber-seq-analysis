# Run from the project root. Fixture loaders isolate entry-point behavior from I/O;
# production rendering is checked separately by knitting the affected reports.
suppressPackageStartupMessages(library(data.table))
out <- tempfile("snp-entry-check-")
dir.create(out)
config <- list(locus_flank_bp = 10L, root = "fixture", fire_root = "fixture", tabix = "fixture")

fixture <- function(path) {
  e <- new.env(parent = globalenv())
  sys.source(path, e)
  samples <- c("S1", "S2", "S3", "S4")
  manifest <- data.table(sample_name = samples, donor = paste0("D", 1:4))
  reads <- data.frame(RID = paste0("r", 1:6), original_RID = paste0("read", 1:6),
    sample_name = c("S1", "S2", "S2", "S3", "S2", "S4"), start = 1L, end = 1000L)
  e$capture <- list()
  e$allele_specific_sample_manifest <- function(config) copy(manifest)
  e$load_region <- function(region, ...) {
    e$capture$loaded_window <- region
    list(spans = as.data.table(data.frame(start = 1L, end = 1000L,
      key = paste(reads$sample_name, reads$original_RID))))
  }
  e$assemble_region_m6a <- function(sample_table, region, ...) {
    mat <- matrix(rep(c(0L, 1L), 6), nrow = 6,
      dimnames = list(reads$RID, as.character(c(region$analysis_start, region$analysis_end))))
    list(rids_df = reads, met_mat = mat)
  }
  e$pair_genotype_calls <- function(region, manifest, reads) list(
    calls = data.table(sample_name = samples, genotype = c("hom_ref", "het", "hom_alt", NA_character_)),
    alleles = data.table(sample_name = "S2", read_name = c("read2", "read3"), allele = c("ref", "alt")))
  e$sample_palette <- function(samples) setNames(rep("grey50", length(unique(samples))), unique(samples))
  e$load_rao_hg38 <- function(dir) { e$capture$rao_dir <- dir; list(source = dir) }
  e$plot_m6a_read_figure <- function(result, sample_colors, ...) {
    e$capture$renderer <- list(result = result, sample_colors = sample_colors, options = list(...))
    list(combined = "fixture figure", height = 8, context = c(result$region$start, result$region$end))
  }
  e$ggsave <- function(filename, plot, ...) e$capture$saved <- list(file = filename, plot = plot, options = list(...))
  e
}
e <- fixture("code/parsing_functions/plotting_functions.r")
snp <- list(chrom = "chr1", pos = 100L, ref = "A", alt = "G", snp_id = "rsTest",
  gene = "GENE1", output_dir = out, config = config, models = NULL)
result <- do.call(e$plot_snp_genotype_molecules, snp)
snp_capture <- e$capture
stopifnot(result$region$analysis_start == 90L, result$region$analysis_end == 110L,
  result$region$width == 21L, result$n_excluded == 2L,
  identical(result$assignments$RID, paste0("r", 1:4)),
  identical(as.character(result$assignments$cluster), c("AA", "AG: A reads", "AG: G reads", "GG")),
  identical(result$file, file.path(out, "LCL_GENE1_rsTest_genotype_molecules.pdf")),
  grepl("SNP window", snp_capture$renderer$options$subtitle, fixed = TRUE),
  is.null(snp_capture$renderer$options$rao))

# A TSS/pair window must be retained instead of silently recentering at the SNP.
region <- result$region
region$start <- 79L; region$end <- 120L
region$analysis_start <- 80L; region$analysis_end <- 120L; region$width <- 41L
region$annotation <- "Custom TSS window"
explicit <- list(region = region, file = file.path(out, "custom.pdf"), config = config, models = NULL,
  keys = c("S1 read1", "S2 read3", "S3 read4"),
  snp_label = "20 bp from TSS", window_name = "TSS window", title = "Custom title",
  loops = TRUE, domains = TRUE, ctcf = TRUE, cre_bands = TRUE,
  bands = data.frame(start = 89L, end = 105L, label = "cCRE1", color = "orange"),
  rao_dir = "fixture annotations")
e$capture <- list()
custom <- do.call(e$plot_snp_genotype_molecules, explicit)
custom_capture <- e$capture
stopifnot(identical(custom$region, region), identical(custom$assignments$RID, c("r1", "r3", "r4")),
  custom$n_excluded == 0L, is.null(custom_capture$loaded_window),
  identical(custom_capture$rao_dir, "fixture annotations"),
  identical(custom_capture$renderer$options$rao_tracks, c("loops", "domains", "ctcf")),
  identical(custom_capture$renderer$options$title, "Custom title"),
  sum(custom_capture$renderer$options$intervals$values == "cCRE1") == 16L,
  grepl("20 bp from TSS", custom_capture$renderer$options$subtitle, fixed = TRUE))

# New explicit file/title overrides also work with the existing coordinate input.
overrides <- modifyList(snp, list(file = file.path(out, "override.pdf"), title = "Override",
  window_name = "Custom SNP window", snp_label = "Custom SNP label"))
override <- do.call(e$plot_snp_genotype_molecules, overrides)
stopifnot(override$file == overrides$file, e$capture$renderer$options$title == "Override")
bad <- try(do.call(e$plot_snp_genotype_molecules, c(explicit, list(pos = 100L))), silent = TRUE)
stopifnot(inherits(bad, "try-error"), grepl("either region", as.character(bad)))

cat("PASS: SNP defaults, explicit window/read selection, optional tracks and renderer delegation.\n")
