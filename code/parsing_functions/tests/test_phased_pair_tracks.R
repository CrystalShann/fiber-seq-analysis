# Render the phased-pair wrapper with the shared footprint color scale.
# All output goes to the supplied scratch directory, or a temporary directory.
suppressPackageStartupMessages(library(ggplot2))
source("code/clustering_methods/Leiden_Manhattan/leiden_manhattan_plots.r")
expressions <- parse("code/co-accessibility/LCL/allele_specific_co_access/hap_sele_access_plots.r")
for (expr in expressions) {
  if (is.call(expr) && identical(expr[[1]], as.name("=")) && is.symbol(expr[[2]]) &&
      as.character(expr[[2]]) %in% c("plot_phased_pair_tracks", "pair_allele_colors")) eval(expr)
}
args <- commandArgs(TRUE)
out <- if (length(args)) args[1] else tempfile("phased-pair-check-")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
region <- data.frame(chr = "chr1", start = 99L, end = 300L, analysis_start = 100L,
  analysis_end = 300L, width = 201L, region_type = "snp", focal_pos = 200L,
  focal_snp = "rsTest", ref = "A", alt = "G", annotation = "Phased pair fixture")
reads <- data.frame(RID = paste0("r", 1:4), start = 100L, end = 300L,
  sample_name = c("S1_run", "S1_run", "S2_run", "S2_run"),
  allele_group = factor(c("REF-A", "ALT-G", "REF-A", "ALT-G"), levels = c("REF-A", "ALT-G")))
tracks <- c("m6A", LCL_FOOTPRINT_TRACKS)
records <- expand.grid(RID = reads$RID, track = tracks, stringsAsFactors = FALSE)
records$start <- c(279L, 120L, 150L, 180L, 210L)[match(records$track, tracks)]
records$end <- c(280L, 260L, 170L, 210L, 270L)[match(records$track, tracks)]
pair <- list(cre1_start = 130L, cre1_end = 170L, cre2_start = 220L, cre2_end = 260L,
  CRE1 = "CRE1.PLS", CRE2 = "CRE2.dELS")
alleles <- c("REF-A" = "#117733", "ALT-G" = "#CC6677")
samples <- c(S1 = "#332288", S2 = "#DDCC77")
figure <- plot_phased_pair_tracks(list(region = region, assignments = reads), records, pair,
  group_colors = alleles, sample_colors = samples)
for (name in c("m6a", "footprints")) {
  p <- figure$panels[[name]]
  invisible(ggplotGrob(p)) # Exercise grob creation, where invalid colors fail.
  fill <- ggplot_build(p)$plot$scales$get_scales("fill")
  stopifnot(identical(unname(fill$map(paste0("bar:", names(alleles)))), unname(alleles)),
    identical(unname(fill$map(paste0("bar:", names(samples)))), unname(samples)))
  if (name == "m6a") stopifnot(fill$map("track:m6A") == "#800080") else {
    stopifnot(fill$map("track:ft_nuc_130-160bp") == "#4d4d4d",
      identical(unname(fill$map(paste0("track:", LCL_FOOTPRINT_TRACKS[-1]))), TF_FOOTPRINT_COLORS))
  }
}
stopifnot(identical(attr(figure$panels$m6a, "footprint_data")$reads$RID,
  attr(figure$panels$footprints, "footprint_data")$reads$RID))
ggsave(file.path(out, "phased_pair_tracks.png"), figure$panels$combined,
  width = 10, height = figure$height, dpi = 100, bg = "white")
cat("PASS: phased-pair panels render with matching read order and track/allele/sample colors.\n")
