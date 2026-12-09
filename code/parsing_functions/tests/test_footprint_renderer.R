# Run from the repository root; all generated figures go to the supplied scratch
# directory (or a temporary directory). No production data or outputs are touched.
args <- commandArgs(TRUE)
out <- if (length(args)) args[1] else tempfile("footprint-renderer-")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
source("code/parsing_functions/parsing_footprints_functions.r")
source("code/parsing_functions/plotting_functions.r")
build <- function(p) invisible(ggplot2::ggplot_build(p))
data <- function(p) attr(p, "footprint_data")

reads <- data.frame(RID = c("b", "a", "c"), start = c(100, 110, 140),
  end = c(300, 290, 280), cluster = factor(c("cluster2", "cluster1", "cluster1")),
  sample_name = c("S1_run", "S2_run", "S1_run"))
records <- data.frame(RID = c("a", "b", "a", "c"), start = c(120, 160, 200, 240),
  end = c(150, 180, 225, 255),
  track = c("ft_nuc_130-160bp", "FiberHMM_10-30bp", "FiberHMM_40-60bp", "FiberHMM_60-80bp"))
region <- list(chr = "chr1", analysis_start = 100, analysis_end = 300,
  region_type = "promoter", tss = 200, strand = "+", annotation = "Fixture")
sample_colors <- c(S1 = "#009E73", S2 = "#0072B2")

for (strand in c("+", "-")) {
  region$strand <- strand
  p <- plot_smf_reads(list(assignments = reads, region = region), records, sample_colors)
  d <- data(p)
  stopifnot(identical(d$reads$RID, c("a", "c", "b")),
    identical(d$features$fill, c("#4d4d4d", TF_FOOTPRINT_COLORS)))
  if (strand == "+") stopifnot(identical(d$features$left, records$start + .5 - 200)) else
    stopifnot(identical(d$features$left, 200 - records$end - .5))
  build(p)
  ggplot2::ggsave(file.path(out, paste0("strand_", if (strand == "+") "plus" else "minus", ".png")),
    p, width = 8, height = 4, dpi = 100)
}

# Class factor levels preserve the TF colors even when a class is absent.
custom <- records
custom$track <- factor(c("nucleosome", "TF A", "TF B", "TF C"),
  levels = c("nucleosome", "TF A", "TF B", "TF C", "TF D", "TF E"))
custom$track_type <- c("nucleosome", "TF", "TF", "TF")
p <- plot_smf_reads(reads, custom, region = region, coordinates = "genomic", group_col = NULL)
q <- plot_smf_reads(reads, custom[3:4, ], region = region, coordinates = "genomic", group_col = NULL)
stopifnot(identical(data(p)$colors, data(q)$colors), length(unique(data(p)$colors)) == 6L)
build(p); build(q)
q <- plot_smf_reads(reads, custom, region = region, coordinates = "genomic",
  track_order = rev(levels(custom$track)))
stopifnot(identical(data(p)$colors, data(q)$colors[names(data(p)$colors)]))
build(q)
custom$track <- factor(c("protected DNA", "TF A", "TF B", "TF C"))
p <- plot_smf_reads(reads, custom, region = region, coordinates = "genomic", group_col = "sample_name")
stopifnot(data(p)$colors["protected DNA"] == "#4d4d4d")
build(p)

# Optional types, an unclassified TF track, and no intervals are all valid.
for (type in c("TF", "nucleosome", "FIRE")) {
  p <- plot_smf_reads(reads, custom, region = region, coordinates = "genomic", track_types = type)
  stopifnot(all(data(p)$features$track_type == type))
  build(p)
}
p <- plot_smf_reads(reads, records[, c("RID", "start", "end")], region = region, coordinates = "genomic")
stopifnot(identical(unique(data(p)$features$track), "TF")); build(p)
p <- plot_smf_reads(reads, records[FALSE, ], region = region, coordinates = "genomic")
stopifnot(nrow(data(p)$features) == 0L); build(p)
p <- plot_smf_reads(reads, records, region = region, coordinates = "genomic", show_RIDs = TRUE)
stopifnot(p$coordinates$clip == "off"); build(p)

region$strand <- "+"; region$focal_pos <- 180; region$focal_snp <- "rsTest"
for (mode in c("genomic", "tss", "snp", "center")) {
  p <- plot_smf_reads(reads, records, region = region, coordinates = mode)
  origin <- switch(mode, genomic = 0, tss = 200, snp = 180, center = 200)
  stopifnot(identical(data(p)$features$left, records$start + .5 - origin))
  build(p)
}

# Precomputed Pol II edges must not get another BED conversion or TSS offset.
edges <- records
edges$start <- edges$start - 200 - .5; edges$end <- edges$end - 200 + .5
window <- data.frame(chrom = "TSS", start = 0, end = 0, window_start = -100, window_end = 100)
p <- plot_smf_reads(reads[, c("RID", "cluster")], edges, region = window,
  coordinates = "identity", interval_coordinates = "edges", read_order = rev(reads$RID),
  bar_cols = "cluster", right_bar_cols = "cluster", bar_palette = cluster_id_palette(levels(reads$cluster)))
stopifnot(identical(data(p)$features$left, edges$start), identical(data(p)$reads$RID, rev(reads$RID)))
build(p)

# Loader adapters retain only the TF calls already selected by that loader and
# keep arbitrary nucleosome labels rather than imposing a 130-160 bp class.
res <- list(
  fire = data.frame(RID = "a", start = 120, end = 180, class = "FIRE"),
  nucs = data.frame(RID = "b", start = 150, end = 260, class = "nucleosome >100 bp"),
  fps = data.frame(RID = c("a", "c"), start = c(130, 200), end = c(150, 220), class = c("A", "B")),
  fps_infire = data.frame(RID = "a", start = 130, end = 150, class = factor("A", levels = c("A", "B"))),
  size_levels = c("A", "B"))
r <- region_footprint_records(res)
stopifnot(nrow(r) == 3L, sum(r$track_type == "TF") == 1L,
  "nucleosome >100 bp" %in% levels(r$class), "B" %in% levels(r$class))
p <- plot_smf_reads(reads, r, region = region, coordinates = "genomic")
stopifnot(data(p)$colors["nucleosome >100 bp"] == "#4d4d4d")
build(p)
res$fps_infire <- res$fps_infire[FALSE, ]
stopifnot(!any(region_footprint_records(res)$track_type == "TF"))

# Invalid metadata should fail before drawing, rather than silently losing calls.
fails <- function(expr) inherits(tryCatch(force(expr), error = identity), "error")
stopifnot(fails(plot_smf_reads(rbind(reads, reads[1, ]), records, region = region)),
  fails(plot_smf_reads(reads, records, region = region, read_order = "a")),
  fails(plot_smf_reads(reads, records, region = region, group_col = "missing")))
cat("All shared footprint renderer checks passed; figures in", normalizePath(out), "\n")
