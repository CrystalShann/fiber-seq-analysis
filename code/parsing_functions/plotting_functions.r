# Single shared renderer for genomic and anchor-relative molecule footprints.
# records: RID, start, end, track (or class), optional track_type. Arbitrary
# TF classes are accepted unchanged; binning and biological filters belong to
# the loader. Track types are linker, FIRE, nucleosome, TF and m6A.
TF_FOOTPRINT_COLORS <- c("#fdae6b", "#f16913", "#a63603")

# Named palettes are compatibility presets, not a whitelist of plotted classes.
LCL_TRACK_COLORS <- c(m6A = "#800080", "ft_nuc_130-160bp" = "#4d4d4d",
  "FiberHMM_10-30bp" = TF_FOOTPRINT_COLORS[1], "FiberHMM_40-60bp" = TF_FOOTPRINT_COLORS[2],
  "FiberHMM_60-80bp" = TF_FOOTPRINT_COLORS[3])
LCL_TRACK_LABELS <- c(m6A = "m6A", "ft_nuc_130-160bp" = "nucleosome footprint (130-160 bp)",
  "FiberHMM_10-30bp" = "TF footprint 10-30 bp", "FiberHMM_40-60bp" = "TF footprint 40-60 bp",
  "FiberHMM_60-80bp" = "TF footprint 60-80 bp")
MOLECULE_TRACK_COLORS <- c("linker (non-FIRE MSP)" = "darkgray", "FIRE element" = "#FF8C00",
  "nucleosome 130-160 bp" = "#4d4d4d", "TF footprint 10-30 bp" = TF_FOOTPRINT_COLORS[1],
  "TF footprint 30-60 bp" = TF_FOOTPRINT_COLORS[2], "TF footprint 60-80 bp" = TF_FOOTPRINT_COLORS[3])

footprint_track_type <- function(track) {
  x <- tolower(as.character(track))
  ifelse(grepl("nucleosome|(^|_)nuc($|_)", x), "nucleosome",
    ifelse(grepl("linker", x), "linker",
      ifelse(x %in% c("fire", "fire element"), "FIRE",
        ifelse(x == "m6a", "m6A", "TF"))))
}

# Factor levels or track_order define a stable palette even when a subset has
# no intervals from some classes. Named overrides can also be reused across plots.
footprint_palette <- function(tracks, types = footprint_track_type(tracks), colors = NULL) {
  stopifnot(length(tracks) == length(types), !anyDuplicated(tracks))
  base <- c(linker = "darkgray", FIRE = "#FF8C00", nucleosome = "#4d4d4d", m6A = "#800080")
  out <- stats::setNames(unname(base[types]), tracks)
  tf <- which(types == "TF")
  if (length(tf)) out[tf] <- if (length(tf) <= 3L) TF_FOOTPRINT_COLORS[seq_along(tf)] else
    grDevices::colorRampPalette(TF_FOOTPRINT_COLORS)(length(tf))
  presets <- c(LCL_TRACK_COLORS, MOLECULE_TRACK_COLORS)
  known <- intersect(names(out), names(presets))
  out[known] <- presets[known]
  if (!is.null(colors)) {
    if (is.null(names(colors)) || anyDuplicated(names(colors))) stop("track_colors must be uniquely named")
    known <- intersect(names(out), names(colors))
    out[known] <- colors[known]
  }
  if (anyNA(out)) stop("Unknown track_type; use linker, FIRE, nucleosome, TF or m6A")
  out
}

# region may be a Leiden region or a window with window_start/window_end.
# auto preserves the entropy report's TSS/SNP/center choice. identity accepts
# coordinates already transformed by a loader (including rectangle edges).
footprint_coordinates <- function(region, coordinates) {
  lo <- if (!is.null(region$window_start)) region$window_start else
    if (!is.null(region$analysis_start)) region$analysis_start else region$start
  hi <- if (!is.null(region$window_end)) region$window_end else
    if (!is.null(region$analysis_end)) region$analysis_end else region$end
  if (length(lo) != 1L || length(hi) != 1L || !is.finite(lo) || !is.finite(hi) || hi <= lo)
    stop("region must specify one finite, increasing plotting window")
  chr <- if (!is.null(region$chr)) region$chr else region$chrom
  if (coordinates == "auto") return(plot_anchor(region))
  origin <- 0
  direction <- 1
  label <- paste(chr, "position (bp)")
  if (coordinates == "tss") {
    origin <- region$tss
    if (!isTRUE(region$strand %in% c("+", "-"))) stop("TSS coordinates require strand '+' or '-'")
    direction <- if (region$strand == "-") -1 else 1
    label <- "Position relative to TSS (bp); upstream < 0"
  } else if (coordinates == "snp") {
    origin <- region$focal_pos
    label <- paste0("Position relative to ", if (is.null(region$focal_snp)) "focal SNP" else region$focal_snp, " (bp)")
  } else if (coordinates == "center") {
    origin <- floor(mean(c(lo, hi)))
    label <- "Position relative to region center (bp)"
  }
  if (length(origin) != 1L || !is.finite(origin)) stop("Requested coordinate anchor is missing")
  bounds <- sort(direction * (c(lo, hi) - origin))
  list(anchor = origin, direction = direction, left = bounds[1], right = bounds[2], x_label = label)
}

# One row per molecule, rectangles for every supplied interval. result is either
# a Leiden result (assignments + region) or a read data.frame with region supplied.
# BED intervals are 0-based half-open; read start/end and anchors are 1-based.
# interval_coordinates='edges' takes already prepared rectangle edges unchanged
# before the coordinate transform. No size/score/FIRE-containment filtering occurs.
# tracks/track_types optionally select classes/types; NULL keeps all supplied.
# group_col=NULL gives one panel. read_order controls rows; the Leiden default
# sorts by cluster/start/RID, while data.frame inputs retain their supplied order.
# bar_cols/right_bar_cols select read metadata columns; character() disables bars.
plot_smf_reads <- function(result, records, sample_colors = NULL, tracks = NULL,
                          include_haplotype = FALSE, track_colors = NULL,
                          track_labels = NULL, sample_label_column = NULL,
                          region = NULL, coordinates = c("auto", "genomic", "tss", "snp", "center", "identity"),
                          interval_coordinates = c("bed", "edges"),
                          group_col = "cluster", group_labels = NULL, read_order = NULL,
                          track_types = NULL, track_order = NULL,
                          bar_cols = NULL, right_bar_cols = character(), bar_palette = NULL,
                          legend_extra = NULL, title = NULL, subtitle = NULL,
                          breaks = NULL, markers = NULL, theme_overrides = list(),
                          show_RIDs = FALSE, backbone = TRUE, legend_drop = TRUE,
                          legend_title = NULL) {
  coordinates <- match.arg(coordinates)
  interval_coordinates <- match.arg(interval_coordinates)
  prefix <- function(kind, values) if (length(values)) paste0(kind, values) else character()
  leiden <- !is.data.frame(result)
  reads <- as.data.frame(if (leiden) result$assignments else result)
  if (is.null(region) && leiden) region <- result$region
  if (is.null(region)) stop("Supply region or result$region")
  anchor <- footprint_coordinates(region, coordinates)
  transform_pos <- function(x) anchor$direction * (x - anchor$anchor)
  if (!"RID" %in% names(reads) || anyNA(reads$RID) || anyDuplicated(reads$RID))
    stop("Read rows require unique, non-missing RID values")
  reads$RID <- as.character(reads$RID)
  if (!nrow(reads)) stop("No molecules to plot")
  if (!is.null(group_col) && !group_col %in% names(reads)) {
    if (missing(group_col)) group_col <- NULL else stop("Missing grouping column: ", group_col)
  }
  reads$.group <- if (is.null(group_col)) factor(rep("All reads", nrow(reads))) else reads[[group_col]]
  if (anyNA(reads$.group)) stop("Grouping values cannot be missing")
  if (!is.factor(reads$.group)) reads$.group <- factor(reads$.group, levels = unique(reads$.group))
  if (!is.null(read_order)) {
    if (anyDuplicated(read_order) || !setequal(read_order, reads$RID)) stop("read_order must contain every displayed RID once")
    reads <- reads[match(read_order, reads$RID), , drop = FALSE]
  } else if (leiden) {
    reads <- reads[order(reads$.group, if ("start" %in% names(reads)) reads$start else seq_len(nrow(reads)), reads$RID), , drop = FALSE]
  }
  reads$row <- as.integer(ave(seq_len(nrow(reads)), reads$.group, FUN = seq_along))
  have_spans <- all(c("start", "end") %in% names(reads))
  reads$left <- if (have_spans) pmax(pmin(transform_pos(reads$start), transform_pos(reads$end)), anchor$left) else anchor$left
  reads$right <- if (have_spans) pmin(pmax(transform_pos(reads$start), transform_pos(reads$end)), anchor$right) else anchor$right

  features <- as.data.frame(records)
  if (!all(c("RID", "start", "end") %in% names(features))) stop("records require RID, start, end")
  if (!"track" %in% names(features)) features$track <- if ("class" %in% names(features)) features$class else rep("TF", nrow(features))
  if (anyNA(features$track) || any(!nzchar(as.character(features$track)))) stop("Footprint classes must be non-missing labels")
  levels_all <- if (is.factor(features$track)) levels(features$track) else unique(as.character(features$track))
  if (!"track_type" %in% names(features)) features$track_type <- footprint_track_type(features$track)
  if (anyNA(features$track_type) || any(!features$track_type %in% c("linker", "FIRE", "nucleosome", "TF", "m6A")))
    stop("Invalid track_type")
  types <- stats::setNames(footprint_track_type(levels_all), levels_all)
  type_pairs <- unique(features[, c("track", "track_type"), drop = FALSE])
  if (anyDuplicated(as.character(type_pairs$track))) stop("Each track label must have one track_type")
  types[as.character(type_pairs$track)] <- as.character(type_pairs$track_type)
  if (!is.null(tracks)) levels_all <- levels_all[levels_all %in% tracks]
  if (!is.null(track_types)) levels_all <- levels_all[types[levels_all] %in% track_types]
  colors <- footprint_palette(levels_all, types[levels_all], track_colors)
  if (is.null(track_order)) track_order <- levels_all[order(match(types[levels_all], c("linker", "FIRE", "nucleosome", "TF", "m6A")))]
  if (anyDuplicated(track_order) || !all(levels_all %in% track_order)) stop("track_order must include every selected class once")
  levels_all <- track_order[track_order %in% levels_all]
  colors <- colors[levels_all]
  labels <- stats::setNames(levels_all, levels_all)
  known <- intersect(levels_all, names(LCL_TRACK_LABELS))
  labels[known] <- LCL_TRACK_LABELS[known]
  if (!is.null(track_labels)) {
    known <- intersect(levels_all, names(track_labels)); labels[known] <- track_labels[known]
  }
  features <- features[features$track %in% levels_all & features$RID %in% reads$RID, , drop = FALSE]
  features <- features[order(match(features$track, levels_all)), , drop = FALSE]
  ix <- match(features$RID, reads$RID)
  features$row <- reads$row[ix]; features$.group <- reads$.group[ix]
  left <- transform_pos(features$start + if (interval_coordinates == "bed") 1 else 0)
  right <- transform_pos(features$end)
  pad <- if (interval_coordinates == "bed") 0.5 else 0
  features$left <- pmax(pmin(left, right) - pad, anchor$left - pad)
  features$right <- pmin(pmax(left, right) + pad, anchor$right + pad)
  features <- features[is.finite(features$left) & is.finite(features$right) & features$right > features$left, , drop = FALSE]
  features$.fill <- prefix("track:", features$track)
  features$fill <- unname(colors[as.character(features$track)])

  # Preserve the entropy report's default cluster/sample/allele bars and spacing.
  default_bars <- is.null(bar_cols) && leiden
  if (default_bars) {
    reads$.cluster_bar <- as.character(reads$.group)
    bar_cols <- if (is.null(group_col)) character() else ".cluster_bar"
    bar_palette <- c(bar_palette, cluster_id_palette(levels(reads$.group)))
    if (!is.null(sample_colors)) {
      reads$.sample_bar <- if (is.null(sample_label_column)) sub("_.*$", "", reads$sample_name) else as.character(reads[[sample_label_column]])
      bar_cols <- c(bar_cols, ".sample_bar"); bar_palette <- c(bar_palette, sample_colors)
      legend_extra <- c(legend_extra, names(sample_colors))
    }
    if (include_haplotype) {
      focal <- identical(region$region_type, "top_asfire_het")
      allele_colors <- if (focal) fiberseq_category_palette(result$allele_display_levels) else LCL_HAPLOTYPE_COLORS
      reads$.allele_bar <- if (focal) as.character(reads$allele_display) else if ("haplotype" %in% names(reads)) as.character(reads$haplotype) else rep("pooled", nrow(reads))
      bar_cols <- c(".allele_bar", bar_cols); bar_palette <- c(bar_palette, allele_colors)
      legend_extra <- c(legend_extra, names(allele_colors))
    }
  }
  if (is.null(bar_cols)) bar_cols <- character()
  if (is.null(bar_palette)) bar_palette <- character()
  bar_palette <- bar_palette[!duplicated(names(bar_palette))]
  width <- max(1, anchor$right - anchor$left)
  make_bars <- function(cols, right = FALSE) {
    if (!length(cols)) return(NULL)
    if (!all(cols %in% names(reads))) stop("Unknown bar column")
    do.call(rbind, lapply(seq_along(cols), function(i) {
      values <- as.character(reads[[cols[i]]])
      if (anyNA(values) || any(!values %in% names(bar_palette))) stop("Missing colors for bar column ", cols[i])
      if (default_bars && !right) {
        x <- anchor$left - (0.04 + 0.035 * (length(cols) - i)) * width; bw <- 0.025 * width
      } else {
        bw <- 0.022 * width
        x <- if (right) anchor$right + 0.006 * width + (i - 1) * 0.028 * width else
          anchor$left - 0.006 * width - (i - 1) * 0.028 * width - bw
      }
      data.frame(.group = reads$.group, row = reads$row, left = x, right = x + bw, .fill = paste0("bar:", values))
    }))
  }
  bars <- rbind(make_bars(bar_cols), make_bars(right_bar_cols, TRUE))
  xleft <- anchor$left - if (default_bars) (if (include_haplotype) 0.12 else 0.085) * width else
    if (length(bar_cols) || (coordinates == "identity" && !is.null(region$window_start)))
      (length(bar_cols) * 0.028 + 0.006) * width else 0
  xright <- anchor$right + if (length(right_bar_cols)) (length(right_bar_cols) * 0.028 + 0.006) * width else if (leiden) 0.5 else 0
  if (is.null(breaks)) breaks <- pretty(c(anchor$left, anchor$right), n = if (leiden) 6 else 5)
  breaks <- breaks[breaks >= anchor$left & breaks <= anchor$right]
  if (is.null(markers)) markers <- if (coordinates %in% c("auto", "tss", "snp", "center")) 0 else
    if (!is.null(region$window_start)) unique(transform_pos(c(region$start, region$end))) else numeric()
  counts <- table(reads$.group)
  if (is.null(group_labels)) group_labels <- stats::setNames(paste0(names(counts), " (n=", as.integer(counts), ")"), names(counts))
  color_values <- c(stats::setNames(colors, prefix("track:", names(colors))), stats::setNames(bar_palette, prefix("bar:", names(bar_palette))))
  shown <- if (legend_drop) levels_all[levels_all %in% features$track] else levels_all
  legend_breaks <- c(prefix("track:", shown), prefix("bar:", legend_extra))
  legend_labels <- c(unname(labels[shown]), legend_extra)
  p <- ggplot2::ggplot()
  if (backbone) p <- p + ggplot2::geom_segment(data = reads, ggplot2::aes(x = left, xend = right, y = row, yend = row), color = "grey80", linewidth = 0.25)
  p <- p + ggplot2::geom_rect(data = features, ggplot2::aes(xmin = left, xmax = right, ymin = row - 0.45, ymax = row + 0.45, fill = .fill))
  if (!is.null(bars) && nrow(bars)) p <- p + ggplot2::geom_rect(data = bars, ggplot2::aes(xmin = left, xmax = right, ymin = row - 0.5, ymax = row + 0.5, fill = .fill))
  if (length(markers)) p <- p + ggplot2::geom_vline(xintercept = markers, linetype = "dashed", color = "grey40", linewidth = 0.3)
  if (!is.null(group_col)) p <- p + ggplot2::facet_grid(.group ~ ., scales = "free_y", space = "free_y", labeller = ggplot2::as_labeller(group_labels))
  if (is.null(title) && leiden) title <- paste(c(region$annotation, result$group_id), collapse = " | ")
  p <- p + ggplot2::scale_fill_manual(values = color_values, breaks = legend_breaks, labels = legend_labels, name = legend_title, drop = legend_drop) +
    ggplot2::scale_x_continuous(breaks = breaks, labels = if (coordinates == "genomic") scales::comma else ggplot2::waiver()) +
    ggplot2::scale_y_reverse(expand = ggplot2::expansion(add = 0.6)) +
    ggplot2::coord_cartesian(xlim = c(xleft, xright), expand = FALSE,
      clip = if (show_RIDs) "off" else "on") +
    ggplot2::labs(x = anchor$x_label, y = "SMF reads", title = title, subtitle = subtitle) +
    ggplot2::guides(fill = ggplot2::guide_legend(ncol = 4, byrow = TRUE)) +
    cowplot::theme_cowplot(font_size = 10) +
    ggplot2::theme(axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank(),
      axis.line.y = ggplot2::element_blank(), strip.text.y = ggplot2::element_text(angle = 0),
      panel.spacing.y = grid::unit(2, "mm"), legend.position = "bottom",
      legend.text = ggplot2::element_text(size = 8), legend.key.size = grid::unit(3, "mm"))
  if (show_RIDs) p <- p +
    ggplot2::geom_text(data = reads, ggplot2::aes(x = xleft, y = row, label = RID), hjust = 1.1, size = 2) +
    ggplot2::theme(plot.margin = ggplot2::margin(5.5, 5.5, 5.5, max(40, 3 * max(nchar(reads$RID)))))
  if (length(theme_overrides)) p <- p + do.call(ggplot2::theme, theme_overrides)
  attr(p, "footprint_data") <- list(reads = reads, features = features, colors = colors, anchor = anchor)
  p
}


feature_colors <- function(tracks, colors = LCL_TRACK_COLORS) {
  stopifnot(all(tracks %in% names(colors)))
  colors[tracks]
}

# ---------------------------------------------------------------------------
# Lay out reads and their intervals for plot_smf_reads(): reads are ordered by
# cluster, start and RID and numbered within their cluster, and reads and
# intervals get anchor-relative left / right ends clipped to the window
# (intervals widened by 0.5 bp on each side so 1-bp calls stay visible).
#
# Inputs:
#   result              - clustering result: assignments (RID, cluster, start,
#                         end, sample_name, optional haplotype) and region
#   records             - per-read intervals with RID, start (0-based BED),
#                         end; intervals of reads not in assignments dropped
#   sample_colors       - colours named by sample label; every read's label
#                         must be present
#   sample_label_column - optional assignments column with sample labels
#                         (default: sample_name up to its first "_")
# Output:
#   list(reads = assignments plus row, sample_label, haplotype ("pooled" if
#   absent), left, right; features = records plus row, cluster, left, right;
#   anchor = plot_anchor() of the region; region)
# ---------------------------------------------------------------------------
prepare_read_tracks <- function(result, records, sample_colors, sample_label_column = NULL) {
  anchor <- plot_anchor(result$region)
  reads <- result$assignments
  reads <- reads[order(reads$cluster, reads$start, reads$RID), , drop = FALSE]
  reads$row <- as.integer(ave(seq_len(nrow(reads)), reads$cluster, FUN = seq_along))
  reads$sample_label <- if (is.null(sample_label_column)) sub("_.*$", "", reads$sample_name) else
    reads[[sample_label_column]]
  stopifnot(length(reads$sample_label) == nrow(reads))
  stopifnot(all(reads$sample_label %in% names(sample_colors)))
  if (!"haplotype" %in% names(reads)) reads$haplotype <- "pooled"
  relative_start <- plot_positions(reads$start, result$region)
  relative_end <- plot_positions(reads$end, result$region)
  reads$left <- pmax(pmin(relative_start, relative_end), anchor$left)
  reads$right <- pmin(pmax(relative_start, relative_end), anchor$right)
  matched <- match(records$RID, reads$RID)
  records <- records[!is.na(matched), , drop = FALSE]
  matched <- matched[!is.na(matched)]
  records$row <- reads$row[matched]
  records$cluster <- reads$cluster[matched]
  relative_start <- plot_positions(records$start + 1L, result$region)
  relative_end <- plot_positions(records$end, result$region)
  records$left <- pmax(pmin(relative_start, relative_end) - 0.5, anchor$left - 0.5)
  records$right <- pmin(pmax(relative_start, relative_end) + 0.5, anchor$right + 0.5)
  list(reads = reads, features = records, anchor = anchor, region = result$region)
}



# Shared plotting palettes
LEIDEN_CLUSTER_COLORS <- c(
  "dodgerblue2", "#E31A1C", "green4", "#6A3D9A", "#FF7F00", "black", "gold1",
  "skyblue2", "#FB9A99", "palegreen2", "#CAB2D6", "#FDBF6F", "gray70", "khaki2",
  "maroon", "orchid1", "deeppink1", "blue1", "steelblue4", "darkturquoise",
  "green1", "yellow4", "yellow3", "darkorange4", "brown"
)

# timepoint colours (sequential, as in the spearman notebook)
LEIDEN_TIMEPOINT_COLORS <- c("LPS_0" = "#bdbdbd", "LPS_5" = "#6baed6",
                             "LPS_10" = "#2171b5", "LPS_15" = "#08306b")

# ENCODE SCREEN cCRE colours, named by CCRE_CLASSES
# (parsing_footprints_functions.r) plus the tested-region row of the
# FIRE-frequency interval tracks. The cCRE panel of plot_region_panels() and
# the molecule panels of 05_vis_fire_freq.Rmd share these values; classes
# outside this palette are drawn black.
CCRE_COLORS <- c(PLS = "#FF0000", pELS = "#FFA700", dELS = "#FFCD00",
                 "CA-H3K4me3" = "#FFAAAA", "CA-CTCF" = "#00B0F0", "CA-TF" = "#BE28E5",
                 CA = "#06DA93", TF = "#D876EC", "tested FIRE region" = "black")

# ---------------------------------------------------------------------------
# Colour each cluster level by its position: the first level gets the first
# LEIDEN_CLUSTER_COLORS colour, and so on. More than 25 levels are
# interpolated along the palette with colorRampPalette.
#
# Inputs:
#   levels - cluster labels, in display order
# Output:
#   named character vector of colours, names = levels
# ---------------------------------------------------------------------------
cluster_palette <- function(levels) {
  n <- length(levels)
  cols <- if (n <= length(LEIDEN_CLUSTER_COLORS)) {
    LEIDEN_CLUSTER_COLORS[seq_len(n)]
  } else {
    grDevices::colorRampPalette(LEIDEN_CLUSTER_COLORS)(n)
  }
  stats::setNames(cols, levels)
}

# ---------------------------------------------------------------------------
# Colour clusters by the number in their label, so "cluster3" always gets the
# third colour even when other clusters are absent. Falls back to position
# (as cluster_palette()) unless every label is "cluster<N>" with N >= 1.
#
# Inputs:
#   levels - cluster labels, e.g. c("cluster1", "cluster2")
# Output:
#   named character vector of colours, names = levels
# ---------------------------------------------------------------------------
cluster_id_palette <- function(levels) {
  idx <- suppressWarnings(as.integer(sub("^cluster", "", levels)))
  if (anyNA(idx) || any(!grepl("^cluster[0-9]+$", levels))) idx <- seq_along(levels)
  cols <- if (max(idx) <= length(LEIDEN_CLUSTER_COLORS)) LEIDEN_CLUSTER_COLORS[idx] else
    grDevices::colorRampPalette(LEIDEN_CLUSTER_COLORS)(max(idx))[idx]
  stats::setNames(cols, levels)
}


# ---------------------------------------------------------------------------
# Look up LEIDEN_TIMEPOINT_COLORS for timepoint labels written as "LPS_5",
# "5 min" or "5": the minutes are extracted and matched to "LPS_<minutes>".
#
# Inputs:
#   x - timepoint labels (character or factor; repeats allowed)
# Output:
#   named character vector of colours, one per unique label in order of
#   appearance, names = the labels as given; stops for a label with no colour
# ---------------------------------------------------------------------------
timepoint_palette <- function(x) {
  labels <- unique(as.character(x))
  minutes <- trimws(sub("min$", "", sub("^LPS_", "", labels)))
  colors <- unname(LEIDEN_TIMEPOINT_COLORS[paste0("LPS_", minutes)])
  unknown <- is.na(labels) | is.na(colors)
  if (any(unknown)) {
    shown <- ifelse(is.na(labels[unknown]), "<NA>", paste0('"', labels[unknown], '"'))
    stop("No LEIDEN_TIMEPOINT_COLORS entry for: ", paste(shown, collapse = ", "), call. = FALSE)
  }
  stats::setNames(colors, labels)
}


# ---------------------------------------------------------------------------
# Shared ggplot theme: a base theme plus optional element overrides.
#
# Inputs:
#   base        - "classic" (theme_classic), "bw" (theme_bw) or "cowplot"
#                 (cowplot::theme_cowplot)
#   base_size   - base font size
#   base_family - font family
#   overrides   - named list of ggplot2::theme() arguments added on top,
#                 e.g. list(legend.position = "bottom")
# Output:
#   ggplot2 theme object
# ---------------------------------------------------------------------------
theme_fiberseq <- function(base = c("classic", "bw", "cowplot"),
                           base_size = 9, base_family = "", overrides = list()) {
  base <- match.arg(base)
  value <- switch(base,
    classic = ggplot2::theme_classic(base_size = base_size, base_family = base_family),
    bw = ggplot2::theme_bw(base_size = base_size, base_family = base_family),
    cowplot = cowplot::theme_cowplot(font_size = base_size, font_family = base_family))
  if (length(overrides)) value <- value + do.call(ggplot2::theme, overrides)
  value
}


# ---------------------------------------------------------------------------
# Save a figure to `path`, creating its folder if needed.
#   draw = NULL : `plot` is a ggplot / patchwork / cowplot object written with
#                 ggplot2::ggsave
#   draw = fn   : for grid graphics (e.g. ComplexHeatmap) that ggsave cannot
#                 write. A PDF device is opened at `path` (must end in .pdf),
#                 draw(plot) and then after_draw(plot) are called, and the
#                 device is closed even if drawing fails
#
# Inputs:
#   plot          - the object to save (passed to draw() in callback mode)
#   path          - output file
#   width, height - figure size in `units` ("in", "cm", "mm" or "px")
#   device        - ggsave device, or in callback mode a PDF device function
#                   (default grDevices::pdf)
#   dpi, bg, limitsize - passed to ggsave (dpi / bg also used for previews)
#   draw          - optional drawing callback, see above
#   after_draw    - optional callback run after draw(), on the same device
#                   (e.g. to decorate a heatmap)
#   preview       - optional list(path, dpi, bg, embed): also render a PNG to
#                   preview$path (a temporary file when NULL) and pass its path
#                   to preview$embed()
#   on_saved      - optional callback called with `path` after saving
#   ...           - extra arguments for ggsave or the PDF device
# Output:
#   `path`, invisibly
# ---------------------------------------------------------------------------
save_figure <- function(plot, path, width, height,
                        device = NULL, units = "in", dpi = 300,
                        bg = NULL, limitsize = TRUE,
                        draw = NULL, after_draw = NULL,
                        preview = NULL, on_saved = NULL, ...) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  # writes one file: the main output, or the PNG preview when preview_image
  render <- function(filename, preview_image = FALSE, image_dpi = dpi, image_bg = bg) {
    if (is.null(draw)) {
      ggplot2::ggsave(filename, plot = plot, width = width, height = height,
        device = if (preview_image) "png" else device, units = units,
        dpi = image_dpi, bg = image_bg, limitsize = limitsize, ...)
    } else {
      stopifnot(is.function(draw))
      # base graphics devices take inches
      inches <- switch(units, "in" = 1, "cm" = 1 / 2.54, "mm" = 1 / 25.4,
                       "px" = 1 / image_dpi, stop("Unsupported units: ", units))
      background <- if (is.null(image_bg)) "white" else image_bg
      if (preview_image) {
        grDevices::png(filename, width = width * inches, height = height * inches,
          units = "in", res = image_dpi, type = "cairo", bg = background)
      } else {
        if (tolower(tools::file_ext(filename)) != "pdf")
          stop("A draw callback requires a PDF output")
        pdf_device <- if (is.null(device)) grDevices::pdf else device
        if (!is.function(pdf_device)) stop("For a draw callback, device must be a function")
        pdf_args <- list(filename, width = width * inches, height = height * inches, ...)
  
        if (!is.null(image_bg)) pdf_args$bg <- image_bg
        do.call(pdf_device, pdf_args)
      }
      opened_device <- grDevices::dev.cur()
      tryCatch({
        draw(plot)
        if (!is.null(after_draw)) after_draw(plot)
      }, finally = grDevices::dev.off(opened_device))
    }
  }
  render(path)
  if (!is.null(preview)) {
    temporary <- is.null(preview$path)
    preview_path <- if (temporary) tempfile(fileext = ".png") else preview$path
    if (temporary) on.exit(unlink(preview_path), add = TRUE)
    dir.create(dirname(preview_path), recursive = TRUE, showWarnings = FALSE)
    render(preview_path, preview_image = TRUE,
      image_dpi = if (is.null(preview$dpi)) dpi else preview$dpi,
      image_bg = if (is.null(preview$bg)) bg else preview$bg)
    if (!is.null(preview$embed)) preview$embed(preview_path)
  }
  if (!is.null(on_saved)) on_saved(path)
  invisible(path)
}


# ---------------------------------------------------------------------------
# Stacked / filled / dodged bar chart of `fill` categories within each `x`
# group. Without `y`, geom_bar counts rows (optionally weighted); with `y`,
# geom_col uses the values in that column.
#
# Inputs:
#   df       - data.frame to plot
#   x, fill  - column names for the bar groups and the stacked categories
#   colors   - fill colours, named by `fill` level
#   y        - optional column of bar heights (e.g. a proportion)
#   weight   - optional count weight column (only used when y is NULL)
#   position - "fill" (scale each bar to 1), "stack" or "dodge"
#   reverse  - reverse the stacking order
#   horizontal - flip to horizontal bars
#   width    - bar width
#   border   - optional list of extra bar arguments, e.g.
#              list(colour = "white", linewidth = 0.2)
#   labels   - list passed to ggplot2::labs(); an optional element
#              `inside = list(min_fraction, accuracy, vjust, color, size)`
#              writes percentage labels (of `y`) inside segments >= min_fraction
#   totals   - optional list(data, x, y, label, style): text drawn at height
#              `y` above each bar from the `label` column of `data`; `style`
#              is a list of extra geom_text arguments
#   scales   - list of ggplot components to add (scales, coords, ...)
#   legend   - extra scale_fill_manual() arguments (name, labels, ...)
#   theme    - optional theme added last
# Output:
#   ggplot object
# ---------------------------------------------------------------------------
plot_stacked_proportion <- function(df, x, fill, colors,
                                    y = NULL, weight = NULL,
                                    position = c("fill", "stack", "dodge"),
                                    reverse = FALSE, horizontal = FALSE,
                                    width = 0.75, border = NULL,
                                    labels = list(), totals = NULL,
                                    scales = list(), legend = list(), theme = NULL) {
  position <- match.arg(position)
  # build aes() from column names; y / weight only when given
  mapping <- ggplot2::aes(x = .data[[x]], fill = .data[[fill]])
  if (!is.null(y)) mapping$y <- ggplot2::aes(y = .data[[y]])$y
  if (!is.null(weight)) mapping$weight <- ggplot2::aes(weight = .data[[weight]])$weight
  placement <- switch(position,
    fill = ggplot2::position_fill(reverse = reverse),
    stack = ggplot2::position_stack(reverse = reverse),
    dodge = ggplot2::position_dodge())
  args <- c(list(width = width, position = placement), border)
  p <- ggplot2::ggplot(df, mapping) +
    do.call(if (is.null(y)) ggplot2::geom_bar else ggplot2::geom_col, args)
  # labels$inside is not a labs() argument; take it out before labs()
  inside <- labels$inside
  labels$inside <- NULL
  if (!is.null(inside)) {
    text <- as.data.frame(df)
    text$.proportion_label <- ifelse(text[[y]] >= inside$min_fraction,
      scales::percent(text[[y]], accuracy = inside$accuracy), "")
    p <- p + ggplot2::geom_text(data = text, ggplot2::aes(label = .proportion_label),
      position = ggplot2::position_stack(vjust = inside$vjust, reverse = reverse),
      color = inside$color, size = inside$size)
  }
  if (!is.null(totals)) {
    text <- as.data.frame(totals$data)
    text$.total_x <- text[[totals$x]]
    text$.total_y <- totals$y
    text$.total_label <- text[[totals$label]]
    p <- p + do.call(ggplot2::geom_text, c(list(data = text,
      mapping = ggplot2::aes(x = .total_x, y = .total_y, label = .total_label),
      inherit.aes = FALSE), totals$style))
  }
  if (horizontal) p <- p + ggplot2::coord_flip()
  p <- p + do.call(ggplot2::scale_fill_manual, c(list(values = colors), legend))
  p <- p + scales + do.call(ggplot2::labs, labels)
  if (!is.null(theme)) p <- p + theme
  p
}


# ---------------------------------------------------------------------------
# Genomic interval track (e.g. cCREs, peaks, tested regions): each interval is
# a rectangle or a horizontal segment on its own row.
#
# Inputs:
#   df             - one row per interval
#   window         - c(start, end) of the x axis
#   fill_col       - optional column coloured by (fill for rect, colour for
#                    segment)
#   highlight      - optional list(start, end, fill, alpha, position): a
#                    background band; position = "under" draws it beneath the
#                    intervals, otherwise on top. Also accepts c(start, end),
#                    a list of rectangles, or a data frame (start/end or xmin/xmax).
#   start_col, end_col - interval coordinate columns
#   row_col        - optional column giving each interval's y row (default 1)
#   geometry       - "rect" or "segment"
#   colors         - optional manual colours for fill_col
#   color_scale    - optional complete ggplot scale (used instead of colors)
#   height         - rectangle height in row units
#   linewidth, lineend - segment style
#   labels         - list passed to ggplot2::labs()
#   scales         - list of ggplot components to add; an element named
#                    `coord` replaces the default coord_cartesian(xlim = window)
#   theme          - optional theme added last
#   clip_intervals - TRUE trims intervals to the window
#   color          - optional fixed outline (rect) / line (segment) colour
# Output:
#   ggplot object
# ---------------------------------------------------------------------------
plot_interval_track <- function(df, window, fill_col = NULL, highlight = NULL,
                                start_col = "start", end_col = "end", row_col = NULL,
                                geometry = c("rect", "segment"),
                                colors = NULL, color_scale = NULL,
                                height = 0.7, linewidth = 1,
                                labels = list(), scales = list(), theme = NULL,
                                clip_intervals = FALSE, color = NULL, lineend = "butt") {
  geometry <- match.arg(geometry)
  # copy the configured columns to fixed internal names
  d <- as.data.frame(df)
  d$.interval_start <- d[[start_col]]
  d$.interval_end <- d[[end_col]]
  d$.interval_row <- if (is.null(row_col)) 1 else d[[row_col]]
  if (clip_intervals) {
    d$.interval_start <- pmax(d$.interval_start, window[1])
    d$.interval_end <- pmin(d$.interval_end, window[2])
  }
  if (geometry == "rect") {
    mapping <- ggplot2::aes(xmin = .interval_start, xmax = .interval_end,
      ymin = .interval_row - height / 2, ymax = .interval_row + height / 2)
    if (!is.null(fill_col)) mapping$fill <- ggplot2::aes(fill = .data[[fill_col]])$fill
    layer <- do.call(ggplot2::geom_rect, c(list(mapping = mapping),
      if (!is.null(color)) list(colour = color)))
  } else {
    mapping <- ggplot2::aes(x = .interval_start, xend = .interval_end,
      y = .interval_row, yend = .interval_row)
    if (!is.null(fill_col)) mapping$colour <- ggplot2::aes(colour = .data[[fill_col]])$colour
    layer <- do.call(ggplot2::geom_segment, c(list(mapping = mapping,
      linewidth = linewidth, lineend = lineend), if (!is.null(color)) list(colour = color)))
  }
  p <- ggplot2::ggplot(d) + layer
  if (!is.null(color_scale)) {
    p <- p + color_scale
  } else if (!is.null(colors)) {
    p <- p + if (geometry == "rect") ggplot2::scale_fill_manual(values = colors) else
      ggplot2::scale_colour_manual(values = colors)
  }
  p <- .fiberseq_add_highlights(p, highlight)
  coordinates <- scales$coord
  scales$coord <- NULL
  if (is.null(coordinates)) coordinates <- ggplot2::coord_cartesian(xlim = window)
  p <- p + scales
  if (!is.null(theme)) p <- p + theme
  p + do.call(ggplot2::labs, labels) + coordinates
}


# ---------------------------------------------------------------------------
# Profile of a value along the genome per group, e.g. the m6A fraction at
# each position for every timepoint or cluster, drawn as lines, areas,
# columns or ribbons.
#
# Inputs:
#   profile     - long table, one row per group x position
#   window      - optional c(start, end) x limits (coord_cartesian)
#   group_col   - optional column mapped to colour (and fill unless
#                 style = "line")
#   style       - default layers: "line", "area" (area + line), "column" or
#                 "ribbon" (ribbon from 0 + line)
#   x_col, y_col - position and value columns
#   facet_col   - optional column to facet by (one column of panels)
#   facet_layout - "wrap" (unchanged default) or "grid"; facet_scales and
#                  facet_space default to "fixed" (space applies to grid only)
#   series_col  - column defining each separate line (default group_col)
#   colors, fill_colors - optional manual colour / fill values
#   smooth_k    - > 1 replaces y by a centred rolling mean of smooth_k points
#                 within each facet/series; rows left NA at the edges are dropped
#   layers      - optional list of layer specs replacing the style defaults,
#                 each list(geom = "line"|"area"|"col"|"ribbon"|"vline", ...)
#                 where ... are arguments for that geom_*()
#   highlight   - optional list of annotate("rect") arguments (xmin, xmax,
#                 fill, alpha, ...) plus position = "under" to draw the band
#                 beneath the layers instead of on top. Also accepts start/end,
#                 a coordinate pair, a list of rectangles, or a data frame.
#   markers     - optional list of geom_vline() arguments
#   region      - region row, required when coordinates = "relative"
#   coordinates - "genomic", or "relative" to convert x to positions relative
#                 to the region anchor (TSS for promoters) with plot_positions()
#                 from leiden_manhattan_plots.r
#   labels      - list passed to ggplot2::labs()
#   scales      - list of ggplot components to add
#   legend      - extra arguments for the manual colour / fill scales
#   theme       - optional theme added last
#   mapping     - optional aes() replacing the default mapping
# Output:
#   ggplot object
# ---------------------------------------------------------------------------
plot_group_profile <- function(profile, window = NULL, group_col = NULL,
                               style = c("line", "area", "column", "ribbon"),
                               x_col = "pos", y_col = "fraction",
                               facet_col = NULL, series_col = group_col,
                               colors = NULL, fill_colors = NULL, smooth_k = 1L,
                               layers = NULL, highlight = NULL, markers = NULL,
                               region = NULL, coordinates = c("genomic", "relative"),
                               labels = list(), scales = list(), legend = list(),
                               theme = NULL, mapping = NULL,
                               facet_layout = c("wrap", "grid"),
                               facet_scales = "fixed", facet_space = "fixed") {
  style <- match.arg(style)
  coordinates <- match.arg(coordinates)
  facet_layout <- match.arg(facet_layout)
  d <- as.data.frame(profile)
  if (coordinates == "relative") {
    stopifnot(!is.null(region))
    d[[x_col]] <- plot_positions(d[[x_col]], region)
  }
  if (smooth_k > 1L) {
    # Keep input feature order: reversing promoter coordinates must not shift
    # the original rolling-mean bins or alter the treatment of edge NAs.
    groups <- unique(c(facet_col, series_col))
    indices <- if (!length(groups)) list(seq_len(nrow(d))) else
      split(seq_len(nrow(d)), interaction(d[groups], drop = TRUE))
    for (i in indices) d[[y_col]][i] <- as.numeric(stats::filter(
      d[[y_col]][i], rep(1 / smooth_k, smooth_k), sides = 2))
    d <- d[!is.na(d[[y_col]]), , drop = FALSE]
  }
  if (is.null(mapping)) {
    mapping <- ggplot2::aes(x = .data[[x_col]], y = .data[[y_col]])
    if (!is.null(group_col)) mapping$colour <- ggplot2::aes(colour = .data[[group_col]])$colour
    if (!is.null(group_col) && style != "line")
      mapping$fill <- ggplot2::aes(fill = .data[[group_col]])$fill
    if (!is.null(series_col)) mapping$group <- ggplot2::aes(group = .data[[series_col]])$group
  }
  p <- ggplot2::ggplot(d, mapping)
  if (is.null(layers)) {
    layers <- switch(style,
      line = list(list(geom = "line")),
      column = list(list(geom = "col")),
      area = list(list(geom = "area"), list(geom = "line")),
      ribbon = list(list(geom = "ribbon", mapping = ggplot2::aes(ymin = 0,
        ymax = .data[[y_col]])), list(geom = "line")))
  }
  # each spec becomes geom_<geom>(...) with the remaining entries as arguments
  for (spec in layers) {
    geom <- match.arg(spec$geom, c("line", "area", "col", "ribbon", "vline"))
    spec$geom <- NULL
    p <- p + do.call(getExportedValue("ggplot2", paste0("geom_", geom)), spec)
  }
  p <- .fiberseq_add_highlights(p, highlight)
  if (!is.null(markers)) p <- p + do.call(ggplot2::geom_vline, markers)
  if (!is.null(colors)) p <- p + do.call(ggplot2::scale_colour_manual,
    c(list(values = colors), legend))
  if (!is.null(fill_colors)) p <- p + do.call(ggplot2::scale_fill_manual,
    c(list(values = fill_colors), legend))
  if (!is.null(facet_col)) {
    if (facet_layout == "wrap") {
      p <- p + ggplot2::facet_wrap(stats::reformulate(facet_col), ncol = 1,
                                  scales = facet_scales)
    } else {
      p <- .fiberseq_facet(p, facet_col, facet_scales, facet_space)
    }
  }
  p <- p + scales
  if (!is.null(theme)) p <- p + theme
  if (length(labels)) p <- p + do.call(ggplot2::labs, labels)
  if (!is.null(window)) p <- p + ggplot2::coord_cartesian(xlim = window)
  p
}

# Normalize one rectangle, a list of rectangles, or a data frame of rectangles.
# Both start/end and annotate()'s xmin/xmax are accepted. Legacy helper calls
# still default to an overlay; the region builder supplies yellow/0.3/under.
.fiberseq_highlights <- function(highlight, defaults = list()) {
  if (is.null(highlight)) return(list())
  if (is.numeric(highlight)) {
    if (length(highlight) != 2L) stop("highlight must be c(start, end)")
    highlight <- list(start = highlight[1], end = highlight[2])
  }
  regions <- if (is.data.frame(highlight)) {
    lapply(seq_len(nrow(highlight)), function(i) as.list(highlight[i, , drop = FALSE]))
  } else if (is.list(highlight) && any(c("start", "xmin") %in% names(highlight))) {
    list(highlight)
  } else if (is.list(highlight)) {
    highlight
  } else stop("highlight must be a coordinate pair, rectangle list, or data frame")
  lapply(regions, function(h) {
    if (is.numeric(h) && length(h) == 2L) h <- list(start = h[1], end = h[2])
    if (!is.list(h)) stop("each highlight must describe a rectangle")
    for (nm in names(defaults)) if (is.null(h[[nm]])) h[nm] <- defaults[nm]
    if (!is.null(h$start)) { h$xmin <- h$start; h$start <- NULL }
    if (!is.null(h$end)) { h$xmax <- h$end; h$end <- NULL }
    if (is.null(h$xmin) || is.null(h$xmax)) stop("highlight needs start/end or xmin/xmax")
    if (is.null(h$ymin)) h$ymin <- -Inf
    if (is.null(h$ymax)) h$ymax <- Inf
    h
  })
}

.fiberseq_add_highlights <- function(p, highlight) {
  under <- list()
  over <- list()
  for (h in .fiberseq_highlights(highlight)) {
    behind <- identical(h$position, "under")
    h$position <- NULL
    layer <- do.call(ggplot2::annotate, c(list(geom = "rect"), h))
    if (behind) under <- c(under, list(layer)) else over <- c(over, list(layer))
  }
  p$layers <- c(under, p$layers, over)
  p
}

.fiberseq_facet <- function(p, group_col, scales = "free_y", space = "free_y") {
  if (is.null(group_col)) return(p)
  # Build the formula without requiring an attached stats package.
  p + ggplot2::facet_grid(stats::reformulate(".", group_col), scales = scales, space = space)
}

# Merge named display options while preserving explicit NULL overrides.
.fiberseq_options <- function(defaults, options) {
  if (!is.list(options) || (length(options) &&
      (is.null(names(options)) || any(!nzchar(names(options))) || anyDuplicated(names(options)))))
    stop("display options must be a uniquely named list")
  unknown <- setdiff(names(options), names(defaults))
  if (length(unknown)) stop("unknown display option: ", paste(unknown, collapse = ", "))
  defaults[names(options)] <- options
  defaults
}

#' Build stacked region figures from prepared read-level tables.
#'
#' res contains region (chr/start/end), reads (RID/pos/base), rids_df
#' (RID/start/end, arrow_end when arrows are enabled), fire/nucs/fps_infire
#' (RID/start/end/class), pileup (pos/base/frac), size_levels in ascending
#' size order, nuc_label and group_col. Read tables also carry the grouping column
#' and share RID factor levels. Optional fire_peaks contains start/end/logFDR.
#' Preparation and fraction calculations belong to the calling data helpers.
#'
#' Existing positional arguments and defaults retain the original region layout.
#' highlight accepts c(start, end), a list of rectangles, or a data frame, with
#' per-rectangle fill/alpha/position overrides. Defaults: yellow, 0.3, under.
#' peaks_df is chr/start/end/group for separate interval rows, or start/end/tested
#' for a single tested-pair cCRE row. It is supplied explicitly by the caller.
#'
#' Display option lists (defaults shown below in the implementation):
#' profile_options: colour_by (base/group), colors, y_col, linewidth,
#'   facet_scales, facet_space, require_data.
#' read_options: tile_width/tile_height (NULL preserves geom_tile sizing),
#'   backbone_col, arrows, base_colors, require_data.
#' peaks_options: variant (intervals/tested); tested is one row, linewidth 3,
#'   tested #B2182B / other grey55 with the original co-accessibility legend.
#'   intervals is one row per group, CCRE_COLORS by group with no legend
#'   (the y axis names the rows) and black for groups outside the palette.
#' footprint_options: draw_order (NULL draws linker/FIRE, nuc, then TF tracks;
#'   class names override that drawing order), backbone, always,
#'   legend_title, legend_drop, legend_linewidth.
#' theme_options: base, base_size and per-panel overrides named pileup, peaks,
#'   fire_peaks, reads, fire_fiberHMM. Defaults preserve the region themes.
#' heights and y_labels use canonical panel names. panel_names maps canonical
#' names to returned names, in returned-list order; it does not change stacking
#' order or height lookup.
#' @return list(panels = named ggplots, combined = patchwork).
plot_region_panels <- function(res,
                               plot_name = NULL,
                               subtitle = NULL,
                               group_col = res$group_col,
                               peaks_df = NULL,
                               highlight = NULL,
                               fiberHMM_cols = NULL,
                               nucleosome_col = "#4d4d4d",
                               linewidth = 0.5,
                               show_RIDs = FALSE,
                               expand = FALSE,
                               heights = c(pileup = 4, peaks = 3, fire_peaks = 1,
                                           reads = 8, fire_fiberHMM = 8),
                               highlight_fill = "yellow",
                               highlight_alpha = 0.3,
                               highlight_position = c("under", "over"),
                               profile_options = list(),
                               read_options = list(),
                               peaks_options = list(),
                               footprint_options = list(),
                               theme_options = list(),
                               y_labels = c(pileup = "Met. prop.", reads = "SMF reads",
                                            fire_fiberHMM = "FIRE polished FiberHMM"),
                               x_label = res$region$chr,
                               panel_names = c(pileup = "pileup", peaks = "peaks",
                                 fire_peaks = "fire_peaks", reads = "reads",
                                 fire_fiberHMM = "fire_fiberHMM")) {
  region <- res$region
  xlims <- c(region$start, region$end)
  bp <- c(A = "blue", CG = "red")
  if (is.null(subtitle)) subtitle <- paste0(region$chr, ":", region$start, "-", region$end)
  highlight_position <- match.arg(highlight_position)
  highlights <- .fiberseq_highlights(highlight,
    list(fill = highlight_fill, alpha = highlight_alpha, position = highlight_position))
  po <- .fiberseq_options(list(colour_by = "base", colors = bp, y_col = "frac",
    linewidth = NULL, facet_scales = "free_y", facet_space = "free_y",
    require_data = FALSE), profile_options)
  po$colour_by <- match.arg(po$colour_by, c("base", "group"))
  ro <- .fiberseq_options(list(tile_width = NULL, tile_height = NULL,
    backbone_col = "grey50", arrows = TRUE, base_colors = bp, require_data = FALSE), read_options)
  pkopt <- .fiberseq_options(list(variant = "intervals"), peaks_options)
  pkopt$variant <- match.arg(pkopt$variant, c("intervals", "tested"))
  fo <- .fiberseq_options(list(draw_order = NULL, backbone = TRUE, always = FALSE,
    legend_title = "class", legend_drop = TRUE, legend_linewidth = NULL), footprint_options)
  th <- .fiberseq_options(list(base = "bw", base_size = 11, pileup = list(),
    peaks = list(), fire_peaks = list(), reads = list(), fire_fiberHMM = list()), theme_options)
  panel_theme <- function(panel, overrides = list()) {
    overrides[names(th[[panel]])] <- th[[panel]]
    theme_fiberseq(th$base, base_size = th$base_size, overrides = overrides)
  }
  read_arrow <- if (ro$arrows) grid::arrow(ends = res$rids_df$arrow_end, angle = 60,
    length = grid::unit(0.02, "inches")) else NULL
  has_rows <- function(x) !is.null(x) && nrow(x) > 0L
  gg <- list()

  # Fraction curve: no calculation or smoothing is done here.
  pil <- res$pileup
  if (!po$require_data || has_rows(pil)) {
    colour_col <- if (po$colour_by == "base") "base" else group_col
    if (is.null(colour_col)) stop("group-coloured profiles require group_col")
    line <- list(geom = "line")
    if (!is.null(po$linewidth)) line$linewidth <- po$linewidth
    layers <- list(list(geom = "area", position = "identity", alpha = .65), line)
    profile_data <- pil
    if (po$colour_by == "base") {
      profile_data <- dplyr::filter(pil, base == "A")
      layers <- c(list(list(geom = "col", data = dplyr::filter(pil, base == "CG"),
        mapping = ggplot2::aes(y = .data[[po$y_col]]))), layers)
    }
    gg$pileup <- plot_group_profile(profile_data, group_col = colour_col,
      style = "area", y_col = po$y_col,
      mapping = ggplot2::aes(x = pos, y = .data[[po$y_col]], colour = .data[[colour_col]],
        fill = .data[[colour_col]], group = .data[[colour_col]]),
      layers = layers, highlight = highlights, facet_col = group_col,
      facet_layout = "grid", facet_scales = po$facet_scales, facet_space = po$facet_space,
      colors = po$colors, fill_colors = po$colors,
      scales = list(ggplot2::scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1))),
      theme = panel_theme("pileup", list(legend.position = "none")),
      labels = list(x = NULL, y = y_labels[["pileup"]], title = plot_name, subtitle = subtitle)) +
      ggplot2::coord_cartesian(xlim = xlims, expand = expand)
  }

  # cCRE/motif intervals: retain both callers' row layouts and scale settings.
  if (has_rows(peaks_df)) {
    pk <- as.data.frame(peaks_df)
    if (pkopt$variant == "tested") {
      pk$y <- 1
      gg$peaks <- plot_interval_track(pk, xlims, fill_col = "tested", row_col = "y",
        geometry = "segment", linewidth = 3, highlight = highlights,
        color_scale = ggplot2::scale_colour_manual(
          values = c("FALSE" = "grey55", "TRUE" = "#B2182B"),
          labels = c("FALSE" = "other cCRE", "TRUE" = "tested pair"), name = NULL),
        scales = list(y = ggplot2::scale_y_continuous(breaks = 1, labels = "cCREs")),
        labels = list(x = NULL, y = NULL),
        theme = panel_theme("peaks", list(axis.text.y = ggplot2::element_text(size = 10),
                                         legend.position = "right")))
    } else {
      colnames(pk)[1:3] <- c("chr", "start", "end")
      pk <- dplyr::filter(pk, as.character(chr) == region$chr,
                          end >= region$start, start <= region$end)
      if (nrow(pk) > 0) {
        if (is.null(pk$group)) pk$group <- "Peaks"
        pk$group <- factor(pk$group, levels = unique(pk$group))
        pk <- pk[order(pk$group, pk$start), , drop = FALSE]
        pk$y <- rev(seq_len(nrow(pk)))
        # Colour the rows by cCRE class. The y axis already names every row, so
        # the legend is dropped and this panel keeps the plot width of the other
        # stacked panels. Groups outside CCRE_COLORS stay black.
        cre_cols <- stats::setNames(unname(CCRE_COLORS[levels(pk$group)]), levels(pk$group))
        cre_cols[is.na(cre_cols)] <- "black"
        gg$peaks <- plot_interval_track(pk, xlims, fill_col = "group", row_col = "y",
          geometry = "segment", linewidth = 1.5, highlight = highlights,
          color_scale = ggplot2::scale_colour_manual(values = cre_cols, guide = "none"),
          labels = list(x = NULL, y = NULL),
          scales = list(y = ggplot2::scale_y_continuous(breaks = pk$y,
            labels = as.character(pk$group), expand = ggplot2::expansion(mult = c(.15, .15))),
            coord = ggplot2::coord_cartesian(xlim = xlims, expand = TRUE)),
          theme = panel_theme("peaks", list(axis.text.x = ggplot2::element_blank(),
            axis.ticks.x = ggplot2::element_blank(), axis.text.y = ggplot2::element_text(size = 7),
            panel.grid.minor = ggplot2::element_blank())))
      }
    }
  }
  if (has_rows(res$fire_peaks)) {
    fp <- res$fire_peaks
    fp$y <- 1
    gg$fire_peaks <- plot_interval_track(fp, xlims, fill_col = "logFDR", row_col = "y",
      geometry = "segment", linewidth = 1, highlight = highlights,
      labels = list(x = NULL, y = NULL, colour = "-log10(FDR)"),
      color_scale = ggplot2::scale_colour_gradient2(low = "black", mid = "gray", high = "red",
        midpoint = 1.3, limits = c(0, 5.2), oob = scales::squish),
      scales = list(y = ggplot2::scale_y_continuous(breaks = 1, labels = "FIRE peaks",
        expand = ggplot2::expansion(add = 1)),
        coord = ggplot2::coord_cartesian(xlim = xlims, expand = TRUE)),
      theme = panel_theme("fire_peaks", list(legend.key.size = grid::unit(.4, "cm"),
        legend.text = ggplot2::element_text(size = 7), legend.title = ggplot2::element_text(size = 8))))
  }

  if (!ro$require_data || has_rows(res$reads)) {
    tiles <- list(mapping = ggplot2::aes(x = pos, y = RID, fill = base))
    if (!is.null(ro$tile_width)) tiles$width <- ro$tile_width
    if (!is.null(ro$tile_height)) tiles$height <- ro$tile_height
    p <- ggplot2::ggplot(res$reads) +
      ggplot2::geom_segment(data = res$rids_df,
        ggplot2::aes(x = start, xend = end, y = RID, yend = RID),
        colour = ro$backbone_col, linewidth = linewidth, arrow = read_arrow) +
      do.call(ggplot2::geom_tile, tiles) + ggplot2::scale_fill_manual(values = ro$base_colors)
    p <- .fiberseq_facet(.fiberseq_add_highlights(p, highlights), group_col)
    overrides <- list(legend.position = "none")
    if (!show_RIDs) overrides$axis.text.y <- ggplot2::element_blank()
    gg$reads <- p + panel_theme("reads", overrides) +
      ggplot2::labs(x = NULL, y = y_labels[["reads"]]) +
      ggplot2::coord_cartesian(xlim = xlims, expand = expand)
  }

  footprint_records <- region_footprint_records(res)
  if (fo$always || nrow(footprint_records)) {
    class_levels <- levels(footprint_records$class)
    class_colors <- footprint_palette(class_levels)
    nuc_classes <- unique(as.character(footprint_records$class[footprint_records$track_type == "nucleosome"]))
    class_colors[nuc_classes] <- nucleosome_col
    if (!is.null(fiberHMM_cols)) {
      if (length(fiberHMM_cols) != length(res$size_levels))
        stop("fiberHMM_cols must have one color per supplied TF class")
      class_colors[res$size_levels] <- fiberHMM_cols
    }
    # The methylation panel uses discrete RID levels from bottom to top.
    # Match that exact order in the shared renderer's top-to-bottom row layout.
    read_levels <- if (is.factor(res$rids_df$RID)) levels(res$rids_df$RID) else sort(unique(as.character(res$rids_df$RID)))
    read_order <- rev(read_levels[read_levels %in% as.character(res$rids_df$RID)])
    group_levels <- if (is.null(group_col)) character() else unique(as.character(res$rids_df[[group_col]]))
    p <- plot_smf_reads(res$rids_df, footprint_records, region = region,
      coordinates = "genomic", group_col = group_col,
      group_labels = stats::setNames(group_levels, group_levels), read_order = read_order,
      track_colors = class_colors, track_order = fo$draw_order,
      bar_cols = character(), markers = numeric(), backbone = fo$backbone,
      show_RIDs = show_RIDs, legend_drop = fo$legend_drop, legend_title = fo$legend_title)
    p <- .fiberseq_add_highlights(p, highlights)
    overrides <- list(legend.position = "right")
    if (!show_RIDs) overrides$axis.text.y <- ggplot2::element_blank()
    gg$fire_fiberHMM <- p + panel_theme("fire_fiberHMM", overrides) +
      ggplot2::guides(fill = ggplot2::guide_legend(ncol = 1)) +
      ggplot2::labs(x = x_label, y = y_labels[["fire_fiberHMM"]]) +
      ggplot2::coord_cartesian(xlim = xlims, expand = expand, clip = if (show_RIDs) "off" else "on")
  }
  panel_order <- c("pileup", "peaks", "fire_peaks", "reads", "fire_fiberHMM")
  present <- panel_order[panel_order %in% names(gg)]
  if (anyNA(heights[present]) || anyNA(panel_names[present]) || anyDuplicated(panel_names[present]))
    stop("heights and panel_names must cover the present canonical panels uniquely")
  combined <- patchwork::wrap_plots(gg[present], ncol = 1, heights = unname(heights[present]))
  gg <- gg[intersect(names(panel_names), names(gg))]
  names(gg) <- unname(panel_names[names(gg)])
  list(panels = gg, combined = combined)
}

LCL_HAPLOTYPE_COLORS <- c(HP1 = "#ADD8E6", HP2 = "#FFF2AE", unphased = "#999999", pooled = "#BBBBBB")

# ---------------------------------------------------------------------------
# Turn sample_name / timepoint labels into a factor whose levels follow the
# palette order (LPS_0, LPS_5, ...), whatever the caller passed in, so plots
# and legends list timepoints in time order. Labels missing from the palette
# come after, in order of appearance; a factor is returned unchanged.
#
# Inputs:
#   x              - timepoint labels (character or factor)
#   timepoint_cols - named colour vector; its names give the level order
# Output:
#   factor the same length as x
# ---------------------------------------------------------------------------
as_timepoint_factor <- function(x, timepoint_cols = LEIDEN_TIMEPOINT_COLORS) {
  if (is.factor(x)) return(x)
  lv <- intersect(names(timepoint_cols), unique(as.character(x)))
  factor(as.character(x), levels = c(lv, setdiff(unique(as.character(x)), lv)))
}

# ---------------------------------------------------------------------------
# Colours for the sample / allele categories of the Fiber-seq panels.
# Categories are sorted, with "unphased" and "Unknown allele" moved last and
# coloured dark grey; focal SNP alleles ("rs123: A") get fixed colour-blind-
# safe colours (up to four); all others get "Dynamic" HCL colours.
#
# Inputs:
#   categories - category labels (repeats allowed)
# Output:
#   named character vector of colours, names = sorted unique categories
# ---------------------------------------------------------------------------
fiberseq_category_palette <- function(categories) {
  categories <- sort(unique(as.character(categories)))
  categories <- c(setdiff(categories, c("unphased", "Unknown allele")),
    intersect(c("unphased", "Unknown allele"), categories))
  colors <- setNames(grDevices::hcl.colors(length(categories), "Dynamic"), categories)
  focal <- categories[grepl("^rs[0-9]+: [ACGT]$", categories)]
  colors[focal] <- c("#0072B2", "#D55E00", "#CC79A7", "#009E73")[seq_along(focal)]
  unknown <- intersect(c("unphased", "Unknown allele"), categories)
  colors[unknown] <- "#555555"
  colors
}

# ---------------------------------------------------------------------------
# Collapse sample-level variants to exact in-window SNP positions and REF/ALT
# bases, for the SNP marks under plot_m6a_read_figure(). Only a single-base REF
# with single-base ALT allele(s) counts; labels of several variants at one
# position are joined with "; ".
#
# Inputs:
#   variants - variant table with chr, pos, ref, alt and variant_id ("." or NA
#              is shown as "SNP"); NULL or empty gives no SNPs
#   region   - region row with chr, analysis_start and analysis_end
# Output:
#   data.frame with pos (integer) and label ("<id> <pos> <ref>><alt>"), one
#   row per SNP position; zero rows when there is none
# ---------------------------------------------------------------------------
window_snps <- function(variants, region) {
  empty <- data.frame(pos = integer(), label = character())
  if (is.null(variants) || !nrow(variants)) return(empty)
  snps <- variants[variants$chr == region$chr & variants$pos >= region$analysis_start &
    variants$pos <= region$analysis_end & nchar(variants$ref) == 1L &
    grepl("^[ACGT](,[ACGT])*$", variants$alt), , drop = FALSE]
  if (!nrow(snps)) return(empty)
  snps$id <- ifelse(is.na(snps$variant_id) | snps$variant_id == ".", "SNP", snps$variant_id)
  snps$label <- paste0(snps$id, " ", snps$pos, " ", snps$ref, ">", snps$alt)
  labels <- tapply(snps$label, snps$pos, function(x) paste(unique(x), collapse = "; "))
  data.frame(pos = as.integer(names(labels)), label = unname(labels))
}

# ---------------------------------------------------------------------------
# Choose the x-axis origin and orientation for a region. A focal-SNP region is
# centred on the SNP and always retains genome order, even when promoter
# metadata is present. Only a promoter with a known +/- strand and TSS is
# TSS-anchored, flipped on the minus strand so upstream is negative. Any other
# region is centred on the middle of its window.
#
# Inputs:
#   region - region row: analysis_start / analysis_end (else start / end),
#            and optionally focal_pos, focal_snp, region_type, tss, strand
# Output:
#   list(anchor = origin position, direction = 1, or -1 for a minus-strand
#   promoter, left / right = window ends relative to the anchor, promoter =
#   TRUE if TSS-anchored, x_label = matching axis title)
# ---------------------------------------------------------------------------
plot_anchor <- function(region) {
  focal <- !is.null(region$focal_pos) && !is.na(region$focal_pos)
  promoter <- !focal && isTRUE(region$region_type == "promoter") &&
    !is.null(region$tss) && !is.na(region$tss) && isTRUE(region$strand %in% c("+", "-"))
  start <- if (!is.null(region$analysis_start)) region$analysis_start else region$start
  end <- if (!is.null(region$analysis_end)) region$analysis_end else region$end
  anchor <- if (focal) region$focal_pos else if (promoter) region$tss else if (length(c(start, end))) floor(mean(c(start, end))) else NA_real_
  direction <- if (promoter && isTRUE(region$strand == "-")) -1L else 1L
  bounds <- sort(direction * (c(start, end) - anchor))
  list(anchor = anchor, direction = direction, left = bounds[1], right = bounds[2],
    promoter = promoter,
    x_label = if (focal) paste0("Position relative to ", region$focal_snp, " (bp)") else if (promoter) "Position relative to canonical TSS (bp); upstream < 0" else "Position relative to region centre (bp)")
}

# ---------------------------------------------------------------------------
# Convert genomic positions to plot positions relative to the region anchor
# (plot_anchor()), strand-oriented for promoters. Positions are 1-based
# inclusive: convert BED starts with +1 before calling; BED exclusive ends
# already equal the last included 1-based position.
#
# Inputs:
#   pos    - 1-based genomic positions
#   region - region row (see plot_anchor())
# Output:
#   numeric vector of bp from the anchor (upstream < 0 for promoters)
# ---------------------------------------------------------------------------
plot_positions <- function(pos, region) {
  anchor <- plot_anchor(region)
  anchor$direction * (pos - anchor$anchor)
}

# Unsmoothed per-base methylation profile on the original genomic coordinate axis:
# one 1-bp bar per position, never joined across positions.
# Missing positions are omitted from the profile, rather than assigned zero.
methylation_area_annotation <- function(values, color, height = grid::unit(12, "mm")) {
  ComplexHeatmap::AnnotationFunction(which="column", n=length(values), height=height,
    var_import=list(values=values,color=color), fun=function(index) {
      y <- values[index]
      x <- seq_along(index)
      keep <- is.finite(y)
      grid::pushViewport(grid::viewport(xscale=c(.5,length(index)+.5),yscale=c(0,1),clip=FALSE))
      if (any(keep)) {
        grid::grid.rect(x=grid::unit(x[keep],"native"),y=grid::unit(0,"native"),
          width=grid::unit(1,"native"),height=grid::unit(y[keep],"native"),
          just=c("centre","bottom"),gp=grid::gpar(fill=color,col=NA))
      }
      grid::grid.yaxis(at=c(0,.5,1),label=c("0",".5","1"),gp=grid::gpar(fontsize=6))
      grid::popViewport()
    })
}



# ---------------------------------------------------------------------------
# Heatmap column (1 = left) of 1-based genomic positions in plot_m6a_read_figure()'s
# genomic layout: one column per base of region$analysis_start..analysis_end,
# reversed for minus-strand promoters (plot_anchor() direction -1).
#
# Inputs:
#   pos    - 1-based genomic positions
#   region - region row (analysis_start, analysis_end, width; see plot_anchor())
# Output:
#   integer column indices (outside 1..width for positions outside the window)
# ---------------------------------------------------------------------------
heatmap_columns <- function(pos, region) {
  column <- as.integer(pos) - region$analysis_start + 1L
  if (plot_anchor(region)$direction == -1L) column <- region$width - column + 1L
  column
}

# ---------------------------------------------------------------------------
# Heatmap column track of the canonical transcripts (load_canonical_gene_models())
# overlapping the window, drawn as plot_gene_track() draws them: packed rows,
# intron line with strand chevrons, exon boxes and the gene name (with strand).
# A window without transcripts names the nearest protein-coding TSS.
#
# Inputs:
#   models     - load_canonical_gene_models() result
#   region     - region row (chr, analysis_start, analysis_end, width)
#   row_height - height of one transcript row
# Output:
#   ComplexHeatmap AnnotationFunction (which = "column", n = region$width)
# ---------------------------------------------------------------------------
anno_gene_models <- function(models, region, row_height = grid::unit(5, "mm")) {
  first <- region$analysis_start
  last <- region$analysis_end
  n <- region$width
  direction <- plot_anchor(region)$direction
  tx <- models[chrom == region$chr, .(start = min(start), end = max(end)),
    by = .(gene_name, gene_type, strand, transcript_id)]
  shown <- tx[start < last & end >= first][order(start)]
  label <- NULL
  if (!nrow(shown)) {
    anchor <- plot_anchor(region)$anchor
    tss <- tx[gene_type == "protein_coding", .(gene_name, tss = fifelse(strand == "+", start + 1L, end))]
    near <- tss[which.min(abs(tss - anchor))]
    label <- sprintf("No canonical transcript in window; nearest protein-coding TSS: %s at %s:%s (%+.0f kb)",
      near$gene_name, region$chr, format(near$tss, big.mark = ","), (near$tss - anchor) / 1e3)
  }
  # greedy packing as plot_gene_track(); the gap leaves room for the name
  gap <- .12 * n
  row_end <- numeric()
  shown[, row := 0L]
  for (i in seq_len(nrow(shown))) {
    r <- which(row_end + gap < shown$start[i])[1]
    if (is.na(r)) r <- length(row_end) + 1L
    row_end[r] <- shown$end[i]
    set(shown, i, "row", r)
  }
  columns <- function(start0, end) {
    ends <- cbind(heatmap_columns(pmax(start0 + 1L, first), region), heatmap_columns(pmin(end, last), region))
    list(left = pmin(ends[, 1], ends[, 2]) - .5, right = pmax(ends[, 1], ends[, 2]) + .5)
  }
  spans <- columns(shown$start, shown$end)
  shown[, `:=`(left = spans$left, right = spans$right)]
  exons <- merge(models[chrom == region$chr & start < last & end >= first, .(transcript_id, start, end)],
    shown[, .(transcript_id, row)], by = "transcript_id")
  boxes <- columns(exons$start, exons$end)
  exons[, `:=`(left = boxes$left, right = boxes$right)]
  rows <- max(1L, shown$row)
  # n_bases, not n: ComplexHeatmap calls fun(index, k, n) with n = number of slices
  ComplexHeatmap::AnnotationFunction(which = "column", n = n, height = row_height * rows,
    var_import = list(shown = shown, exons = exons, rows = rows, n_bases = n, direction = direction, label = label),
    fun = function(index) {
      grid::pushViewport(grid::viewport(xscale = c(.5, n_bases + .5), yscale = c(rows + .5, .5)))
      if (!is.null(label)) {
        grid::grid.text(label, gp = grid::gpar(fontsize = 7))
      } else {
        step <- n_bases / 40
        for (i in seq_len(nrow(shown))) {
          # base indexing: ComplexHeatmap evaluates fun outside data.table scope
          t <- shown[i, ]
          y <- grid::unit(t$row + .15, "native")
          grid::grid.segments(grid::unit(t$left, "native"), y, grid::unit(t$right, "native"), y,
            gp = grid::gpar(col = "grey30", lwd = .8))
          sense <- (if (t$strand == "+") 1 else -1) * direction
          x <- seq(t$left, t$right, by = step)
          grid::grid.segments(grid::unit(x, "native"), y, grid::unit(x + sense * .35 * step, "native"), y,
            arrow = grid::arrow(length = grid::unit(1, "mm"), type = "open"), gp = grid::gpar(col = "grey30", lwd = .8))
          e <- exons[exons$transcript_id == t$transcript_id, ]
          # a transcript can cross the window inside an intron
          if (nrow(e)) grid::grid.rect(grid::unit(e$left, "native"), y, width = grid::unit(e$right - e$left, "native"),
            height = grid::unit(.44, "native"), just = c("left", "centre"), gp = grid::gpar(fill = "#1F3A93", col = NA))
          grid::grid.text(paste0(t$gene_name, " (", t$strand, ")"), grid::unit((t$left + t$right) / 2, "native"),
            grid::unit(t$row - .3, "native"), gp = grid::gpar(fontsize = 7, fontface = "italic"))
        }
      }
      grid::popViewport()
    })
}

# ---------------------------------------------------------------------------
# Heatmap column track of the features overlapping the window:
# loop anchors (one row per anchor interval,
# labelled with every loop using it), CTCF motif arrows and domain edges.
# Without any feature in the window it gives the distance to the nearest
# anchor and domain edge from the plot anchor (focal SNP or TSS).
#
# Inputs:
#   rao        - load_rao_hg38() result
#   region     - region row (chr, start (0-based), end, analysis_start, width)
#   tracks     - any of "loops" (anchor rows), "ctcf" (motif arrows) and
#                "domains" (domain edges)
#   row_height - height of one anchor row
# Output:
#   ComplexHeatmap AnnotationFunction (which = "column", n = region$width)
# ---------------------------------------------------------------------------
plot_local_loop_anchors <- function(rao, region, tracks = c("loops", "domains", "ctcf"), row_height = grid::unit(5, "mm")) {
  s <- region$start
  e <- region$end
  n <- region$width
  anchor <- plot_anchor(region)
  anchors <- rao$anchors[chrom == region$chr & start < e & end > s]
  rows <- anchors[, .(label = paste(sprintf("%s %s anchor -> partner %s (%.0f kb loop%s)", loop_id, side,
      partner, loop_size / 1e3, fifelse(is.na(convergent), "", fifelse(convergent, ", convergent CTCF",
      ", not convergent"))), collapse = "\n")), by = .(start, end)][order(start, end)]
  rows[, row := .I]
  motifs <- unique(anchors[!is.na(motif_start) & motif_start < e & motif_end > s,
    .(motif_start, motif_end, motif_strand)])
  edges <- rao$edges[chrom == region$chr & pos > s & pos <= e]
  if (!"loops" %in% tracks) rows <- rows[0]
  if (!"ctcf" %in% tracks) motifs <- motifs[0]
  if (!"domains" %in% tracks) edges <- edges[0]
  label <- NULL
  if (!nrow(rows) && !nrow(edges) && !nrow(motifs)) {
    from <- if (!is.null(region$focal_pos) && !is.na(region$focal_pos)) "SNP" else "TSS"
    distance <- function(pos) min(abs(pos - anchor$anchor)) / 1e3
    others <- rao$anchors[chrom == region$chr]
    label <- if (all(c("loops", "domains") %in% tracks)) sprintf(
      "No loop anchor or domain edge in window; nearest anchor %.0f kb, nearest domain edge %.0f kb from %s",
      distance(c(others$start, others$end)), distance(rao$edges[chrom == region$chr, pos]), from) else
      paste0("No ", paste(c(loops = "loop anchor", ctcf = "CTCF motif", domains = "domain edge")[
        intersect(c("loops", "ctcf", "domains"), tracks)], collapse = ", "), " in window")
  }
  column <- function(pos) heatmap_columns(pos, region)
  if (nrow(rows)) {
    ends <- cbind(column(pmax(rows$start, s) + 1L), column(pmin(rows$end, e)))
    rows[, `:=`(left = pmin(ends[, 1], ends[, 2]) - .5, right = pmax(ends[, 1], ends[, 2]) + .5)]
  }
  if (nrow(motifs)) motifs[, `:=`(mid = column(round((motif_start + motif_end) / 2)),
    sense = fifelse(motif_strand == "+", 1, -1) * anchor$direction)]
  if (nrow(edges)) edges[, x := column(pos)]
  n_rows <- max(nrow(rows), 1L) + 1L
  # n_bases, not n: ComplexHeatmap calls fun(index, k, n) with n = number of slices
  ComplexHeatmap::AnnotationFunction(which = "column", n = n, height = row_height * n_rows,
    var_import = list(rows = rows, motifs = motifs, edges = edges, n_bases = n, n_rows = n_rows, label = label),
    fun = function(index) {
      grid::pushViewport(grid::viewport(xscale = c(.5, n_bases + .5), yscale = c(n_rows + .5, .5)))
      if (!is.null(label)) grid::grid.text(label, gp = grid::gpar(fontsize = 7))
      for (x in edges$x) {
        grid::grid.lines(grid::unit(c(x, x), "native"), grid::unit(c(0, 1), "npc"),
          gp = grid::gpar(col = "grey20", lty = 2, lwd = .8))
        grid::grid.text(" domain edge", grid::unit(x, "native"), grid::unit(1, "native"), just = "left",
          gp = grid::gpar(fontsize = 6))
      }
      if (nrow(motifs)) {
        colors <- c("+" = "#D6604D", "-" = "#4393C3")[motifs$motif_strand]
        grid::grid.segments(grid::unit(motifs$mid, "native"), grid::unit(1, "native"),
          grid::unit(motifs$mid + motifs$sense * .02 * n_bases, "native"), grid::unit(1, "native"),
          arrow = grid::arrow(length = grid::unit(1.5, "mm"), type = "closed"),
          gp = grid::gpar(col = colors, fill = colors, lwd = 1.2))
        grid::grid.text(paste0("CTCF motif (", motifs$motif_strand, ")"), grid::unit(motifs$mid, "native"),
          grid::unit(.65, "native"), gp = grid::gpar(fontsize = 6))
      }
      for (i in seq_len(nrow(rows))) {
        grid::grid.rect(grid::unit(rows$left[i], "native"), grid::unit(rows$row[i] + 1, "native"),
          width = grid::unit(rows$right[i] - rows$left[i], "native"), height = grid::unit(.6, "native"),
          just = c("left", "centre"), gp = grid::gpar(fill = grDevices::adjustcolor("#B2182B", .3), col = NA))
        grid::grid.text(rows$label[i], grid::unit(.01 * n_bases, "native"), grid::unit(rows$row[i] + 1, "native"),
          just = "left", gp = grid::gpar(fontsize = 6, lineheight = .9))
      }
      grid::popViewport()
    })
}

# ---------------------------------------------------------------------------
# One m6A read figure for every report: constructs its heatmap directly in
# genomic, features or fire layout, with optional panels. Rows are reads split by
# assignments$cluster (saved clusters, genotype groups, ...); columns are the
# bases of the window, flipped on minus-strand promoters.
#
# Top tracks, in this order, all aligned to the heatmap columns:
#   models        - zoomed canonical transcripts (anno_gene_models())
#   rao           - zoomed loop anchors / CTCF motifs / domain edges
#                   (plot_local_loop_anchors(), rao_tracks)
#   profiles      - "groups": per-group m6A at observed sites, masked by
#                   result$observed_positions or result$profile_opportunities;
#                   "aggregate": one line of the m6A fraction of all reads
#                   (aggregate = list(name, label)); "none"
#   intervals     - list(name, label, values = one category per window base in
#                   genomic order, colors, height = mm): e.g. imprinted DMRs, cCREs
#   signals       - named list of per-base values in genomic order (bigWig
#                   tracks), coloured by signal_colors, each on its own scale
#   marks         - data.frame(pos): purple diamonds, e.g. QTL SNVs (mark_name)
# Above the heatmap (no column alignment needed), with models or rao:
#   gene / HiCCUPS loop / Arrowhead domain context over the region midpoint
#   +/- context_flank_bp (widened to whole loops with an anchor in the region),
#   the window shaded yellow; proportions adds stacked group-proportion bars.
# Read bars: left_bars = list(df, colors, legend) replaces the default cluster
#   and sample bars (df in assignments order).
# Lines and shading: lines = data.frame(pos, col, lty, lwd) and shading =
#   data.frame(start (0-based), end) are drawn over the reads and the tracks in
#   line_tracks ("profiles", "signals", "intervals").
#
# Inputs:
#   result          - list(region, assignments (RID, cluster factor, start,
#                     sample_name), site_met_mat, optional observed_positions)
#   sample_colors   - colours named by sample label
#   file            - PDF path (NULL: no file)
#   width, height   - figure width; height of the heatmap part (inches)
#   group_colors    - profile colours named by group (default cluster_id_palette())
#   variants        - SNP table for the labels under the heatmap (window_snps())
#   proportions     - list(reference_counts, region_label, reference_label)
#   caption         - text under a figure with context panels
#   title, subtitle - heatmap column title (title only); with models or rao,
#                     the first context panel's title and subtitle instead
#   heatmap_options - ComplexHeatmap::Heatmap() overrides
#   legend_padding  - heatmap / annotation legend padding in mm (NULL = default)
#   draw_options    - ComplexHeatmap::draw() arguments
#   layout          - genomic: per-base calls; features: feat_mat (NA is grey);
#                     fire: per-base calls in window, with tested FIRE boundaries
#   include_haplotype, split_alleles - phased bars and optional allele-first splits
#   rows, window, ticks, timepoint_cols - FIRE display order and annotations
#   read_order      - optional complete RID permutation for genomic layout
#   top_before, top_after - custom HeatmapAnnotation blocks around generated tracks
#   draw            - draw immediately as well as returning the figure list
# Output:
#   invisible list(heatmap, draw = drawing function, combined = cowplot figure
#   with context panels (NULL without), height = total height, context window, file)
# ---------------------------------------------------------------------------
plot_m6a_read_figure <- function(result, sample_colors = NULL, file = NULL, width = 10, height = 8,
                                 region = result$region, group_colors = NULL,
                                 profiles = c("groups", "aggregate", "none"),
                                 aggregate = list(name = "aggregate_m6A", label = "m6A fraction"),
                                 left_bars = NULL, intervals = NULL, signals = NULL, signal_colors = NULL,
                                 marks = NULL, mark_name = "QTL SNV", variants = NULL,
                                 lines = NULL, shading = NULL, line_tracks = c("profiles", "signals", "intervals"),
                                 models = NULL, rao = NULL, rao_tracks = c("loops", "domains", "ctcf"),
                                 context_flank_bp = 250000, proportions = NULL, caption = NULL,
                                 title = NULL, subtitle = NULL, heatmap_options = list(),
                                 legend_padding = NULL, draw_options = list(merge_legend = TRUE),
                                 preview = NULL, bg = "white",
                                 layout = c("genomic", "features", "fire"),
                                 include_haplotype = FALSE, split_alleles = FALSE,
                                 cluster_label = "Saved m6A-defined clusters", sample_label_column = NULL,
                                 timepoint_cols = LEIDEN_TIMEPOINT_COLORS, palette = cluster_palette,
                                 rows = NULL, window = NULL, ticks = NULL, use_raster = NULL,
                                 read_order = NULL, top_before = NULL, top_after = NULL, draw = FALSE) {
  layout <- match.arg(layout)
  if (missing(profiles) && layout != "genomic") profiles <- "none"
  profiles <- match.arg(profiles, c("groups", "aggregate", "none"))
  if (layout != "genomic" && profiles != "none") stop("Profiles require layout = 'genomic'")
  if (layout == "features" && any(vapply(list(intervals, signals, marks, lines, shading, models, rao),
      function(x) !is.null(x), logical(1)))) stop("Genomic tracks require genomic or fire layout")
  if (layout == "fire") {
    stopifnot(!is.null(rows), !is.null(window))
    result$assignments <- rows
    region <- data.frame(chr = window$chrom, start = window$window_start - 1L, end = window$window_end,
      analysis_start = window$window_start, analysis_end = window$window_end,
      width = window$window_end - window$window_start + 1L)
    draw_options <- utils::modifyList(list(merge_legend = TRUE, heatmap_legend_side = "bottom",
      annotation_legend_side = "bottom"), draw_options)
  }
  a <- as.data.frame(result$assignments)
  if (is.null(a$cluster)) a$cluster <- factor(rep("All reads", nrow(a)))
  stopifnot(nrow(a) > 0L, !anyNA(a$RID), !anyDuplicated(a$RID), is.factor(a$cluster), !anyNA(a$cluster))
  if (!is.null(read_order)) {
    stopifnot(layout == "genomic", !anyDuplicated(read_order), length(read_order) == nrow(a),
      setequal(read_order, a$RID))
  }
  result$assignments <- a
  if (layout == "fire") rows <- a
  groups <- levels(a$cluster)
  if (is.null(group_colors)) group_colors <- if (layout == "genomic") cluster_id_palette(groups) else palette(groups)
  stopifnot(all(groups %in% names(group_colors)))
  if (is.null(region$width)) region$width <- region$analysis_end - region$analysis_start + 1L
  stopifnot(region$width == region$analysis_end - region$analysis_start + 1L)
  show_cluster_profiles <- profiles == "groups"
  boundary_positions <- NULL
  if (layout == "features") {
    # takes per read assignment from the clustering result
    df <- result$assignments
    df$sample_name <- as_timepoint_factor(df$sample_name, timepoint_cols)
    # sort by cluster
    # within each cluster, sort by read start position
    o  <- order(df$cluster, df$start)
    df <- df[o, ]
    # Takes the feature matrix used for  clustering
    # and puts its rows in exactly the same order as df
    mat <- result$feat_mat[df$RID, , drop = FALSE]
    if (plot_anchor(region)$direction == -1L)
      mat <- mat[, rev(seq_len(ncol(mat))), drop = FALSE]
    mat <- matrix(ifelse(is.na(mat), NA, ifelse(mat > 0, "m6A", "no m6A")),
                  nrow(mat), ncol(mat), dimnames = dimnames(mat))
  
    # create row annotations
    ha <- ComplexHeatmap::rowAnnotation(
      cluster   = df$cluster,
      timepoint = df$sample_name,
      col = list(cluster   = palette(levels(df$cluster)),
                 timepoint = timepoint_cols[levels(df$sample_name)]))
  
    # rows are reads, columns are m6a sites
    heatmap_args <- list(
      matrix = mat,
      name = "m6A call",
      col  = c("m6A" = "black", "no m6A" = "white"),
      na_col = "grey85",
      show_row_names = FALSE, show_column_names = FALSE,
      cluster_rows = FALSE, cluster_columns = FALSE,
      row_split = df$cluster, row_gap = grid::unit(0.6, "mm"),
      row_title_rot = 0, row_title_gp = grid::gpar(fontsize = 8),
      width = grid::unit(11, "cm"), height = grid::unit(14, "cm"),
      use_raster = TRUE,
      column_title = title,
      column_title_gp = grid::gpar(fontsize = 13, fontface = "bold"),
      left_annotation = ha)
  } else if (layout == "fire") {
    lr <- result
    ex <- window
    cl_cols <- group_colors
    time_cols <- timepoint_cols
    # one column per bp of the window; positions without a site stay 0
    pos  <- seq.int(ex$window_start, ex$window_end)
    site <- as.matrix(lr$site_met_mat[rows$RID, , drop = FALSE])
    m <- matrix(0L, nrow(rows), length(pos), dimnames = list(rows$RID, pos))
    m[, match(colnames(site), pos)] <- site
    n_cl  <- table(rows$cluster)
    in_region <- ifelse(pos > ex$start & pos <= ex$end, "tested FIRE region", "outside")
  
    heatmap_args <- list(
      matrix = m, name = "m6A", col = c("0" = "white", "1" = "black"),
      heatmap_legend_param = list(at = c(0, 1), labels = c("no m6A call", "m6A call"),
                                  title = "m6A"),
      cluster_rows = FALSE, cluster_columns = FALSE,
      row_split = rows$cluster,
      row_title = sprintf("%s\nn = %d", names(n_cl), as.integer(n_cl)),
      row_title_rot = 0, row_title_gp = grid::gpar(fontsize = 8),
      row_gap = grid::unit(1, "mm"), border = TRUE,
      show_row_names = FALSE, show_column_names = FALSE,
      use_raster = TRUE, raster_quality = 4,
      left_annotation = ComplexHeatmap::rowAnnotation(
        cluster = rows$cluster, time = rows$time,
        col = list(cluster = cl_cols, time = time_cols),
        annotation_name_gp = grid::gpar(fontsize = 8),
        annotation_legend_param = list(cluster = list(title = "Leiden cluster"),
                                       time = list(title = "Time"))),
      bottom_annotation = ComplexHeatmap::HeatmapAnnotation(
        region = ComplexHeatmap::anno_simple(in_region, col = c("tested FIRE region" = "black", outside = "white"),
                             height = grid::unit(1.5, "mm")),
        position = ComplexHeatmap::anno_mark(at = match(ticks, pos), labels = scales::comma(ticks),
                             side = "bottom", labels_rot = 0,
                             labels_gp = grid::gpar(fontsize = 8)),
        show_annotation_name = c(region = TRUE, position = FALSE),
        annotation_name_gp = grid::gpar(fontsize = 8), annotation_label = c("tested region", "")),
      column_title = paste0(title, "\nLeiden + Manhattan clusters, reads pooled 0-15 min (",
                            ex$chrom, ", ", nrow(rows), " molecules)"),
      column_title_gp = grid::gpar(fontsize = 9))
  
    # tested region edges as fractions of the heatmap width, drawn after draw()
    boundary_positions <- match(c(ex$start, ex$end), pos) / length(pos)
  } else {
    assignments <- result$assignments
    if (split_alleles) stopifnot(include_haplotype, !is.null(assignments$allele_display))
    ordering <- if (!is.null(read_order)) match(read_order, assignments$RID) else if (split_alleles) order(assignments$allele_display, assignments$cluster, assignments$start, assignments$RID) else
      order(assignments$cluster, assignments$start, assignments$RID)
    assignments <- assignments[ordering, , drop = FALSE]
    sample_labels <- if (is.null(sample_label_column)) sub("_.*$", "", assignments$sample_name) else
      assignments[[sample_label_column]]
    if (!is.null(sample_label_column))
      stopifnot(length(sample_labels) == nrow(assignments), all(sample_labels %in% names(sample_colors)))
    sample <- factor(sample_labels, levels = names(sample_colors))
    annotation <- ComplexHeatmap::rowAnnotation(
      cluster = assignments$cluster, sample = sample,
      col = list(cluster = cluster_id_palette(levels(assignments$cluster)), sample = sample_colors))
    if (include_haplotype && identical(region$region_type, "top_asfire_het")) {
      annotation <- ComplexHeatmap::rowAnnotation(
        cluster = assignments$cluster, sample = sample, allele = assignments$allele_display,
        col = list(cluster = cluster_id_palette(levels(assignments$cluster)), sample = sample_colors,
          allele = fiberseq_category_palette(result$allele_display_levels)))
    } else if (include_haplotype) {
      annotation <- ComplexHeatmap::rowAnnotation(
        cluster = assignments$cluster, sample = sample, haplotype = assignments$haplotype,
        col = list(cluster = cluster_id_palette(levels(assignments$cluster)), sample = sample_colors,
          haplotype = LCL_HAPLOTYPE_COLORS))
    }
    # one column per bp of the analysis window; positions without a site stay 0
    met <- matrix(0L, nrow(assignments), region$width,
                    dimnames = list(assignments$RID, seq.int(region$analysis_start, region$analysis_end)))
    met[, match(colnames(result$site_met_mat), colnames(met))] <- as.matrix(result$site_met_mat[assignments$RID, , drop = FALSE])
    anchor <- plot_anchor(region)
    if (anchor$direction == -1L) met <- met[, rev(seq_len(ncol(met))), drop = FALSE]
    display <- met
    colors <- c("0" = "white", "1" = "black")
    legend <- list(at = c(0, 1), labels = c("no m6A call", "m6A"))
    legend_name <- "m6A"
    top <- NULL
    if (show_cluster_profiles) {
      if (is.null(group_colors)) group_colors <- cluster_id_palette(levels(assignments$cluster))
      profile_annotations <- lapply(levels(assignments$cluster), function(cluster) {
        selected <- assignments$cluster == cluster
        # The matrix is for display; profile opportunities are separate.
        # Default to the union of observed calls in the original matrix, before
        # selecting clusters. Callers pooling TSSs can supply per-read masks.
        if (!is.null(result$profile_opportunities)) {
          opportunity <- as.matrix(result$profile_opportunities[assignments$RID,,drop=FALSE])
          stopifnot(identical(colnames(opportunity),colnames(result$site_met_mat)),
            all(result$site_met_mat[assignments$RID,,drop=FALSE][!opportunity]==0))
          counts <- Matrix::colSums(result$site_met_mat[assignments$RID[selected],,drop=FALSE])
          denominator <- colSums(opportunity[selected,,drop=FALSE])
          fraction <- ifelse(denominator>0,counts/denominator,NA_real_)
          values <- rep(NA_real_,ncol(met))
          values[match(colnames(result$site_met_mat),as.character(seq.int(region$analysis_start,region$analysis_end)))] <- fraction
          if (anchor$direction == -1L) values <- rev(values)
        } else {
          observed <- if (!is.null(result$observed_positions)) as.character(result$observed_positions) else
            colnames(result$site_met_mat)[Matrix::colSums(result$site_met_mat,na.rm=TRUE)>0]
          values <- colMeans(met[selected,,drop=FALSE],na.rm=TRUE)
          values[!colnames(met) %in% observed] <- NA_real_
        }
        methylation_area_annotation(values,group_colors[[cluster]])
      })
      names(profile_annotations) <- paste0(levels(assignments$cluster), " m6A")
      top <- do.call(ComplexHeatmap::HeatmapAnnotation, c(profile_annotations,
        list(annotation_name_gp = grid::gpar(fontsize = 8), gap = grid::unit(1.5, "mm"))))
    }
    # bottom annotations: 5 coordinate ticks, then TSS and SNP marks if present
    ticks <- unique(round(seq(1, ncol(display), length.out = 5L)))
    coordinates <- as.integer(colnames(display))
    tick_positions <- if (anchor$promoter) plot_positions(coordinates[ticks], region) else coordinates[ticks]
    bottom_parts <- list(coordinate = ComplexHeatmap::anno_mark(at = ticks,
      labels = format(tick_positions, scientific = FALSE, trim = TRUE),
      which = "column", side = "bottom", labels_gp = grid::gpar(fontsize = 8)))
    if (identical(region$region_type, "promoter") && !is.null(region$tss) &&
        !is.na(region$tss) && region$tss >= region$analysis_start && region$tss <= region$analysis_end) {
      bottom_parts$TSS <- ComplexHeatmap::anno_mark(
        at = match(region$tss, coordinates),
        labels = if (anchor$promoter) "TSS: 0" else paste0("TSS: ", region$chr, ":", region$tss),
        which = "column", side = "bottom", labels_gp = grid::gpar(fontsize = 8, col = "#D55E00"))
    }
    snps <- if (!is.null(region$focal_snp)) data.frame(pos = region$focal_pos,
      label = paste0(region$focal_snp, " ", region$ref, ">", region$alt)) else window_snps(variants, region)
    if (nrow(snps)) {
      bottom_parts$SNP <- ComplexHeatmap::anno_mark(
        at = match(snps$pos, coordinates),
        labels = if (anchor$promoter) paste0(snps$label, " (", plot_positions(snps$pos, region), " bp from TSS)") else snps$label,
        which = "column", side = "bottom", labels_gp = grid::gpar(fontsize = 7),
        link_gp = grid::gpar(col = "#984EA3"))
    }
    bottom <- do.call(ComplexHeatmap::HeatmapAnnotation, c(bottom_parts,
      list(annotation_name_gp = grid::gpar(fontsize = 8))))
    heatmap_args <- list(
      matrix = display, name = legend_name, col = colors, heatmap_legend_param = legend,
      cluster_rows = FALSE, cluster_columns = FALSE, cluster_row_slices = FALSE,
      row_split = if (split_alleles) data.frame(allele = assignments$allele_display,
        cluster = assignments$cluster) else assignments$cluster,
      row_gap = grid::unit(if (split_alleles) 3 else 0.6, "mm"),
      row_title_rot = 0, row_title_gp = grid::gpar(fontsize = 8),
      show_row_names = FALSE, show_column_names = FALSE,
      use_raster = TRUE, raster_quality = 2, raster_resize_mat = FALSE,
      left_annotation = annotation,
      top_annotation = top, bottom_annotation = bottom,
      column_title = paste(c(region$annotation,
        if (include_haplotype) paste0(cluster_label, "; focal allele annotated per sample"),
        if (split_alleles) "Rows split by focal allele, then cluster",
        if (show_cluster_profiles) "Top: per-base m6A at observed sites per cluster, no smoothing",
        if (anchor$promoter) anchor$x_label,
        if (include_haplotype && !nrow(snps)) "No phased heterozygous SNP in this window",
        paste0(region$chr, ":", region$analysis_start, "-", region$analysis_end)), collapse = "\n"),
      column_title_gp = grid::gpar(fontsize = 11))
  }
  n <- ncol(heatmap_args$matrix)
  genomic <- function(values) if (plot_anchor(region)$direction == -1L) rev(values) else values
  x_npc <- function(pos) (heatmap_columns(pos, region) - .5) / n
  name_gp <- grid::gpar(fontsize = 8)

  # top tracks
  head <- list()
  if (!is.null(models)) head$Genes <- anno_gene_models(models, region)
  if (!is.null(rao)) head$`Rao 2014` <- plot_local_loop_anchors(rao, region, rao_tracks)
  extra <- list()
  if (!is.null(intervals)) {
    stopifnot(length(intervals$values) == n)
    extra[[intervals$name]] <- ComplexHeatmap::anno_simple(genomic(intervals$values), col = intervals$colors,
      height = grid::unit(intervals$height, "mm"))
  }
  for (track in names(signals)) {
    stopifnot(length(signals[[track]]) == n)
    values <- genomic(signals[[track]])
    extra[[track]] <- ComplexHeatmap::anno_barplot(values, border = FALSE, bar_width = 1,
      gp = grid::gpar(fill = signal_colors[[track]], col = NA), ylim = c(0, max(1, values)),
      axis_param = list(gp = grid::gpar(fontsize = 6)), height = grid::unit(10, "mm"))
  }
  if (!is.null(marks) && nrow(marks)) {
    mark_columns <- heatmap_columns(marks$pos, region)
    extra[[mark_name]] <- ComplexHeatmap::AnnotationFunction(which = "column", n = n,
      height = grid::unit(5, "mm"), var_import = list(mark_columns = mark_columns, color = "#984EA3"),
      fun = function(index) {
        grid::pushViewport(grid::viewport(xscale = c(0.5, length(index) + 0.5)))
        grid::grid.points(grid::unit(match(mark_columns, index), "native"), grid::unit(rep(0.5, length(mark_columns)), "npc"),
          pch = 18, size = grid::unit(3, "mm"), gp = grid::gpar(col = color))
        grid::popViewport()
      })
  }
  block <- function(tracks, ...) if (length(tracks)) do.call(ComplexHeatmap::HeatmapAnnotation, c(tracks,
    list(annotation_name_gp = name_gp, ...)))
  profile_names <- character()
  if (profiles == "groups") {
    profile_block <- heatmap_args$top_annotation
    profile_names <- paste0(groups, " m6A")
    top <- profile_block
    if (length(head)) top <- c(block(head, gap = grid::unit(1.5, "mm")), top, gap = grid::unit(2, "mm"))
    if (length(extra)) top <- c(top, block(extra, gap = grid::unit(1.5, "mm")), gap = grid::unit(2, "mm"))
  } else if (profiles == "aggregate") {
    positions <- seq.int(region$analysis_start, region$analysis_end)
    fraction <- numeric(n)
    fraction[match(as.integer(colnames(result$site_met_mat)), positions)] <-
      as.numeric(Matrix::colMeans(result$site_met_mat[a$RID, , drop = FALSE]))
    aggregate_track <- setNames(list(ComplexHeatmap::anno_lines(genomic(fraction), ylim = c(0, 1),
      gp = grid::gpar(col = "#333333", lwd = .8), axis_param = list(at = c(0, .5, 1), labels = c("0", ".5", "1")),
      height = grid::unit(20, "mm"))), aggregate$name)
    tracks <- c(head, aggregate_track, extra)
    labels <- names(tracks)
    labels[labels == aggregate$name] <- aggregate$label
    if (!is.null(intervals)) labels[labels == intervals$name] <- intervals$label
    top <- block(tracks, annotation_name_side = "left", annotation_label = labels)
    profile_names <- aggregate$name
  } else {
    top <- block(c(head, extra), gap = grid::unit(1.5, "mm"))
  }

  # heatmap
  options <- heatmap_options
  if (!is.null(top_before)) top <- if (is.null(top)) top_before else c(top_before, top)
  if (!is.null(top_after)) top <- if (is.null(top)) top_after else c(top, top_after)
  # Explicit caller annotations take precedence, including an intentional NULL.
  if (!"top_annotation" %in% names(options)) options["top_annotation"] <- list(top)
  if (layout == "genomic" && !is.null(title) && is.null(models) && is.null(rao)) options$column_title <- title
  if (!is.null(left_bars)) {
    ordering <- match(rownames(heatmap_args$matrix), a$RID)
    options$left_annotation <- do.call(ComplexHeatmap::rowAnnotation, c(list(df = left_bars$df[ordering, , drop = FALSE],
      col = left_bars$colors, annotation_name_gp = name_gp), if (!is.null(left_bars$legend))
      list(annotation_legend_param = left_bars$legend)))
  }
  if (!is.null(use_raster)) heatmap_args$use_raster <- use_raster
  for (name in names(options)) heatmap_args[name] <- options[name]
  heatmap <- do.call(ComplexHeatmap::Heatmap, heatmap_args)
  heatmap_name <- heatmap@name
  decorated <- c(if ("profiles" %in% line_tracks) profile_names, if ("signals" %in% line_tracks) names(signals),
    if ("intervals" %in% line_tracks && !is.null(intervals)) intervals$name,
    intersect(line_tracks, names(heatmap@top_annotation)))
  decorated <- intersect(unique(decorated), names(heatmap@top_annotation))
  decorate <- function() {
    if (!is.null(shading) && nrow(shading)) {
      ends <- cbind(x_npc(shading$start + 1L), x_npc(shading$end))
      left <- pmin(ends[, 1], ends[, 2]) - .5 / n
      grid::grid.rect(x = left, y = 0, width = pmax(ends[, 1], ends[, 2]) + .5 / n - left, height = 1,
        just = c("left", "bottom"), gp = grid::gpar(fill = grDevices::adjustcolor("#FFFF00", alpha.f = .18), col = NA))
    }
    for (i in seq_len(if (is.null(lines)) 0L else nrow(lines))) {
      x <- x_npc(lines$pos[i])
      grid::grid.lines(x = c(x, x), y = c(0, 1), gp = grid::gpar(col = lines$col[i], lty = lines$lty[i], lwd = lines$lwd[i]))
    }
  }
  draw_heatmap <- function(object = heatmap, ...) {
    if (!is.null(legend_padding)) {
      ComplexHeatmap::ht_opt(HEATMAP_LEGEND_PADDING = grid::unit(legend_padding, "mm"),
        ANNOTATION_LEGEND_PADDING = grid::unit(legend_padding, "mm"))
      on.exit(ComplexHeatmap::ht_opt(RESET = TRUE))
    }
    drawn <- do.call(ComplexHeatmap::draw, c(list(object), utils::modifyList(draw_options, list(...))))
    order <- ComplexHeatmap::row_order(drawn, name = heatmap_name)
    for (slice in seq_len(if (is.list(order)) length(order) else 1L)) {
      ComplexHeatmap::decorate_heatmap_body(heatmap_name, decorate(), slice = slice)
      if (!is.null(boundary_positions)) ComplexHeatmap::decorate_heatmap_body(heatmap_name, slice = slice, {
        grid::grid.segments(x0 = boundary_positions, x1 = boundary_positions, y0 = 0, y1 = 1,
          gp = grid::gpar(lty = 2, lwd = 0.8, col = "#D55E00"))
      })
    }
    for (annotation in decorated) ComplexHeatmap::decorate_annotation(annotation, decorate())
    invisible(drawn)
  }

  # context panels above the heatmap
  panels <- list()
  heights <- numeric()
  context <- NULL
  if (!is.null(models) || !is.null(rao)) {
    mid <- (region$start + region$end) %/% 2
    touching <- if (is.null(rao) || !"loops" %in% rao_tracks) NULL else rao$loops[chr1 == region$chr &
      ((x1 < region$end & x2 > region$start) | (y1 < region$end & y2 > region$start))]
    context <- c(max(0, min(mid - context_flank_bp, touching$x1 - 20000)), max(mid + context_flank_bp, touching$y2 + 20000))
    focus <- c(region$start, region$end)
    if (!is.null(models)) {
      genes <- plot_gene_track(models, region$chr, context[1], context[2], xlim = context / 1e6, focus = focus)
      panels$context_genes <- genes$plot
      heights["context_genes"] <- .9 + .3 * genes$rows
    }
    if (!is.null(rao)) {
      rao_context <- plot_loop_domain(rao, region$chr, context[1], context[2], focus, tracks = rao_tracks)
      if (!is.null(rao_context$loops)) { panels$loops <- rao_context$loops; heights["loops"] <- 1.8 }
      if (!is.null(rao_context$domains)) { panels$domains <- rao_context$domains; heights["domains"] <- 1.1 }
    }
    panels[[1]] <- panels[[1]] + ggplot2::labs(title = title, subtitle = subtitle)
  }
  if (!is.null(proportions)) {
    bar <- function(set, counts) data.frame(set = sprintf("%s (n = %s)", set,
      format(sum(counts), big.mark = ",")), group = names(counts), n = as.integer(counts))
    bars <- bar(proportions$region_label, table(a$cluster))
    if (!is.null(proportions$reference_counts))
      bars <- rbind(bars, bar(proportions$reference_label, proportions$reference_counts))
    bars <- bars[bars$n > 0, , drop = FALSE]
    stopifnot(all(bars$group %in% names(group_colors)))
    bars$fraction <- bars$n / ave(bars$n, bars$set, FUN = sum)
    bars$group <- factor(bars$group, levels = intersect(names(group_colors), bars$group))
    bars$set <- factor(bars$set, levels = rev(unique(bars$set)))
    rgb <- grDevices::col2rgb(group_colors[as.character(bars$group)])
    bars$text_color <- ifelse(colSums(rgb * c(.299, .587, .114)) / 255 < .5, "white", "black")
    stack <- ggplot2::position_stack(vjust = .5, reverse = TRUE)
    panels$proportions <- ggplot2::ggplot(bars, ggplot2::aes(x = fraction, y = set, fill = group, group = group)) +
      ggplot2::geom_col(position = ggplot2::position_stack(reverse = TRUE), width = .75, color = "white", linewidth = .2) +
      ggplot2::geom_text(ggplot2::aes(label = ifelse(fraction >= .06, sprintf("%s\n%.0f%%", group, 100 * fraction), ""),
        color = text_color), position = stack, size = 2.3, lineheight = .85) +
      ggplot2::scale_fill_manual(values = group_colors, guide = "none") + ggplot2::scale_color_identity() +
      ggplot2::scale_x_continuous(labels = scales::percent, expand = c(0, 0)) +
      ggplot2::labs(x = NULL, y = NULL) + domain_ctcf_theme() + ggplot2::theme(axis.text.y = ggplot2::element_text(size = 7))
    heights["proportions"] <- .45 + .35 * nlevels(bars$set)
  }
  combined <- NULL
  total <- height
  if (length(panels) || !is.null(caption)) {
    grob <- grid::grid.grabExpr(draw_heatmap(heatmap), width = width, height = height)
    plots <- c(panels, list(heatmap = grob))
    heights["heatmap"] <- height
    if (!is.null(caption)) {
      plots$caption <- cowplot::ggdraw() + cowplot::draw_label(caption, x = .01, hjust = 0, size = 7)
      heights["caption"] <- .25 + .15 * lengths(regmatches(caption, gregexpr("\n", caption)))
    }
    combined <- cowplot::plot_grid(plotlist = unname(plots), ncol = 1, rel_heights = unname(heights[names(plots)]))
    total <- sum(heights)
    if (!is.null(file)) save_figure(combined, file, width = width, height = total, limitsize = FALSE, bg = bg, preview = preview)
  } else if (!is.null(file)) {
    save_figure(heatmap, file, width = width, height = height, draw = draw_heatmap, preview = preview, bg = bg)
  }
  if (draw) { if (is.null(combined)) draw_heatmap() else print(combined) }
  invisible(list(heatmap = heatmap, draw = draw_heatmap, combined = combined, height = total,
    context = context, file = file))
}


# ===========================================================================
# cCRE-pair co-accessibility figures and one-call read-level region plots
#
# coaccess_region_result() and configuration_proportion_inputs() prepare a
# cCRE pair for plot_region_panels(). plot_coaccess_pair() and
# plot_region_example() load data with parsing_footprints_functions.r (source
# it first) and draw with plot_region_panels().
# ===========================================================================

# m6A tile and fiber backbone colours of the co-accessibility read panels
M6A_COL       <- "blue"
BACKBONE_COL  <- "grey70"

# configuration colours, named by CONFIG_LEVELS (parsing_footprints_functions.r)
CONFIG_COLS   <- c("both accessible" = "#B2182B", "CRE1 only" = "#F4A582",
                   "CRE2 only" = "#92C5DE", "neither" = "grey70")


# ---------------------------------------------------------------------------
# Adapt a cCRE pair's fibers to the plot_region_panels() input structure.
# Fibers are ordered by order_reads(); the canonical RID is the fiber key
# ("<sample> <read>", raw_RID keeps the read name) because the same read name
# may occur in several samples. No FIRE polishing or fraction smoothing.
#
# Inputs:
#   res           - load_region() + load_ft_tracks() result
#   cre1, cre2    - list(start, end) of the tested pair
#   labels        - label_reads() result (fibers with NA config are not drawn)
#   cres          - optional cCREs in the window (start, end, ...); a tested
#                   column is added for the cCRE track
#   drop_unshared - drop fibers that do not cover both cCREs
# Output:
#   list in the plot_region_panels() format (region, sample_names, reads,
#   rids_df, fire, fps, fps_infire, nucs, pileup, size_levels = FP_SIZE_BINS,
#   nuc_label, group_col = "sample_name", peaks_df, highlight = the pair)
# ---------------------------------------------------------------------------
coaccess_region_result <- function(res, cre1, cre2, labels, cres = NULL,
                                   drop_unshared = TRUE) {
  samples <- res$samples
  keep <- if (drop_unshared) labels[!is.na(config), key] else labels$key
  sp <- res$spans[key %in% keep]
  el <- if (nrow(res$elements)) res$elements[key %in% keep] else res$elements
  if (nrow(sp) == 0) stop("no fibers span both cCREs in this window")

  lev <- order_reads(res, labels, samples)
  lev <- lev[lev %in% keep]
  sp[, key := factor(key, levels = lev)]
  if (nrow(el)) el[, key := factor(key, levels = lev)]
  sp[, sample_name := factor(sample_name, levels = samples)]
  if (nrow(el)) el[, sample_name := factor(sample_name, levels = samples)]

  m <- if (!is.null(res$m6a) && nrow(res$m6a)) res$m6a[key %in% keep] else NULL
  if (!is.null(m) && nrow(m)) {
    m[, key := factor(key, levels = lev)]
    m[, sample_name := factor(sample_name, levels = samples)]
  }
  prop <- as.data.frame(coaccess_m6a_fraction(m, sp, samples, blocks = res$blocks))
  prop$base <- rep("A", nrow(prop))

  # Return consistently typed empty tables when an optional track is absent.
  as_region_rows <- function(d, cls = NULL) {
    if (is.null(d) || nrow(d) == 0) {
      out <- data.frame(RID = factor(character(), levels = lev), raw_RID = character(),
        start = numeric(), end = numeric(), sample_name = factor(character(), levels = samples))
      out$class <- character()
      return(out)
    }
    d <- as.data.frame(d)
    d <- d[as.character(d$key) %in% keep, , drop = FALSE]
    out <- data.frame(RID = factor(as.character(d$key), levels = lev),
      raw_RID = as.character(d$RID), start = d$start, end = d$end,
      sample_name = factor(as.character(d$sample_name), levels = samples))
    if (!is.null(cls)) out$class <- rep(cls, nrow(out))
    else if ("class" %in% names(d)) out$class <- as.character(d$class)
    out
  }
  reads <- as_region_rows(m)
  reads$pos <- reads$start
  reads$base <- factor(rep("A", nrow(reads)), levels = c("A", "CG"))
  backbones <- if (is.null(res$blocks)) sp else res$blocks[key %in% keep]
  fire <- rbind(as_region_rows(backbones, "linker"), as_region_rows(el, "FIRE element"))
  nucs <- as_region_rows(res$nuc, "nucleosome")
  fps <- as_region_rows(res$size_fps)
  # The old drawing loop included exactly these bins, in descending size order.
  fps <- fps[fps$class %in% FP_SIZE_BINS, , drop = FALSE]
  fps$class <- factor(fps$class, levels = FP_SIZE_BINS)
  ct <- NULL
  if (!is.null(cres) && nrow(cres) > 0) {
    ct <- as.data.frame(cres)
    ct$tested <- (ct$start == cre1$start & ct$end == cre1$end) |
                 (ct$start == cre2$start & ct$end == cre2$end)
  }
  list(region = list(chr = res$region$chrom, start = res$region$start, end = res$region$end),
    sample_names = samples, reads = reads, rids_df = as_region_rows(backbones),
    fire = fire, fire_peaks = NULL, fps = fps, fps_infire = fps, nucs = nucs,
    pileup = prop, size_levels = FP_SIZE_BINS, nuc_label = "nucleosome",
    group_col = "sample_name", peaks_df = ct,
    highlight = list(c(cre1$start, cre1$end), c(cre2$start, cre2$end)))
}


# ---------------------------------------------------------------------------
# Configuration proportions per sample (or facet) - the 2x2 read off the fibers.
#
# Inputs:
#   labels  - label_reads() result (sample_name holds the bar group)
#   samples - bar order
# Output:
#   list(rows = fibers covering both cCREs, totals = n per bar with label "n=<n>")
# ---------------------------------------------------------------------------
configuration_proportion_inputs <- function(labels, samples) {
  d <- data.table::copy(labels[!is.na(config)])
  d[, sample_name := factor(sample_name, levels = samples)]
  n_lab <- d[, .(n = .N), by = sample_name][, lab := paste0("n=", n)]
  list(rows = d, totals = n_lab)
}


# ---------------------------------------------------------------------------
# Read-level figure of one cCRE pair: m6A fraction per facet, cCRE track, m6A
# raster and footprint raster (linker, nucleosomes, FIRE elements, size-binned
# TF footprints) with the pair shaded on every panel, plus configuration bars.
# Macrophage: read spans, FiberHMM nucleosomes and size bins, one facet per
# timepoint. LCL: primary read spans, ft nucleosomes, FiberHMM v2 TF footprints,
# pooled / per-sample facets. Source parsing_footprints_functions.r and
# stats_testing_functions.r before calling this wrapper.
#
# Inputs:
#   pair        - one row with chrom, cre1_start, cre1_end, cre2_start, cre2_end
#                 (BED); CRE1/CRE2 keep the pair table's orientation
#   samples     - sample names
#   paths       - list(root, fire_root, ft_root, hmm_root, tf_root, tabix_bin,
#                 fire_ver, hmm_label), see load_region() and load_ft_tracks();
#                 entries a source does not use may be omitted
#   span_source - "read_spans" or "fire_all", see load_region()
#   nuc_source  - "fiberhmm" or "ft", see load_ft_tracks()
#   tf_source   - "by_size", "recalled_tf" or "none", see load_ft_tracks()
#   facet_by    - "sample" (one facet per sample), "pooled" (one facet; fiber
#                 keys keep their sample) or "hp" (H1 / H2 / UNK from fire_all)
#   colors      - facet colours of the profile lines; default cluster_palette()
#   cres        - optional cCREs (chrom, start, end, CRE_ID, CRE_label)
#   cre_track   - "tested": one row, tested pair red; "by_class": one row per class
#   cre_track_types - cCRE classes drawn (NULL = all); the tested pair is always kept
#   flank       - bp either side of the pair in the window
#   plot_name   - title
#   subtitle    - text appended to the window coordinates ("chr:start-end  |  ...")
#   show_2x2    - add the 2x2 and Fisher OR of coaccess_2x2() to the subtitle
#   heights     - panel heights c(pileup, peaks, reads, fire_fiberHMM); NULL
#                 scales them with the facets and drawn fibers
#   max_fibers_per_facet - optional cap on the fibers drawn per facet, chosen at
#                 random after set.seed(seed); the 2x2 and bars use every fiber
#   seed        - seed of that downsampling
#   bar_by      - configuration bars per "facet" or per "sample"
#   pooled_bar  - add a "pooled" bar when there is more than one bar
#   bar_title   - bar chart title
#   y_labels    - panel y labels for plot_region_panels()
#   linewidth   - segment width of the read panels
#   fire_overlap_fraction - see label_reads(); must match the analysis table
# Output:
#   list(res, labels, counts = coaccess_2x2(), panels = plot_region_panels()
#   result, bars, region, height = suggested figure height in inches)
# ---------------------------------------------------------------------------
plot_coaccess_pair <- function(pair, samples, paths,
                               span_source = c("read_spans", "fire_all", "aligned_blocks"),
                               nuc_source = c("fiberhmm", "ft"),
                               tf_source = c("by_size", "recalled_tf", "none"),
                               facet_by = c("sample", "pooled", "hp"),
                               colors = NULL, cres = NULL,
                               cre_track = c("tested", "by_class"), cre_track_types = NULL,
                               flank = 1000,
                               plot_name = NULL, subtitle = NULL, show_2x2 = TRUE,
                               heights = NULL, max_fibers_per_facet = NULL, seed = 1,
                               bar_by = c("facet", "sample"), pooled_bar = FALSE,
                               bar_title = NULL, y_labels = NULL, linewidth = 1.1,
                               fire_overlap_fraction = 0) {
  if (!exists("load_region", mode = "function"))
    stop("source parsing_footprints_functions.r before plot_coaccess_pair()")
  if (!exists("coaccess_2x2", mode = "function"))
    stop("source stats_testing_functions.r before plot_coaccess_pair()")
  span_source <- match.arg(span_source)
  nuc_source <- match.arg(nuc_source)
  tf_source <- match.arg(tf_source)
  facet_by <- match.arg(facet_by)
  cre_track <- match.arg(cre_track)
  bar_by <- match.arg(bar_by)
  if (facet_by == "hp" && span_source != "fire_all")
    stop("facet_by = 'hp' needs span_source = 'fire_all' (read spans carry no haplotype)")

  region <- list(chrom = pair$chrom,
                 start = max(0, min(pair$cre1_start, pair$cre2_start) - flank),
                 end   = max(pair$cre1_end, pair$cre2_end) + flank)
  cre1 <- list(start = pair$cre1_start, end = pair$cre1_end)
  cre2 <- list(start = pair$cre2_start, end = pair$cre2_end)

  res <- load_region(region, samples, paths$root, paths$fire_root,
                     fire_ver = if (is.null(paths$fire_ver)) "v0.1" else paths$fire_ver,
                     tabix_bin = paths$tabix_bin, span_source = span_source)
  labs <- label_reads(res, cre1, cre2, fire_overlap_fraction = fire_overlap_fraction)
  # display tracks only for the fibers that can be drawn
  track_args <- list(res, keys = labs[!is.na(config), key], ft_root = paths$ft_root,
                     hmm_root = paths$hmm_root, tabix_bin = paths$tabix_bin,
                     nuc_source = nuc_source, tf_source = tf_source, tf_root = paths$tf_root)
  if (!is.null(paths$hmm_label)) track_args$hmm_label <- paths$hmm_label
  res <- do.call(load_ft_tracks, track_args)
  counts <- coaccess_2x2(labs)

  # facet of every fiber: its sample, "pooled", or its haplotype
  facet_of <- switch(facet_by,
    sample = NULL,
    pooled = stats::setNames(rep("pooled", nrow(res$spans)), res$spans$key),
    hp     = stats::setNames(ifelse(is.na(res$spans$HP) | res$spans$HP == "", "UNK",
                                    res$spans$HP), res$spans$key))
  labs_facet <- labs
  if (!is.null(facet_of)) {
    present <- unique(unname(facet_of[labs$key[!is.na(labs$config)]]))
    hp_order <- c("H1", "H2", "UNK")
    facets <- if (facet_by == "pooled") "pooled" else
      c(intersect(hp_order, present), sort(setdiff(present, hp_order)))
    # replace the sample column of a fiber table by the fiber's facet
    relabel <- function(d) {
      if (!is.null(d) && nrow(d)) d[, sample_name := unname(facet_of[key])]
      d
    }
    for (nm in c("spans", "blocks", "elements", "m6a", "nuc", "size_fps")) res[[nm]] <- relabel(res[[nm]])
    labs_facet <- data.table::copy(labs)[, sample_name := unname(facet_of[key])]
    res$samples <- facets
  }

  # optional per-facet downsampling of the drawn fibers only
  labs_plot <- labs_facet
  n_shared <- sum(!is.na(labs_facet$config))
  if (!is.null(max_fibers_per_facet)) {
    set.seed(seed)
    shared <- labs_facet[!is.na(config)]
    drop <- unlist(lapply(split(shared$key, shared$sample_name), function(k)
      if (length(k) > max_fibers_per_facet) setdiff(k, sample(k, max_fibers_per_facet)) else character(0)),
      use.names = FALSE)
    labs_plot <- data.table::copy(labs_facet)
    labs_plot[key %in% drop, config := NA]
  }
  n_drawn <- sum(!is.na(labs_plot$config))

  # cCREs in the window; cre_track_types filters them but keeps the tested pair
  cres_here <- NULL
  if (!is.null(cres)) {
    cres_here <- data.table::as.data.table(cres)[chrom == region$chrom & end > region$start &
                                                   start < region$end]
    if (!is.null(cre_track_types)) {
      tested <- (cres_here$start == cre1$start & cres_here$end == cre1$end) |
                (cres_here$start == cre2$start & cres_here$end == cre2$end)
      cres_here <- cres_here[CRE_label %in% cre_track_types | tested]
    }
  }
  region_res <- coaccess_region_result(res, cre1, cre2, labs_plot, cres = cres_here)

  peaks_df <- region_res$peaks_df
  peaks_variant <- "tested"
  if (cre_track == "by_class" && !is.null(cres_here) && nrow(cres_here)) {
    pk <- as.data.frame(cres_here)
    cls <- factor(pk$CRE_label, levels = c(intersect(CCRE_CLASSES, pk$CRE_label),
                                           setdiff(unique(pk$CRE_label), CCRE_CLASSES)))
    pk <- pk[order(cls, pk$start), , drop = FALSE]
    peaks_df <- data.frame(chr = pk$chrom, start = pk$start, end = pk$end,
                           group = as.character(pk$CRE_label))
    peaks_variant <- "intervals"
  }

  sub <- sprintf("%s:%d-%d", region$chrom, region$start, region$end)
  if (!is.null(subtitle)) sub <- paste0(sub, "  |  ", subtitle)
  if (show_2x2)
    sub <- paste0(sub, "\n", sprintf(paste0("%d fibers span both cCREs: both %d | CRE1 only %d | ",
                                            "CRE2 only %d | neither %d | Fisher OR (table + 1) = %.2f, p = %.2g"),
      counts$n_shared, counts$both, counts$cre1_only, counts$cre2_only, counts$neither,
      counts$fisher_or, counts$fisher_p))
  if (n_drawn < n_shared)
    sub <- paste0(sub, sprintf("\ndrawn: %d of %d fibers (at most %d per facet, seed %d)",
                               n_drawn, n_shared, max_fibers_per_facet, seed))

  n_facets <- length(res$samples)
  if (is.null(heights)) {
    raster <- max(2, 0.025 * n_drawn + 0.3 * n_facets)
    n_rows <- if (peaks_variant == "intervals") length(unique(peaks_df$group)) else 1
    heights <- c(pileup = max(1.5, 1.2 * n_facets), peaks = 0.3 + 0.3 * n_rows,
                 reads = raster, fire_fiberHMM = raster)
  }
  if (is.null(colors)) colors <- cluster_palette(res$samples)
  if (is.null(y_labels))
    y_labels <- c(pileup = "m6A fraction", reads = "m6A", fire_fiberHMM =
      if (nuc_source == "fiberhmm") "FiberHMM footprints" else if (tf_source == "none")
        "ft nucleosomes + FIRE" else "ft nucleosomes + FIRE + FiberHMM TF")
  draw_order <- c("linker", "nucleosome", "FIRE element",
                  if (tf_source != "none") rev(region_res$size_levels))

  read_theme <- list(axis.ticks.y = ggplot2::element_blank(),
                     panel.grid.major.y = ggplot2::element_blank())
  p <- plot_region_panels(region_res, plot_name = plot_name, subtitle = sub,
    peaks_df = peaks_df, highlight = region_res$highlight,
    linewidth = linewidth, expand = TRUE, heights = heights,
    profile_options = list(colour_by = "group", colors = colors, y_col = "frac",
      linewidth = 0.4, facet_scales = "fixed", facet_space = "fixed", require_data = TRUE),
    read_options = list(tile_width = 8, tile_height = 0.85, backbone_col = BACKBONE_COL,
      arrows = FALSE, base_colors = c(A = M6A_COL), require_data = TRUE),
    peaks_options = list(variant = peaks_variant),
    footprint_options = list(draw_order = draw_order, backbone = FALSE, always = TRUE,
      legend_title = NULL, legend_drop = FALSE, legend_linewidth = 3),
    theme_options = list(base = "bw", base_size = 11,
      pileup = list(strip.text.y = ggplot2::element_text(angle = 0)),
      reads = read_theme, fire_fiberHMM = read_theme),
    y_labels = y_labels,
    panel_names = c(peaks = "cres", pileup = "m6a_prop", reads = "m6a", fire_fiberHMM = "reads"))

  # configuration bars from every fiber covering both cCREs
  bar_labels <- if (bar_by == "sample") labs else labs_facet
  bar_levels <- if (bar_by == "sample") samples else res$samples
  if (pooled_bar && length(bar_levels) > 1) {
    pooled <- data.table::copy(bar_labels[!is.na(config)])[, sample_name := "pooled"]
    bar_labels <- rbind(pooled, bar_labels)
    bar_levels <- c("pooled", bar_levels)
  }
  config_inputs <- configuration_proportion_inputs(bar_labels, bar_levels)
  if (is.null(bar_title))
    bar_title <- paste0(if (is.null(plot_name)) "cCRE pair" else plot_name,
                        ": configuration by ", if (bar_by == "sample") "sample" else facet_by)
  bar_theme <- if (length(bar_levels) > 6) theme_fiberseq("bw", base_size = 11,
    overrides = list(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5))) else
    theme_fiberseq("bw", base_size = 11)
  bars <- plot_stacked_proportion(config_inputs$rows, "sample_name", "config", CONFIG_COLS,
    position = "fill", width = .7, legend = list(drop = FALSE),
    totals = list(data = config_inputs$totals, x = "sample_name", y = 1.04, label = "lab",
      style = list(size = 3)),
    scales = list(ggplot2::scale_y_continuous(labels = scales::percent, limits = c(0, 1.08),
      breaks = c(0, .25, .5, .75, 1))),
    labels = list(x = NULL, y = "fibers spanning both cCREs", fill = "configuration",
      title = bar_title),
    theme = bar_theme)

  list(res = res, labels = labs, counts = counts, panels = p, bars = bars, region = region,
       height = sum(heights) + 1.5)
}


# ---------------------------------------------------------------------------
# One-call read-level region plot: extract the region when a script is given
# (cached per sample, see extract_region_results()), load it with
# load_region_results(), optionally regroup the reads and draw it with
# plot_region_panels(). Needs parsing_footprints_functions.r.
#
# Inputs:
#   region            - one row with chr, start, end (1-based inclusive window)
#   sample_names      - sample labels
#   out_root, outname - results live in <out_root>/<outname>/<sample>/parsed
#   script            - extract_region_result_macrophage.sh /
#                       extract_region_result_lcl.sh; NULL uses existing folders
#   regenerate        - re-run the script even when the outputs exist
#   load_options      - further load_region_results() arguments
#   group             - optional function(res) -> res, e.g. calling
#                       add_read_groups() or add_topic_clusters()
#   panel_options     - plot_region_panels() arguments after res, as a list or
#                       a function(res) returning one (e.g. for a subtitle built
#                       from the grouped reads)
# Output:
#   list(res, plot = plot_region_panels() result, result_dirs)
# ---------------------------------------------------------------------------
plot_region_example <- function(region, sample_names, out_root, outname, script = NULL,
                                regenerate = FALSE, load_options = list(), group = NULL,
                                panel_options = list()) {
  if (!exists("load_region_results", mode = "function"))
    stop("source parsing_footprints_functions.r before plot_region_example()")
  result_dirs <- if (is.null(script)) file.path(out_root, outname, sample_names, "parsed") else
    extract_region_results(sample_names, region, outname, out_root, script, regenerate = regenerate)
  res <- do.call(load_region_results, c(list(region = region, sample_names = sample_names,
                                              result_dirs = result_dirs), load_options))
  if (!is.null(group)) res <- group(res)
  if (is.function(panel_options)) panel_options <- panel_options(res)
  list(res = res, plot = do.call(plot_region_panels, c(list(res), panel_options)),
       result_dirs = result_dirs)
}


# ---------------------------------------------------------------------------
# Molecule panels: one row per molecule with its FIRE / linker segments,
# nucleosomes and FIRE-polished TF footprints drawn as rectangles, facetted by a
# read grouping, with optional colour bars left of the window (moved from
# 05_vis_fire_freq.Rmd; used by TF_enrichment.ipynb and
# plot_tf_cluster_profiles()). `ex` is one example row with chrom, start, end
# (tested region) and window_start, window_end.
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# Plotting row of each molecule within its facet, in the current row order.
#
# Inputs:
#   df        - one row per molecule
#   group_col - facet column
# Output:
#   df with y = 1, 2, ... within each value of group_col
# ---------------------------------------------------------------------------
stack_rows <- function(df, group_col) {
  df$y <- as.integer(ave(seq_len(nrow(df)), df[[group_col]], FUN = seq_along))
  df
}

# ---------------------------------------------------------------------------
# x range of the molecule panels: the window plus room for n_bars colour bars
# of width bar_width() separated by bar_gap().
#
# Inputs:
#   ex      - example row (window_start, window_end)
#   n_bars  - number of colour bars left of the window
#   n_right - number of colour bars right of the window
# Output:
#   bar_width(), bar_gap(): bp; molecule_xlim(): c(left, right), right =
#   window_end when n_right = 0
# ---------------------------------------------------------------------------
bar_width <- function(ex) 0.022 * (ex$window_end - ex$window_start)
bar_gap   <- function(ex) 0.006 * (ex$window_end - ex$window_start)
molecule_xlim <- function(ex, n_bars, n_right = 0L) {
  c(ex$window_start - n_bars * (bar_width(ex) + bar_gap(ex)) - bar_gap(ex),
    ex$window_end + if (n_right > 0) n_right * (bar_width(ex) + bar_gap(ex)) + bar_gap(ex) else 0)
}

# ---------------------------------------------------------------------------
# Per-cluster accessibility, molecule and heatmap figures for one set of TF
# footprint example regions (panel3C / panel3BC). For each example: an
# accessibility profile + molecule panel per Leiden cluster, saved alone,
# then combined side-by-side with the pooled read heatmap from
# plot_m6a_read_figure(layout = "fire"), saved combined. Uses cluster_palette(),
# plot_group_profile(), theme_fiberseq() and plot_m6a_read_figure() from this
# file; the remaining collaborators are supplied by the caller (TF_enrichment.ipynb
# passes its own R-stage helpers and this file's molecule panel functions).
#
# Inputs:
#   examples              - one row per example region (selection_TF, start,
#                           end, ...), see reference_result()
#   reference_result      - function(ex) -> clustering result with
#                           $assignments (RID, cluster, time, start, sample_name)
#                           and site_met_mat, as built by the caller
#   show_reads            - function(result) printing a read/cluster summary
#   example_dir           - function(ex) -> folder with retained_molecule_tracks.rds
#   example_figure_path   - function(ex, panel, description) -> output PDF path
#   plot_footprint_panels - function(accessibility, molecules, ex, n_bars,
#                           n_groups, n_molecules, subtitle) combining an
#                           accessibility profile with a molecule panel
#   molecule_tracks, add_read_groups, stack_rows, plot_smf_reads -
#                           per-read track data and the molecule panel
#                           (add_read_groups() from parsing_footprints_functions.r,
#                           the others from this file)
#   time_cols, time_levels - timepoint colours and factor levels
#   example_theme_settings - theme_fiberseq() overrides shared across panels
#   window_breaks         - function(ex) -> x axis breaks for ex's window
#   example_title         - function(ex) -> figure title
# Output:
#   invisible NULL; for each example, saves the panel3C cluster_footprints
#   and panel3BC combined PDFs via example_figure_path()
# ---------------------------------------------------------------------------
plot_tf_cluster_profiles <- function(examples, reference_result, show_reads, example_dir,
                                     example_figure_path, plot_footprint_panels,
                                     molecule_tracks, add_read_groups, stack_rows, plot_smf_reads,
                                     time_cols, time_levels, example_theme_settings, window_breaks,
                                     example_title) {
  for (i in seq_len(nrow(examples))) {
    ex <- examples[i, , drop = FALSE]
    result <- reference_result(ex)
    show_reads(result)
    a <- result$assignments
    cl_cols <- cluster_palette(levels(a$cluster))
    res_ex <- readRDS(file.path(example_dir(ex), "retained_molecule_tracks.rds"))
    stopifnot(setequal(as.character(res_ex$rids_df$RID), a$RID))
    tracks <- molecule_tracks(res_ex)
    rows_C <- a[order(a$cluster, a$time, a$start, a$RID), ]
    res_cl <- add_read_groups(res_ex, labels = setNames(as.character(a$cluster), a$RID),
                              group_col = "cluster", group_levels = levels(a$cluster), verbose = FALSE)
    rows_C2 <- stack_rows(rows_C, "cluster")
    n_C2 <- table(rows_C2$cluster)
    lab_C2 <- setNames(sprintf("%s\nn = %d", names(n_C2), as.integer(n_C2)), names(n_C2))
    pC2_mol <- plot_smf_reads(rows_C2, tracks, region = ex, coordinates = "identity", interval_coordinates = "edges", group_col = "cluster", group_labels = lab_C2,
                              bar_cols = c("cluster", "time"),
                              bar_palette = c(cl_cols, time_cols), legend_extra = time_levels,
                              breaks = window_breaks(ex), theme_overrides = example_theme_settings)
    pC2_accessibility <- local({
      .profile_args <- list(pileup = res_cl$pileup,
    ex = ex,
    group_col = "cluster",
    group_levels = levels(a$cluster),
    group_cols = cl_cols,
    n_reads = n_C2)
      pileup <- .profile_args$pileup
      ex <- .profile_args$ex
      group_col <- .profile_args$group_col
      group_levels <- .profile_args$group_levels
      group_cols <- .profile_args$group_cols
      n_reads <- .profile_args$n_reads
          stopifnot(all(group_levels %in% names(n_reads)))
          pileup$accessibility_group <- factor(as.character(pileup[[group_col]]),
                                                levels = group_levels)
          stopifnot(!anyNA(pileup$accessibility_group))
          strip <- setNames(sprintf("%s\nn = %d", group_levels,
                                    as.integer(n_reads[group_levels])), group_levels)
          plot_group_profile(pileup, group_col = "accessibility_group", style = "area",
            y_col = "frac", mapping = aes(pos, frac),
            highlight = list(xmin = ex$start, xmax = ex$end, fill = "grey88", position = "under"),
            layers = list(list(geom = "area", mapping = aes(fill = accessibility_group), alpha = 0.9),
              list(geom = "line", linewidth = 0.25, colour = "grey15"))) +
            facet_grid(accessibility_group ~ ., labeller = as_labeller(strip)) +
            scale_fill_manual(values = group_cols, guide = "none") +
            scale_x_continuous(breaks = window_breaks(ex), labels = scales::comma) +
            scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
            labs(x = NULL, y = "m6A fraction (observed sites)") +
            theme_fiberseq("classic", base_size = 9, overrides = example_theme_settings) +
            theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
                  axis.line.x = element_blank())

    })
    pC2 <- plot_footprint_panels(pC2_accessibility, pC2_mol, ex, n_bars = 2L,
      n_groups = nlevels(a$cluster), n_molecules = nrow(rows_C2),
      subtitle = sprintf(paste0("Accessibility by Leiden cluster; %s motif positions; tested FIRE; ",
                                "all %d full-span molecules by cluster\n",
                                "Left bars = cluster, time; molecules ordered by time then read start; ",
                                "dashed lines = tested region"), ex$selection_TF, nrow(rows_C2)))
    h_C2 <- pC2$height
    path_C2 <- example_figure_path(ex, "panel3C", "cluster_footprints")
    ggsave(path_C2, pC2$plot, width = 8.5, height = h_C2, limitsize = FALSE)
    print(head(res_cl$pileup))
    print(head(rows_C2[, c("RID", "cluster", "time", "start", "y")]))
    print(n_C2)

    h_C1 <- min(14, 3 + 0.02 * nrow(rows_C))
    h_C <- max(h_C1, h_C2)
    g_C1 <- grid::grid.grabExpr(plot_m6a_read_figure(result, layout = "fire", rows = rows_C, window = ex,
    group_colors = cl_cols, timepoint_cols = time_cols, ticks = window_breaks(ex),
    title = example_title(ex), draw = TRUE, use_raster = FALSE, profiles = "none"),
                                width = 9, height = h_C)
    pC <- cowplot::plot_grid(
      cowplot::plot_grid(NULL, NULL, nrow = 1, rel_widths = c(9, 8.5), labels = c("C1", "C2")),
      cowplot::plot_grid(g_C1, patchwork::patchworkGrob(pC2$plot), nrow = 1, rel_widths = c(9, 8.5)),
      ncol = 1, rel_heights = c(0.3, h_C))
    path_C <- example_figure_path(ex, "panel3BC", "combined")
    ggsave(path_C, pC, width = 17.5, height = h_C + 0.3, limitsize = FALSE)
    cat("Saved", path_C2, "and", path_C, "\n")
  }
  invisible(NULL)
}


# ===========================================================================
# Locus context: gene models, Rao 2014 GM12878 loops/domains and their tracks,
# moved unchanged from co-accessibility/LCL/allele_specific_co_access/hap_sele_access_plots.r
# so the allele-specific co-access and Pol II clustering reports share them;
# plot_m6a_read_figure() draws them.
# These use data.table and unqualified ggplot2 calls: attach both first.
# ===========================================================================

# Exon rows (BED coordinates) of each protein-coding and lncRNA gene's Ensembl_canonical transcript.
#################################################
# load canonical transcript exons
#################################################
# Extract protein-coding and lncRNA Ensembl_canonical exons from GENCODE.
# Convert to BED coordinates and retain gene, transcript, and strand annotations.
load_canonical_gene_models = function(gtf) {
  awk = '$3 == "exon" && $9 ~ /Ensembl_canonical/ && $9 ~ /gene_type "(protein_coding|lncRNA)"/ {print $1, $4 - 1, $5, $7, $9}'
  exons = fread(cmd = paste("zcat", shQuote(gtf), "| awk -F'\\t' -v OFS='\\t'", shQuote(awk)),
    header = FALSE, sep = "\t", quote = "", col.names = c("chrom", "start", "end", "strand", "attr"))
  exons[, `:=`(gene_name = sub('.*gene_name "([^"]+)".*', "\\1", attr),
    gene_type = sub('.*gene_type "([^"]+)".*', "\\1", attr),
    transcript_id = sub('.*transcript_id "([^"]+)".*', "\\1", attr), attr = NULL)]
  exons[]
}

# Rao et al. 2014 GM12878 HiCCUPS loops and Arrowhead domains lifted to hg38
# (rao2014_GM12878/liftover_to_hg38.sh). loopN = row N of the lifted loop list. Rao's motif
# columns are 1-based starts (sequence = hg38[motif_x1 - 1, motif_x2 - 1)); stored here as BED.
#################################################
# load lifted GM12878 loop and domain annotations
#################################################
# Read hg38 HiCCUPS loops, CTCF motifs, and Arrowhead domains.
# Validate unique loop/motif keys and attach motif information to loop anchors.
load_rao_hg38 = function(dir) {
  read = function(name) fread(file.path(dir, paste0("GSE63525_GM12878_primary+replicate_", name, ".hg38.txt.gz")))
  key = c("chr1", "x1", "x2", "y1", "y2")
  loops = read("HiCCUPS_looplist")[, ..key][, loop_id := paste0("loop", .I)]
  motifs = read("HiCCUPS_looplist_with_motifs")[, c(key, "motif_x1", "motif_x2", "orientation_1",
    "motif_y1", "motif_y2", "orientation_2"), with = FALSE]
  stopifnot(!anyDuplicated(loops[, ..key]), !anyDuplicated(motifs[, ..key]))
  loops = merge(loops, motifs, by = key, all.x = TRUE)[order(as.integer(sub("loop", "", loop_id)))]
  loops[, convergent := fifelse(is.na(orientation_1) | is.na(orientation_2), NA,
    orientation_1 == "p" & orientation_2 == "n")]
  strand = c(p = "+", n = "-")
  side = function(s, e, ms, me, o, os, oe, label) loops[, .(loop_id, side = label, chrom = chr1,
    start = get(s), end = get(e), motif_start = get(ms) - 1L, motif_end = get(me) - 1L,
    motif_strand = unname(strand[get(o)]), partner = paste0(chr1, ":", get(os), "-", get(oe)),
    loop_size = y1 - x1, convergent)]
  anchors = rbind(side("x1", "x2", "motif_x1", "motif_x2", "orientation_1", "y1", "y2", "A"),
    side("y1", "y2", "motif_y1", "motif_y2", "orientation_2", "x1", "x2", "B"))
  domains = read("Arrowhead_domainlist")[, .(chrom = chr1, start = x1, end = x2)]
  edges = unique(rbind(domains[, .(chrom, pos = start)], domains[, .(chrom, pos = end)]))
  list(loops = loops, anchors = anchors, domains = domains, edges = edges)
}

# Shared look of the browser tracks: no y axis; each track sets its own x range.
#################################################
# set the gene and chromatin-context theme
#################################################
# Return a compact cowplot theme shared by the domain/CTCF figure tracks.
domain_ctcf_theme = function() cowplot::theme_cowplot(font_size = 9) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank(),
    axis.title.y = element_text(angle = 0, vjust = .5, size = 8), plot.margin = margin(2, 5, 2, 5))

# Canonical transcripts overlapping win_chrom:[win_start, win_end) (BED), packed into rows: intron
# line with strand chevrons, exon boxes, gene name. With region, x is SNP-relative bp
# (plot_positions()); otherwise genomic Mb. A zoom window without transcripts names the nearest
# protein-coding TSS. Returns list(plot, rows).
#################################################
# draw canonical gene structures in a genomic window
#################################################
# Select overlapping transcripts and draw exons, introns, and strand arrows.
# Use genomic Mb or SNP-relative coordinates and return the plot plus its row count.
plot_gene_track = function(models, win_chrom, win_start, win_end, xlim, region = NULL, focus = NULL) {
  to_x = function(pos) if (is.null(region)) pos / 1e6 else plot_positions(pos, region)
  tx = models[chrom == win_chrom, .(start = min(start), end = max(end)),
    by = .(gene_name, gene_type, strand, transcript_id)]
  shown = tx[start < win_end & end > win_start][order(start)]
  p = ggplot() + scale_x_continuous(expand = c(0, 0)) + coord_cartesian(xlim = xlim) +
    labs(x = NULL, y = "Genes") + domain_ctcf_theme()
  if (!is.null(focus)) p = p + annotate("rect", xmin = to_x(focus[1] + 1), xmax = to_x(focus[2]),
    ymin = -Inf, ymax = Inf, fill = "#FFFF00", alpha = .35)
  if (!nrow(shown)) {
    label = "No canonical transcript in window"
    if (!is.null(region)) {
      tss = tx[gene_type == "protein_coding", .(gene_name, tss = fifelse(strand == "+", start + 1L, end))]
      near = tss[which.min(abs(tss - region$focal_pos))]
      label = sprintf("%s; nearest protein-coding TSS: %s at %s:%s (%+.0f kb from SNP)", label,
        near$gene_name, win_chrom, format(near$tss, big.mark = ","), (near$tss - region$focal_pos) / 1e3)
    }
    return(list(plot = p + annotate("text", x = mean(xlim), y = 0, size = 3, label = label) +
      scale_y_continuous(limits = c(-1, 1)), rows = 1L))
  }
  # greedy packing; the gap leaves room for the name
  gap = .12 * (win_end - win_start)
  row_end = numeric()
  shown[, row := 0L]
  for (i in seq_len(nrow(shown))) {
    r = which(row_end + gap < shown$start[i])[1]
    if (is.na(r)) r = length(row_end) + 1L
    row_end[r] = shown$end[i]
    set(shown, i, "row", r)
  }
  shown[, `:=`(left = to_x(pmax(start, win_start) + 1), right = to_x(pmin(end, win_end)))]
  exons = merge(models[chrom == win_chrom & start < win_end & end > win_start,
    .(transcript_id, xmin = to_x(pmax(start, win_start) + 1), xmax = to_x(pmin(end, win_end)))],
    shown[, .(transcript_id, row)], by = "transcript_id")
  orientation = if (is.null(region)) 1 else plot_anchor(region)$direction
  step = diff(xlim) / 40
  chevrons = shown[, .(x = seq(min(left, right), max(left, right), by = step)), by = .(transcript_id, row, strand)]
  chevrons[, xend := x + fifelse(strand == "+", 1, -1) * orientation * .35 * step]
  name = if (is.null(region)) shown$gene_name else paste0(shown$gene_name, " (", shown$strand, ")")
  p = p + geom_segment(data = shown, aes(x = left, xend = right, y = -row, yend = -row),
      color = "grey30", linewidth = .3) +
    geom_segment(data = chevrons, aes(x = x, xend = xend, y = -row, yend = -row), color = "grey30",
      linewidth = .3, arrow = arrow(length = unit(1, "mm"), type = "open")) +
    geom_rect(data = exons, aes(xmin = xmin, xmax = xmax, ymin = -row - .22, ymax = -row + .22),
      fill = "#1F3A93") +
    annotate("text", x = (shown$left + shown$right) / 2, y = -shown$row + .45, label = name,
      size = 2.6, fontface = "italic") +
    scale_y_continuous(limits = c(-max(shown$row) - .5, -.3))
  list(plot = p, rows = max(shown$row))
}

# Context tracks over chrom:[start, end): HiCCUPS loops with both anchors in view as arcs between
# anchor midpoints (loops with an anchor in focus coloured and labelled), anchors and CTCF motif
# arrows at the base; Arrowhead domains as triangles with edge ticks.
#################################################
# draw broad chromatin loop and domain context
#################################################
# Display overlapping loops and domains around the pair window.
# Highlight relevant anchors and mark the zoomed CRE-pair interval.
# tracks: any of "loops" (arcs and anchors), "ctcf" (motif arrows at loop anchors) and "domains";
# returns loops (drawn for loops or ctcf) and domains, each only when requested.
plot_loop_domain = function(rao, win_chrom, win_start, win_end, focus,
                            tracks = c("loops", "domains", "ctcf")) {
  xlim = c(win_start, win_end) / 1e6
  band = annotate("rect", xmin = (focus[1] + 1) / 1e6, xmax = focus[2] / 1e6, ymin = -Inf, ymax = Inf,
    fill = "#FFFF00", alpha = .35)
  loops = rao$loops[chr1 == win_chrom & x1 >= win_start & y2 <= win_end]
  loops[, focal := (x1 < focus[2] & x2 > focus[1]) | (y1 < focus[2] & y2 > focus[1])]
  tallest = max(c(loops$y1 - loops$x1, 1))
  arc_t = seq(0, pi, length.out = 60)
  arcs = loops[, .(x = ((x1 + x2 + y1 + y2) / 4 - (y1 + y2 - x1 - x2) / 4 * cos(arc_t)) / 1e6,
    y = (y1 - x1) / tallest * sin(arc_t)), by = .(loop_id, focal)]
  anchors = rao$anchors[loop_id %in% loops$loop_id]
  anchors[, focal := loop_id %in% loops[focal == TRUE, loop_id]]
  motifs = unique(anchors[!is.na(motif_start), .(motif_start, motif_end, motif_strand)])
  arrow_bp = .012 * (win_end - win_start)
  labels = loops[focal == TRUE, .(x = (x1 + x2 + y1 + y2) / 4e6, y = (y1 - x1) / tallest + .1,
    label = sprintf("%s (%.0f kb%s)", loop_id, (y1 - x1) / 1e3,
      fifelse(is.na(convergent), "", fifelse(convergent, ", convergent CTCF", ", not convergent"))))]
  colors = c("TRUE" = "#B2182B", "FALSE" = "grey70")
  show_loops = "loops" %in% tracks
  show_ctcf = "ctcf" %in% tracks
  p_loops = ggplot() + band
  if (show_loops) p_loops = p_loops +
    geom_path(data = arcs, aes(x, y, group = loop_id, color = as.character(focal)), linewidth = .4) +
    geom_rect(data = anchors, aes(xmin = (start + 1) / 1e6, xmax = end / 1e6, ymin = -.12, ymax = -.02,
      fill = as.character(focal)))
  if (show_ctcf) p_loops = p_loops +
    geom_segment(data = motifs, aes(x = (motif_start + motif_end) / 2e6,
      xend = ((motif_start + motif_end) / 2 + fifelse(motif_strand == "+", arrow_bp, -arrow_bp)) / 1e6,
      y = -.22, yend = -.22, color = motif_strand), linewidth = .5,
      arrow = arrow(length = unit(1.3, "mm"), type = "closed"))
  if (show_loops) p_loops = p_loops +
    geom_text(data = labels, aes(x, y, label = label), size = 2.5, color = colors[["TRUE"]])
  loops_label = if (show_loops && show_ctcf) "HiCCUPS\nloops\n(CTCF motif\narrows)" else
    if (show_loops) "HiCCUPS\nloops" else "CTCF motifs\n(loop\nanchors)"
  p_loops = p_loops +
    scale_color_manual(values = c(colors, "+" = "#D6604D", "-" = "#4393C3"), guide = "none") +
    scale_fill_manual(values = colors, guide = "none") +
    scale_x_continuous(expand = c(0, 0)) + scale_y_continuous(limits = c(-.3, 1.25)) +
    coord_cartesian(xlim = xlim) + labs(x = NULL, y = loops_label) +
    domain_ctcf_theme()
  if (show_loops && !nrow(loops)) p_loops = p_loops + annotate("text", x = mean(xlim), y = .5, size = 3,
    label = "No HiCCUPS loop with both anchors in this window")
  if (!show_loops && show_ctcf && !nrow(motifs)) p_loops = p_loops + annotate("text", x = mean(xlim),
    y = .5, size = 3, label = "No CTCF motif at a HiCCUPS loop anchor in this window")
  domains = rao$domains[chrom == win_chrom & start < win_end & end > win_start]
  widest = max(c(domains$end - domains$start, 1))
  triangles = domains[, .(x = c(start, (start + end) / 2, end) / 1e6, y = c(0, (end - start) / widest, 0)),
    by = .(id = paste(start, end))]
  edges = rao$edges[chrom == win_chrom & pos >= win_start & pos <= win_end]
  p_domains = ggplot() + band +
    geom_polygon(data = triangles, aes(x, y, group = id), fill = "grey60", alpha = .25,
      color = "grey35", linewidth = .25) +
    geom_segment(data = edges, aes(x = pos / 1e6, xend = pos / 1e6, y = -.12, yend = 0),
      color = "grey20", linewidth = .3) +
    scale_x_continuous(expand = c(0, 0)) + scale_y_continuous(limits = c(-.15, 1.05)) +
    coord_cartesian(xlim = xlim) +
    labs(x = paste0(win_chrom, " position (Mb, hg38)"), y = "Arrowhead\ndomains") + domain_ctcf_theme()
  out = list()
  if (show_loops || show_ctcf) out$loops = p_loops
  if ("domains" %in% tracks) out$domains = p_domains
  out
}

# ===========================================================================
# Genotype-split molecules at a focal SNP (27 phased LCL samples): sample
# manifest, donor VCF genotypes, and the SNP / CRE-pair locus figure drawn with
# plot_m6a_read_figure(). Moved from co-accessibility/LCL/allele_specific_co_access/hap_sele_access_plots.r.
# Need data.table, ggplot2, parsing_footprints_functions.r (load_region(),
# assemble_region_m6a()) and leiden_manhattan_plots.r sourced.
# ===========================================================================
#################################################
# load the 27 phased samples for molecule plots
#################################################
# Read donor and phasing paths directly from the phased CSV, then derive the
# per-sample file paths required by the shared molecule readers.
# Reject another cohort rather than silently including unphased samples.
allele_specific_sample_manifest = function(config) {
  canonical_path = "/project/spott/1_Shared_projects/LCL_Fiber_seq/Data/LCL_sample_metatable_merged_phased_27samples.csv"
  path = if (is.null(config$sample_metatable)) canonical_path else config$sample_metatable
  samples = fread(path, colClasses = "character", na.strings = "")
  required = c("sample_name", "cell_line", "fire_dir", "phasing_dir", "phased_vcf_file")
  if (!all(required %in% names(samples)) || nrow(samples) != 27L ||
      anyDuplicated(samples$sample_name) || anyNA(samples[, ..required]))
    stop("phasing requires exactly 27 unique phased samples with complete paths.")
  canonical = fread(canonical_path, colClasses = "character")
  if (!setequal(samples$sample_name, canonical$sample_name))
    stop("phased sample names must match the canonical 27 phased samples.")
  canonical = canonical[match(samples$sample_name, sample_name)]
  if (!identical(as.data.frame(samples[, ..required]), as.data.frame(canonical[, ..required])))
    stop("phased donor and phasing paths must match the phased sheet.")
  samples[, `:=`(donor = cell_line,
    cram_path = file.path(fire_dir, paste0(sample_name, "-fire-v0.1-filtered.cram")),
    peaks_path = file.path(fire_dir, paste0(sample_name, "-fire-v0.1-peaks.bed.gz")),
    elements_path = file.path(fire_dir, "additional-outputs-v0.1/fire-peaks", paste0(sample_name, "-v0.1-fire-elements.bed.gz")),
    spans_path = file.path(config$root, sample_name, paste0(sample_name, ".read_spans.bed.gz")),
    blocks_path = file.path(config$root, sample_name, paste0(sample_name, ".aligned_blocks.bed.gz")))]
  samples
}

# Donor genotype at the exact PASS biallelic SNV chrom:pos ref>alt from the donor's (cell_line)
# GT column: "hom_ref", "het" (phased or unphased 0/1, 1/0), "hom_alt" or "uncalled" (missing,
# filtered, non-SNV or allele-mismatched records). An absent donor column or conflicting records
# stop; there is no read-count fallback. Pure R (Rsamtools tabix).
focal_vcf_genotype = function(vcf, cell_line, chrom, pos, ref, alt) {
  if (nchar(ref) != 1L || nchar(alt) != 1L || ref == alt) return("uncalled")
  header = Rsamtools::headerTabix(vcf)$header
  column = match(cell_line, strsplit(header[length(header)], "\t", fixed = TRUE)[[1]])
  if (is.na(column) || column <= 9L) stop("Donor ", cell_line, " is absent from VCF ", vcf)
  lines = Rsamtools::scanTabix(vcf, param = GenomicRanges::GRanges(chrom, IRanges::IRanges(pos, pos)))[[1]]
  calls = character()
  for (line in lines) {
    f = strsplit(line, "\t", fixed = TRUE)[[1]]
    if (as.integer(f[2]) != pos || f[4] != ref || f[5] != alt ||
        !"PASS" %in% strsplit(f[7], ";", fixed = TRUE)[[1]]) next
    gt = strsplit(f[column], ":", fixed = TRUE)[[1]][match("GT", strsplit(f[9], ":", fixed = TRUE)[[1]])]
    a = if (is.na(gt)) NA_character_ else strsplit(gt, "[/|]")[[1]]
    calls = c(calls, if (identical(a, c("0", "0"))) "hom_ref" else if (identical(a, c("1", "1"))) "hom_alt" else
      if (identical(sort(a), c("0", "1"))) "het" else "uncalled")
  }
  calls = unique(calls)
  if (length(calls) > 1L) stop("Conflicting GTs for ", cell_line, " at ", chrom, ":", pos, ":", ref, ":", alt)
  if (length(calls)) calls else "uncalled"
}

# Names of the primary alignments of `bam` that cover chrom:pos (1-based); secondary and supplementary
# alignments are skipped. Pure R (Rsamtools/GenomicAlignments; BAM, since Rsamtools cannot read CRAM).
focal_read_names = function(bam, chrom, pos) {
  param = Rsamtools::ScanBamParam(which = GenomicRanges::GRanges(chrom, IRanges::IRanges(pos, pos)),
    what = "qname", flag = Rsamtools::scanBamFlag(isSecondaryAlignment = FALSE, isSupplementaryAlignment = FALSE))
  unique(S4Vectors::mcols(GenomicAlignments::readGAlignments(bam, param = param))$qname)
}

# Read-level phasing helpers (cache_lcl_haplotags(), lcl_focal_allele_reads()) used by pair_genotype_calls()
source("/project/spott/cshan/fiber-seq/code/haplotype_phasing/LCL_phasing.r")

# Donor genotypes (focal_vcf_genotype(), from each donor's phased_vcf_file) and the REF/ALT allele of
# heterozygous donors' reads at region$chr:region$focal_pos region$ref>region$alt for every sample in
# `manifest` (allele_specific_sample_manifest()). A het donor's read is REF or ALT by read-level phasing, as in
# lcl_filter_focal_heterozygotes() (lcl_focal_allele_reads(), haplotype_phasing/LCL_phasing.r): the read has
# a HiPhase haplotag in the phase block holding the SNV and the donor's phased VCF is 0|1 or 1|0 there; the
# base the read carries is not used. reads: sample_name and read_name of the reads to label; NULL = every
# primary alignment covering the SNV in each sample's bam_file. Output: list(calls = sample_name, donor,
# n_ref, n_alt (phased REF and ALT reads; 0 for donors that are not het), alt_fraction, genotype; alleles =
# sample_name, read_name, allele ("ref" | "alt") of het donors' phased reads).
pair_genotype_calls = function(region, manifest, reads = NULL) {
  stopifnot(all(c("sample_name", "donor", "cell_line", "phased_vcf_file", "bam_file", "phasing_dir") %in%
    names(manifest)))
  genotype = vapply(seq_len(nrow(manifest)), function(i) focal_vcf_genotype(manifest$phased_vcf_file[i],
    manifest$cell_line[i], region$chr, region$focal_pos, region$ref, region$alt), character(1))
  if (is.null(reads)) reads = rbindlist(lapply(seq_len(nrow(manifest)), function(i) data.table(
    sample_name = manifest$sample_name[i], read_name = focal_read_names(manifest$bam_file[i], region$chr,
      region$focal_pos))))
  # only het donors' reads can be REF or ALT reads
  het_rows = which(genotype == "het")
  het = as.data.frame(manifest)[het_rows, , drop = FALSE]
  reads = unique(as.data.table(reads)[sample_name %in% het$sample_name, .(sample_name, read_name)])
  alleles = data.table(sample_name = character(), read_name = character(), allele = character())
  if (nrow(reads)) {
    focal = data.frame(region_id = if (is.null(region$region_id)) "focal_snv" else region$region_id,
      chr = region$chr, analysis_start = region$focal_pos, analysis_end = region$focal_pos,
      focal_pos = region$focal_pos, focal_snp = paste0(region$chr, ":", region$focal_pos),
      ref = region$ref, alt = region$alt)
    reads = data.frame(sample_name = reads$sample_name, original_RID = reads$read_name)
    cache_dir = tempfile("pair_genotype_haplotags_")
    on.exit(unlink(cache_dir, recursive = TRUE), add = TRUE)
    phase_cache = cache_lcl_haplotags(het, list(list(rids_df = reads)), NA_character_, cache_dir, reuse = FALSE)
    labeled = lcl_focal_allele_reads(reads, focal, het, phase_cache)$reads[, c("sample_name", "original_RID",
      "allele_label", "retained_for_analysis")]
    labeled = labeled[labeled$retained_for_analysis, , drop = FALSE]
    base = sub("^.*: ", "", labeled$allele_label)
    stopifnot(all(base %in% c(region$ref, region$alt)))
    alleles = data.table(sample_name = labeled$sample_name, read_name = labeled$original_RID,
      allele = fifelse(base == region$ref, "ref", "alt"))
  }
  calls = merge(manifest[, .(sample_name, donor)],
    alleles[, .(n_ref = sum(allele == "ref"), n_alt = sum(allele == "alt")), by = sample_name],
    by = "sample_name", all.x = TRUE)
  calls[is.na(n_ref), `:=`(n_ref = 0L, n_alt = 0L)]
  calls[, alt_fraction := n_alt / (n_ref + n_alt)]
  calls = merge(calls, data.table(sample_name = manifest$sample_name, genotype = genotype),
    by = "sample_name", all.x = TRUE)
  list(calls = calls[order(as.integer(sub("^AL-?([0-9]+).*$", "\\1", sample_name)))], alleles = alleles)
}

# One PDF per SNP locus: 
# (genes; HiCCUPS loops, CTCF motifs and Arrowhead domains only when requested) over the region
# window (genes, the requested Rao features, cCRE bands when requested, the SNP mark, per-base m6A
# by genotype group, m6A molecules). Reads: full-span molecules of the 27 phased
# samples that are primary alignments covering the whole window (optionally restricted to `keys`,
# "<sample_name> <read>"). Groups: hom-REF donors, het donors' REF and ALT reads by HiPhase haplotag
# (pair_genotype_calls()), hom-ALT donors. No clustering.

#################################################
# plot genotype-grouped molecules around a focal SNP
#################################################
# Supply either chrom/pos/ref/alt/snp_id/gene (SNP +/- flank_bp) or an explicit
# region and file. SNP inputs keep the automatic title and filename under output_dir;
# file, title, snp_label and window_name can override those defaults.
# region: one-row data.frame with region_id, chr, start (0-based), end, focal_pos, focal_snp, ref,
# alt, analysis_start, analysis_end, width, annotation. Optional tracks, drawn only when TRUE:
# loops (HiCCUPS loop arcs and anchors), domains (Arrowhead domains and edges), ctcf (CTCF motif
# arrows at loop anchors), cre_bands (cCRE boxes: `bands` (start 0-based, end, label, color), or
# every cCRE overlapping the window from config$root/universe/cre_universe.bed). rao: a
# load_rao_hg38() result, loaded from rao_dir when NULL and a Rao track is requested.
# config: list with root, fire_root, tabix, code_root (sample_metatable optional).
# snp_label labels the SNP diamond.
plot_snp_genotype_molecules = function(chrom = NULL, pos = NULL, ref = NULL, alt = NULL,
    snp_id = NULL, gene = NULL, output_dir = NULL, flank_bp = config$locus_flank_bp,
    loops = FALSE, domains = FALSE, ctcf = FALSE, cre_bands = FALSE, bands = NULL,
    context_flank_bp = 250000, config = params, models = gene_models, rao = NULL,
    region = NULL, file = NULL, keys = NULL, snp_label = NULL, window_name = NULL,
    rao_dir = "/project/spott/cshan/annotations/LCL_public_data/rao2014_GM12878/hg38",
    title = NULL) {
  if (is.null(region)) {
    fields = list(chrom = chrom, pos = pos, ref = ref, alt = alt, snp_id = snp_id, gene = gene)
    if (any(!vapply(fields, function(x) length(x) == 1L && !is.na(x) && nzchar(as.character(x)), logical(1))))
      stop("Supply chrom, pos, ref, alt, snp_id and gene, or supply region and file.")
    if (!is.numeric(pos) || !is.finite(pos) || pos < 1 || pos != floor(pos) ||
        length(flank_bp) != 1L || !is.numeric(flank_bp) || !is.finite(flank_bp) ||
        flank_bp < 0 || flank_bp != floor(flank_bp))
      stop("pos must be a positive integer and flank_bp a nonnegative integer.")
    region = data.frame(region_id = paste0(gene, "_", snp_id), region_type = "snp",
      chr = chrom, start = pos - 1L - flank_bp, end = pos + flank_bp,
      focal_pos = as.integer(pos), focal_snp = snp_id, ref = ref, alt = alt)
    region$analysis_start = region$start + 1L
    region$analysis_end = region$end
    region$width = region$end - region$start
    region$annotation = sprintf("%s | %s (%s:%s %s/%s)\n%s:%s-%s (hg38), SNP +/- %s bp",
      gene, snp_id, chrom, format(pos, big.mark = ","), ref, alt, chrom,
      format(region$analysis_start, big.mark = ","), format(region$analysis_end, big.mark = ","),
      format(flank_bp, big.mark = ","))
    if (is.null(file)) {
      if (length(output_dir) != 1L || is.na(output_dir) || !nzchar(output_dir))
        stop("Supply output_dir or file for SNP-coordinate input.")
      file = file.path(output_dir, paste0("LCL_", gsub("[^A-Za-z0-9_.-]+", "_", gene), "_", snp_id,
        "_genotype_molecules.pdf"))
    }
    if (is.null(snp_label)) snp_label = sprintf("%s %s/%s", snp_id, ref, alt)
    if (is.null(window_name)) window_name = "SNP window"
  } else {
    if (any(vapply(list(chrom, pos, ref, alt, snp_id, gene), function(x) !is.null(x), logical(1))))
      stop("Supply either region or SNP-coordinate arguments, not both.")
    if (is.null(window_name)) window_name = "window"
  }
  if (length(file) != 1L || is.na(file) || !nzchar(file))
    stop("Supply an output file for the genotype figure.")
  if (is.null(title)) title = region$annotation
  stopifnot(is.null(bands) || cre_bands)
  rao_tracks = c("loops", "domains", "ctcf")[c(loops, domains, ctcf)]
  if (length(rao_tracks) && is.null(rao)) rao = load_rao_hg38(rao_dir)
  if (!length(rao_tracks)) rao = NULL
  if (cre_bands && is.null(bands)) {
    cres = fread(file.path(config$root, "universe", "cre_universe.bed"),
      col.names = c("chrom", "start", "end", "CRE_ID", "CRE_label"))[
      chrom == region$chr & start < region$end & end > region$start]
    classes = sub("-.*", "", cres$CRE_label)
    bands = data.frame(start = cres$start, end = cres$end, label = cres$CRE_label,
      color = ifelse(is.na(CCRE_COLORS[classes]), "grey40", CCRE_COLORS[classes]))
  }
  if (!cre_bands) bands = NULL
  manifest = allele_specific_sample_manifest(config)
  if (is.null(keys)) {
    window = list(chrom = region$chr, start = region$start, end = region$end)
    spans = load_region(window, manifest$sample_name, config$root, config$fire_root,
      tabix_bin = config$tabix, span_source = "aligned_blocks")
    keys = spans$spans[start <= window$start & end >= window$end, key]
  }
  m6a = assemble_region_m6a(as.data.frame(manifest), region, full_span = TRUE, matrix_dir = NULL, reuse = FALSE)
  a = as.data.table(m6a$rids_df)
  a[, key := paste(sample_name, original_RID)]
  a = a[key %in% keys]
  a[, donor := manifest$donor[match(sample_name, manifest$sample_name)]]

  # genotype groups
  genotypes = pair_genotype_calls(region, manifest, reads = a[, .(sample_name, read_name = original_RID)])
  group_labels = c(hom_ref = paste0(region$ref, region$ref),
    het_ref = paste0(region$ref, region$alt, ": ", region$ref, " reads"),
    het_alt = paste0(region$ref, region$alt, ": ", region$alt, " reads"),
    hom_alt = paste0(region$alt, region$alt))
  group_colors = setNames(c("#E6550D", "#FDBE85", "#9ECAE1", "#3182BD"), group_labels)
  phased_alleles = genotypes$alleles[, setNames(allele, paste(sample_name, read_name))]
  a[, genotype := genotypes$calls$genotype[match(sample_name, genotypes$calls$sample_name)]]
  a[, allele := unname(phased_alleles[key])]
  a[, group := fcase(genotype == "hom_ref", "hom_ref", genotype == "hom_alt", "hom_alt",
    genotype == "het" & allele == "ref", "het_ref", genotype == "het" & allele == "alt", "het_alt")]
  het_phased_rate = a[genotype == "het", mean(!is.na(allele))]
  n_excluded = a[is.na(group), .N]
  a = a[!is.na(group)]
  a[, cluster := droplevels(factor(group_labels[group], levels = group_labels))]
  group_sizes = a[, .(molecules = .N, samples = uniqueN(sample_name), donors = uniqueN(donor)),
    by = cluster][order(cluster)]
  missing = setdiff(group_labels, levels(a$cluster))
  result = list(region = region, assignments = as.data.frame(a),
    site_met_mat = m6a$met_mat[a$RID, , drop = FALSE])

  # figure: plot_m6a_read_figure(); the bands are a cCRE track and yellow shading
  strip_labels = group_sizes[, setNames(sprintf("%s\n%d molecules\n%d donors", cluster, molecules, donors),
    as.character(cluster))]
  intervals = NULL
  if (!is.null(bands) && nrow(bands)) {
    positions = seq.int(region$analysis_start, region$analysis_end)
    values = rep("outside cCREs", length(positions))
    for (i in seq_len(nrow(bands))) values[positions > bands$start[i] & positions <= bands$end[i]] = bands$label[i]
    colors = c(setNames(bands$color, bands$label), `outside cCREs` = "white")
    intervals = list(name = "cCREs", label = "cCREs", values = values, colors = colors[!duplicated(names(colors))],
      height = 4)
  }
  sample_colors = sample_palette(a$sample_name)
  figure = plot_m6a_read_figure(result, sample_colors, width = 12,
    height = 3 + .55 * nlevels(a$cluster) + max(4, .035 * nrow(a)), group_colors = group_colors, legend_padding = 30,
    left_bars = list(df = data.frame(`genotype group` = a$cluster, sample = factor(sub("_.*$", "", a$sample_name),
      levels = names(sample_colors)), check.names = FALSE),
      colors = list(`genotype group` = group_colors[levels(a$cluster)], sample = sample_colors)),
    heatmap_options = list(row_title = unname(strip_labels[levels(a$cluster)])), intervals = intervals,
    shading = if (is.null(intervals)) NULL else data.frame(start = bands$start, end = bands$end),
    marks = data.frame(pos = region$focal_pos), mark_name = "SNP",
    lines = data.frame(pos = region$focal_pos, col = "#984EA3", lty = 2, lwd = .7),
    models = models, rao = rao, rao_tracks = rao_tracks, context_flank_bp = context_flank_bp, title = title,
    subtitle = sprintf("SNP %s %s>%s%s | top: context, yellow band = %s | bottom: %s, dashed line at the SNP%s",
      format(region$focal_pos, big.mark = ","), region$ref, region$alt,
      if (is.null(snp_label)) "" else paste0(" (", snp_label, ")"), window_name, window_name,
      if (length(missing)) paste0(" | no molecules: ", paste(missing, collapse = ", ")) else ""),
    caption = paste0(
      "Left bars: genotype group, sample. Genotype from donor VCF GT at the exact PASS biallelic SNV. ",
      "Phased or unphased 0/1 and 1/0 are het; HiPhase haplotags assign REF/ALT molecules. ",
      n_excluded, " molecules without a group excluded."))
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  ggsave(file, figure$combined, width = 12, height = figure$height, limitsize = FALSE)
  invisible(list(region = region, genotypes = genotypes$calls,
    group_sizes = group_sizes, het_phased_rate = het_phased_rate, n_excluded = n_excluded,
    assignments = a, result = result, context = figure$context, combined = figure$combined, height = figure$height,
    file = file))
}
