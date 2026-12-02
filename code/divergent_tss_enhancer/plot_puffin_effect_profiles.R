# Puffin Fig.-2-style effect tracks for the clustered TSS reads; no rescoring.
# Needs table/puffin_effect_profiles.tsv.gz from puffin_effect_profiles.py.
# Run: module load R/4.4.1; LD_LIBRARY_PATH=/project/spott/cshan/envs/dimelo/lib:$LD_LIBRARY_PATH
#      Rscript plot_puffin_effect_profiles.R   (rtracklayer needs the newer libcurl)
ROOT <- '/project/spott/cshan/fiber-seq'
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(patchwork)})

########
# Settings: folders, GRO-cap bigWigs, window and Puffin colours
########

# 1. Read tables from puffin_all_clustered_reads/table, write PDFs to .../plots.
# 2. GRO-cap: ENCFF799JUK is the plus strand, ENCFF368RBW the minus strand
#    (stored as negative counts).
# 3. Plot TSS -300..+300.
# 4. Motif colours are Puffin's own '+' colours (puffin.py colordict); TATA and
#    YY1 are the directional motifs, the other six bidirectional (Puffin Fig. 2).
# 5. Sum-of-effects rows use the Puffin names; labels follow the ACTB panel.
puffin_plot_config <- function() list(
  input = file.path(ROOT, 'LCL_project/divergent_tss_enhancer/puffin_all_clustered_reads'),
  grocap_plus = '/project/spott/cshan/annotations/LCL_public_data/GRO-cap/GRO_cap_ENCFF799JUK.bigWig',
  grocap_minus = '/project/spott/cshan/annotations/LCL_public_data/GRO-cap/ENCFF368RBW.bigWig',
  flank = 300L,
  motif_colors = c(TATA = '#E41A1C', YY1 = '#1F77B4', NFY = '#00CC96', ETS = '#19D3F3',
                   SP = '#FF7F0E', ZNF143 = '#17A4CF', NRF1 = '#AB63FA', CREB = '#FF6692'),
  directional = c('TATA', 'YY1'),
  sum_tracks = c('Sum of total effect' = 'Sum of all effects', 'Sum of motif effect' = 'Sum of motif effects',
                 'Sum of initiator effect' = 'Initiator effects', 'Sum of trinucleotide effect' = 'Trinucleotide effect'),
  sum_colors = c('Sum of all effects' = '#1B2A57', 'Sum of motif effects' = '#6A8FCF',
                 'Initiator effects' = '#9E9E9E', 'Trinucleotide effect' = '#D4B483'),
  cluster_labels = c(cluster1 = 'central NDR', cluster2 = 'closed', cluster3 = 'left-open', cluster4 = 'right-open'))

########
# Mean GRO-cap per TSS observation, oriented like the Puffin profiles
########

# 1. One row per scored TSS (tss_scores.tsv); each distinct TSS keeps its
#    number of reads as weight, as in the Puffin tracks.
# 2. Import both bigWigs as per-chromosome coverage over the TSS windows and
#    slice each window (import.bw does not keep the order of `which`).
# 3. Sense = TSS strand, antisense = other strand; minus-strand TSSs are
#    reversed so positions run 5'->3' of the focal TSS.
# 4. Weighted mean per class; antisense is returned negative for drawing.
#    The track uses a signed pseudo-log axis: the TSS is the PINTS major TSS of
#    this same GRO-cap, so the spike at 0 would otherwise hide the antisense.
grocap_profiles <- function(tss, cfg) {
  u <- tss[, .(w = .N), by = .(class, chr, strand, tss0)]
  win <- GenomicRanges::GRanges(u$chr, IRanges::IRanges(u$tss0 - cfg$flank + 1L, width = 2L * cfg$flank + 1L))
  plus <- rtracklayer::import.bw(cfg$grocap_plus, which = GenomicRanges::reduce(win), as = 'RleList')
  minus <- rtracklayer::import.bw(cfg$grocap_minus, which = GenomicRanges::reduce(win), as = 'RleList')
  slice <- function(cov, i) abs(as.numeric(cov[[u$chr[i]]][u$tss0[i] + (-cfg$flank:cfg$flank) + 1L]))
  pos <- -cfg$flank:cfg$flank
  rbindlist(lapply(split(seq_len(nrow(u)), u$class), function(ix) {
    sense <- anti <- numeric(length(pos))
    for (i in ix) {
      p <- slice(plus, i); m <- slice(minus, i)
      if (u$strand[i] == '+') { s <- p; a <- m } else { s <- rev(m); a <- rev(p) }
      sense <- sense + u$w[i] * s; anti <- anti + u$w[i] * a
    }
    n <- sum(u$w[ix])
    data.table(class = u$class[ix[1]], pos = pos, direction = rep(c('sense', 'antisense'), each = length(pos)),
               signal = c(sense / n, -anti / n))
  }))
}

########
# Shared track theme: thin boxed tracks, no grid, as in Puffin Fig. 2
########
track_theme <- function() theme_classic(base_size = 9) + theme(
  panel.border = element_rect(fill = NA, colour = 'grey25', linewidth = .3),
  axis.line = element_blank(), axis.ticks = element_line(linewidth = .25, colour = 'grey25'),
  axis.text = element_text(size = 6.5, colour = 'grey25'),
  strip.background = element_blank(), strip.text.y = element_blank(),
  strip.text.x = element_text(size = 9, face = 'bold'),
  panel.spacing.y = unit(3, 'pt'), panel.spacing.x = unit(12, 'pt'),
  legend.position = 'bottom', plot.margin = margin(2, 4, 2, 4))

no_x <- function() theme(axis.text.x = element_blank(), axis.title.x = element_blank())

########
# GRO-cap track on top: sense up (red), antisense down (blue)
########
grocap_track <- function(g) {
  first <- g[1, .(class_label)]
  ggplot(g, aes(pos, signal, fill = direction)) +
    geom_col(width = 1, position = 'identity') +
    geom_text(data = first, aes(x = -Inf, y = Inf, label = 'GRO-cap'), inherit.aes = FALSE,
              hjust = -.08, vjust = 1.4, fontface = 'bold', size = 2.9, colour = 'grey15') +
    facet_grid(. ~ class_label) +
    scale_fill_manual(values = c(sense = '#B2182B', antisense = '#2166AC'), name = NULL,
                      labels = c(sense = 'GRO-cap sense', antisense = 'GRO-cap antisense')) +
    scale_x_continuous(expand = c(0, 0)) +
    scale_y_continuous(trans = scales::pseudo_log_trans(sigma = 1, base = 10),
                       breaks = c(-100, -10, 0, 10, 100), labels = c(100, 10, 0, 10, 100)) +
    labs(y = 'Mean reads\n(pseudo-log)') + track_theme() + no_x()
}

########
# Sum-of-effects track (ACTB panel iv), all scored reads of the column
########
sum_track <- function(d, cfg) {
  key <- data.table(class_label = factor(levels(d$class_label)[1], levels(d$class_label)),
                    component = names(cfg$sum_colors))
  key[, vjust := 1.5 + 1.45 * (seq_len(.N) - 1)]
  ggplot(d, aes(pos, mean_effect, colour = component)) +
    geom_line(linewidth = .45) +
    geom_text(data = key, aes(x = Inf, y = Inf, label = component, vjust = vjust), inherit.aes = FALSE,
              hjust = 1.05, size = 2.3, colour = cfg$sum_colors) +
    geom_text(data = key[1], aes(x = -Inf, y = Inf, label = 'Sum of effects'), inherit.aes = FALSE,
              hjust = -.08, vjust = 1.4, fontface = 'bold', size = 2.9, colour = '#1B2A57') +
    facet_grid(. ~ class_label) +
    scale_colour_manual(values = cfg$sum_colors, guide = 'none') +
    scale_x_continuous(expand = c(0, 0)) +
    labs(y = 'Effect score') + track_theme() + no_x()
}

########
# Motif tracks (Puffin Fig. 2): one row per dominant motif, + and - strand effect
########

# 1. Each row averages the reads whose dominant motif is that row's motif and
#    draws that motif's + strand (thick) and - strand (thin) effect.
# 2. Bidirectional motifs sit on a light blue background; the section titles
#    and motif names follow the Puffin figure; n = reads in the row.
motif_tracks <- function(d, n, cfg) {
  motifs <- names(cfg$motif_colors)
  first <- factor(levels(d$class_label)[1], levels(d$class_label))
  heads <- data.table(class_label = first, motif = factor(c(cfg$directional[1], setdiff(motifs, cfg$directional)[1]), motifs),
                      label = c('Directional motifs', 'Bidirectional motifs'), colour = c('grey55', '#4FAEE0'))
  ggplot(d, aes(pos, mean_effect)) +
    geom_rect(data = unique(n[!motif %in% cfg$directional, .(class_label, motif)]), inherit.aes = FALSE,
              xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf, fill = '#EAF4FB') +
    geom_line(aes(colour = motif, linewidth = strand)) +
    geom_text(data = n, aes(x = Inf, y = Inf, label = motif, colour = motif), inherit.aes = FALSE,
              hjust = 1.08, vjust = 1.4, fontface = 'bold', size = 2.9) +
    geom_text(data = n, aes(x = Inf, y = Inf, label = sprintf('n = %s', formatC(n_reads, format = 'd', big.mark = ','))),
              inherit.aes = FALSE, hjust = 1.1, vjust = 3.3, size = 2.2, colour = 'grey40') +
    geom_text(data = heads, aes(x = -Inf, y = Inf, label = label), inherit.aes = FALSE,
              hjust = -.06, vjust = 1.4, fontface = 'bold', size = 2.9, colour = heads$colour) +
    facet_grid(motif ~ class_label, scales = 'free_y') +
    scale_colour_manual(values = cfg$motif_colors, guide = 'none') +
    scale_linewidth_manual(values = c('+' = .6, '-' = .25), name = NULL,
                           labels = c('+' = '+ strand effect', '-' = '- strand effect')) +
    scale_x_continuous(expand = c(0, 0)) +
    labs(x = 'Position relative to TSS (bp)', y = 'Effect score') + track_theme()
}

########
# One figure: divergent and unidirectional columns for a set of reads
########

# 1. Column titles carry the number of scored reads.
# 2. Pool the saved per-group sums (effect_sum / n_tss) over the groups kept.
# 3. Stack GRO-cap (optional), sum of effects and motif tracks with patchwork;
#    column titles only on the top block.
effect_figure <- function(prof, reads, cfg, grocap = NULL) {
  n_class <- reads[, .N, keyby = class]
  lab <- setNames(sprintf('%s TSSs (%s reads)', c(divergent = 'Divergent', unidirectional = 'Unidirectional')[n_class$class],
                          formatC(n_class$N, format = 'd', big.mark = ',')), n_class$class)
  as_label <- function(x) factor(lab[x], lab)
  sums <- prof[track %in% names(cfg$sum_tracks), .(mean_effect = sum(effect_sum) / sum(n_tss)), by = .(class, track, pos)]
  sums[, `:=`(class_label = as_label(class), component = factor(cfg$sum_tracks[track], names(cfg$sum_colors)))]
  mot <- prof[dominant_motif_family %in% names(cfg$motif_colors) & sub('[+-]$', '', track) == dominant_motif_family,
              .(mean_effect = sum(effect_sum) / sum(n_tss)),
              by = .(class, motif = dominant_motif_family, strand = substring(track, nchar(track)), pos)]
  n <- reads[dominant_motif_family %in% names(cfg$motif_colors), .(n_reads = .N), by = .(class, motif = dominant_motif_family)]
  mot[, `:=`(class_label = as_label(class), motif = factor(motif, names(cfg$motif_colors)))]
  n[, `:=`(class_label = as_label(class), motif = factor(motif, names(cfg$motif_colors)))]
  parts <- list(sum_track(sums, cfg), motif_tracks(mot, n, cfg))
  heights <- c(1.6, 8)
  if (!is.null(grocap)) {
    grocap[, class_label := as_label(class)]
    parts <- c(list(grocap_track(grocap)), parts); heights <- c(1.3, heights)
  }
  parts[-1] <- lapply(parts[-1], function(p) p + theme(strip.text.x = element_blank()))
  wrap_plots(parts, ncol = 1, heights = heights) + plot_layout(guides = 'collect') &
    theme(legend.position = 'bottom')
}

########
# Main: one PDF per cluster, then divergent vs unidirectional with GRO-cap
########

# 1. Keep -flank..+flank of the saved profiles and the scored reads.
# 2. Per cluster: reads of that cluster only.
# 3. All clusters pooled, GRO-cap on top over the same TSS observations.
puffin_plot_main <- function(cfg = puffin_plot_config()) {
  tables <- file.path(cfg$input, 'table'); plots <- file.path(cfg$input, 'plots')
  dir.create(plots, showWarnings = FALSE)
  prof <- fread(file.path(tables, 'puffin_effect_profiles.tsv.gz'))[abs(pos) <= cfg$flank]
  reads <- fread(file.path(tables, 'read_motif_scores.tsv'))[status == 'scored']
  tss <- fread(file.path(tables, 'tss_scores.tsv'), select = c('RID', 'strand', 'tss0', 'tss_class'))
  setnames(tss, 'tss_class', 'class')
  tss[reads, chr := i.chr, on = 'RID']
  stopifnot(!anyNA(tss$chr), nrow(tss) == sum(ifelse(reads$class == 'divergent', 2L, 1L)),
            prof[pos == 0 & track == 'Sum of total effect', sum(n_tss)] == nrow(tss))
  for (cl in names(cfg$cluster_labels)) {
    p <- effect_figure(prof[cluster == cl], reads[cluster == cl], cfg) +
      plot_annotation(title = sprintf('%s (%s)', cl, cfg$cluster_labels[[cl]]))
    ggsave(file.path(plots, sprintf('puffin_effect_tracks_%s.pdf', cl)), p, width = 7.5, height = 10)
  }
  p <- effect_figure(prof, reads, cfg, grocap = grocap_profiles(tss, cfg)) +
    plot_annotation(title = 'Divergent vs unidirectional TSSs (all clusters)')
  ggsave(file.path(plots, 'puffin_effect_tracks_divergent_vs_unidirectional.pdf'), p, width = 7.5, height = 11)
}

if (sys.nframe() == 0L) puffin_plot_main()
