#!/usr/bin/env Rscript
# Molecule-state entropy from original promoter cluster proportions; no resampling.
suppressPackageStartupMessages({library(data.table)})
PROJECT <- '/project/spott/cshan/fiber-seq'
BASE <- file.path(PROJECT, 'LCL_project/Pol2/PolII')
OUT <- file.path(PROJECT, 'LCL_project/entropy/molecule_cluster_entropy')
GENOME <- '/project/spott/cshan/annotations/hg38.fa'
# Genes need > MIN_READS assigned reads and > MIN_CLUSTERS clusters to be valid
MIN_READS <- 20L
MIN_CLUSTERS <- 1L
# Tables go to OUT/<run>/tables; sequence figures go to OUT/<run>/plots. Runs:
#   default: original seed-1 clusters of recurrent_patterns/tables -> tss_2kb_k10_n1_non_consensus
#   CONSENSUS_K + CONSENSUS_RESOLUTION: consensus clusters of
#     LCL_project/Leiden_manhattan/parameters_test/tables/consensus_cluster_k<K>_n<R> -> tss_2kb_consensus_k<K>_n<R>
#     The original k=10, resolution=1 consensus assignments are in consensus_cluster/.
#   + CONSENSUS_FLANK=<bp>: its TSS +/- <bp> run tss_<2*bp>bp_consensus_k<K>_n<R> (whole kb as
#     tss_<n>kb_..., e.g. 500 -> tss_1kb_consensus_k<K>_n<R>), the same name here
FLANK <- as.integer(Sys.getenv('CONSENSUS_FLANK', NA))
CONSENSUS_RUN <- if (!nzchar(Sys.getenv('CONSENSUS_K'))) '' else {
  kn <- sprintf('k%d_n%g', as.integer(Sys.getenv('CONSENSUS_K')), as.numeric(Sys.getenv('CONSENSUS_RESOLUTION')))
  if (is.na(FLANK) && kn == 'k10_n1') 'consensus_cluster' else
  if (is.na(FLANK)) paste0('consensus_cluster_', kn) else sprintf('tss_%s_consensus_%s',
    if ((2L * FLANK) %% 1000L == 0L) sprintf('%dkb', (2L * FLANK) %/% 1000L) else sprintf('%dbp', 2L * FLANK), kn)
}
RUN_NAME <- if (!nzchar(CONSENSUS_RUN)) 'tss_2kb_k10_n1_non_consensus' else
  if (CONSENSUS_RUN == 'consensus_cluster') 'tss_2kb_consensus_k10_n1' else
    sub('^consensus_cluster_', 'tss_2kb_consensus_', CONSENSUS_RUN)
CLUSTER_DIR <- if (nzchar(CONSENSUS_RUN)) file.path(PROJECT, 'LCL_project/Leiden_manhattan/parameters_test/tables',
  CONSENSUS_RUN) else file.path(BASE, 'recurrent_patterns/tables')

#########
# Shannon entropy of cluster counts
#######
# 1. Drop empty clusters and convert counts to proportions
# 2. Return H in bits, H / log2(K) and effective states 2^H
entropy_from_counts <- function(n) {
  stopifnot(all(is.finite(n)), all(n >= 0))
  n <- n[n > 0]; k <- length(n)
  if (!k) return(list(H = NA_real_, normalized = NA_real_, effective = NA_real_))
  p <- n / sum(n); stopifnot(abs(sum(p) - 1) < 1e-12)
  h <- -sum(p * log2(p))
  list(H = h, normalized = if (k > 1) h / log2(k) else NA_real_, effective = 2^h)
}

#########
# Reference-sequence features for any table of promoter/TSS windows
#######
# 1. Require chrom, start1, end1: 1-based inclusive, as GTF/GRanges; retain all locus IDs
# 2. Read the exact windows from indexed hg38; flag missing contigs and boundary crossings
# 3. Count GC and CpGs (features are invariant to reverse complement)
# 4. Leave features NA for non-ACGT sequence; never clip windows or remove ambiguous bases
# BED coordinates are start0 = start1 - 1, end0 = end1. TSS +/- F has 2*F+1 bases.
extract_sequence_features <- function(regions, genome = GENOME) {
  d <- copy(as.data.table(regions))
  stopifnot(all(c('chrom', 'start1', 'end1') %in% names(d)),
            file.exists(genome), file.exists(paste0(genome, '.fai')))
  fai <- fread(paste0(genome, '.fai'), header = FALSE, select = 1:2,
               col.names = c('chrom', 'length'))
  lengths <- fai$length[match(d$chrom, fai$chrom)]
  d[, `:=`(start0 = start1 - 1, end0 = end1, sequence_length = end1 - start1 + 1,
           genome_fasta = normalizePath(genome), sequence_status = 'ok',
           n_A = NA_integer_, n_C = NA_integer_, n_G = NA_integer_, n_T = NA_integer_,
           n_cpg = NA_integer_, n_ambiguous = NA_integer_, gc_fraction = NA_real_,
           cpg_per_kb = NA_real_, cpg_oe = NA_real_)]
  invalid <- !is.finite(d$start1) | !is.finite(d$end1) |
    d$start1 %% 1 != 0 | d$end1 %% 1 != 0 | d$end1 < d$start1
  d[which(invalid), sequence_status := 'invalid_coordinates']
  d[which(is.na(lengths)), sequence_status := 'missing_contig']
  d[which(sequence_status == 'ok' & (start1 < 1 | end1 > lengths)),
    sequence_status := 'out_of_bounds']
  ii <- which(d$sequence_status == 'ok')
  if (!length(ii)) return(d)
  gr <- GenomicRanges::GRanges(d$chrom[ii], IRanges::IRanges(d$start1[ii], d$end1[ii]))
  dna <- Rsamtools::scanFa(Rsamtools::FaFile(genome), param = gr)
  stopifnot(all(Biostrings::width(dna) == d$sequence_length[ii]))
  bases <- Biostrings::letterFrequency(dna, c('A', 'C', 'G', 'T'))
  cg <- Biostrings::vcountPattern('CG', dna, fixed = TRUE)
  ambiguous <- d$sequence_length[ii] - rowSums(bases)
  d[ii, `:=`(n_A = bases[, 'A'], n_C = bases[, 'C'], n_G = bases[, 'G'],
             n_T = bases[, 'T'], n_cpg = cg, n_ambiguous = ambiguous)]
  d[ii[ambiguous > 0], sequence_status := 'ambiguous_bases']
  good <- which(ambiguous == 0)
  d[ii[good], `:=`(gc_fraction = (n_C + n_G) / sequence_length,
    cpg_per_kb = 1000 * n_cpg / sequence_length,
    cpg_oe = fifelse(n_C * n_G > 0, n_cpg * sequence_length / (n_C * n_G), NA_real_))]
  d
}

#########
# Sequence association with raw cluster entropy (effective states have identical ranks)
#######
# Spearman is primary; Pearson r is descriptive for comparison with published studies.
# Adjusted estimates are rank-regression slopes, NOT partial correlation coefficients.
# BH families: three features per run, separately for Spearman and adjusted-model tests.
sequence_entropy_correlations <- function(d) {
  features <- c('gc_fraction', 'cpg_per_kb', 'cpg_oe')
  result <- rbindlist(lapply(features, function(feature) {
    z <- d[status == 'valid' & sequence_status == 'ok' &
             is.finite(shannon_entropy_bits) & is.finite(get(feature))]
    out <- data.table(feature = feature, outcome = 'shannon_entropy_bits', n = nrow(z),
      spearman_rho = NA_real_, spearman_p = NA_real_, pearson_r = NA_real_,
      adjusted_n = 0L, adjusted_rank_beta = NA_real_, adjusted_p = NA_real_)
    if (nrow(z) < 3L || uniqueN(z[[feature]]) < 2L || uniqueN(z$shannon_entropy_bits) < 2L)
      return(out)
    ct <- cor.test(z[[feature]], z$shannon_entropy_bits, method = 'spearman', exact = FALSE)
    out[, `:=`(spearman_rho = unname(ct$estimate), spearman_p = ct$p.value,
               pearson_r = cor(z[[feature]], z$shannon_entropy_bits))]
    z <- z[!is.na(group) & is.finite(n_assigned_reads) & n_assigned_reads > 0 &
             is.finite(tpm_mean) & tpm_mean >= 0]
    out[, adjusted_n := nrow(z)]
    if (nrow(z) >= 3L && uniqueN(z[[feature]]) > 1L && uniqueN(z$shannon_entropy_bits) > 1L) {
      z[, `:=`(rank_H = rank(shannon_entropy_bits), rank_feature = rank(get(feature)))]
      formula <- if (uniqueN(z$group) > 1L)
        rank_H ~ rank_feature + group + log2(n_assigned_reads) + log1p(tpm_mean) else
        rank_H ~ rank_feature + log2(n_assigned_reads) + log1p(tpm_mean)
      fit <- lm(formula, data = z)
      if (fit$rank == length(coef(fit)) && df.residual(fit) > 0L) {
        cf <- coef(summary(fit))['rank_feature', ]
        out[, `:=`(adjusted_rank_beta = unname(cf['Estimate']), adjusted_p = unname(cf['Pr(>|t|)']))]
      }
    }
    out
  }))
  result[, `:=`(spearman_fdr = p.adjust(spearman_p, 'BH'), adjusted_fdr = p.adjust(adjusted_p, 'BH'))]
  result
}

#########
# Raw entropy versus each sequence feature; standalone figures, not notebook chunks
#######
# One point per valid gene, using the same observations and FDR as the correlation table.
# The pooled linear fit and 95% CI are descriptive; the annotated test is Spearman.
plot_sequence_entropy <- function(d, associations, plot_dir, run_name = RUN_NAME) {
  suppressPackageStartupMessages(library(ggplot2))
  plotting <- new.env(parent = environment())
  sys.source(file.path(PROJECT, 'code/parsing_functions/plotting_functions.r'), envir = plotting)
  labels <- c(gc_fraction = 'GC fraction', cpg_per_kb = 'CpGs per kb',
              cpg_oe = 'CpG observed/expected ratio')
  plots <- list()
  for (feature in names(labels)) {
    z <- d[status == 'valid' & sequence_status == 'ok' &
             is.finite(shannon_entropy_bits) & is.finite(get(feature))]
    if (!nrow(z)) next
    index <- match(feature, associations$feature)
    a <- associations[index]
    stopifnot(nrow(a) == 1L, a$n == nrow(z))
    p <- ggplot(z, aes(.data[[feature]], shannon_entropy_bits)) +
      geom_smooth(method = 'lm', formula = y ~ x, color = '#333333', fill = '#BDBDBD',
                  linewidth = .65, alpha = .3) +
      geom_point(color = '#2171B5', size = 2, alpha = .75) +
      coord_cartesian(ylim = c(0, ceiling(max(z$shannon_entropy_bits) * 2) / 2)) +
      labs(x = labels[[feature]], y = 'Raw Shannon entropy (bits)',
        title = paste('Raw entropy versus', labels[[feature]]),
        subtitle = sprintf('%s\nn = %d genes | Spearman rho = %.3f | FDR = %.3g',
                           run_name, a$n, a$spearman_rho, a$spearman_fdr),
        caption = paste('Line: pooled linear fit; band: 95% confidence interval.',
                        'FDR correction across three sequence features within this run.', sep = '\n')) +
      plotting$theme_fiberseq(base_size = 11, overrides = list(
        plot.title = element_text(face = 'bold'), plot.caption = element_text(hjust = 0),
        legend.position = 'none'))
    stem <- sprintf('%02d_entropy_vs_%s', 8L + match(feature, names(labels)), feature)
    plotting$save_figure(p, file.path(plot_dir, paste0(stem, '.pdf')),
      width = 7.2, height = 5.5, device = 'pdf', useDingbats = FALSE)
    plots[[feature]] <- p
  }
  invisible(plots)
}

#########
# Standardize read IDs to sample::RID
#######
# 1. Fill missing sample names from qualified RIDs
# 2. Flag reads with missing or conflicting identity
# 3. Build fiber_id as sample::RID
canonical_reads <- function(d) {
  d <- copy(d)
  if (!'sample_name' %in% names(d)) d[, sample_name := NA_character_]
  d[, RID := as.character(RID)]
  qualified <- !is.na(d$RID) & grepl('::', d$RID, fixed = TRUE)
  prefix <- ifelse(qualified, sub('::.*$', '', d$RID), NA_character_)
  missing_sample <- is.na(d$sample_name) | d$sample_name == ''
  d[missing_sample, sample_name := prefix[missing_sample]]
  d[, invalid_identity := is.na(RID) | RID == '' | is.na(sample_name) | sample_name == '' |
      (qualified & !is.na(prefix) & prefix != sample_name)]
  d[, fiber_id := ifelse(qualified, RID, paste(sample_name, RID, sep = '::'))]
  d
}

#########
# Cluster proportions and entropy for one gene
#######
# 1. Standardize read IDs in the assignments and the saved cohort
# 2. Mark each fiber as assigned, unassigned, ambiguous or missing
# 3. Count assigned fibers per cluster and compute proportions
# 4. Compute entropy; return summary, counts and audit table
analyze_assignments <- function(a, cohort) {
  a <- canonical_reads(a); cohort <- canonical_reads(cohort)
  a[, cluster := as.character(cluster)]
  a[, valid_cluster := !is.na(cluster) & !tolower(trimws(cluster)) %in%
      c('', 'na', 'nan', 'none', 'unassigned', 'unclustered', '-1')]
  good <- a[invalid_identity == FALSE]
  assignments <- good[, {
    labels <- unique(cluster[valid_cluster])
    list(cluster = if(length(labels) == 1L) labels else NA_character_,
         assignment_rows = .N, invalid_label_rows = sum(!valid_cluster),
         ambiguous = length(labels) > 1L)
  }, by = .(fiber_id, sample_name)]
  universe <- unique(rbindlist(list(good[, .(fiber_id, sample_name)],
                                  cohort[invalid_identity == FALSE, .(fiber_id, sample_name)])))
  audit <- merge(universe, assignments, by = c('fiber_id', 'sample_name'), all.x = TRUE)
  audit[, assignment_status := fifelse(is.na(assignment_rows), 'missing_assignment',
    fifelse(ambiguous, 'ambiguous', fifelse(is.na(cluster), 'unassigned', 'assigned')))]
  counts <- audit[assignment_status == 'assigned', .(n_reads = .N), by = cluster]
  counts[, proportion := n_reads / sum(n_reads)]
  e <- entropy_from_counts(counts$n_reads)
  summary <- data.table(n_total_unique_reads = nrow(audit), n_assigned_reads = sum(counts$n_reads),
    n_clusters = nrow(counts), n_samples = uniqueN(audit$sample_name),
    shannon_entropy_bits = e$H, normalized_entropy = e$normalized, effective_states = e$effective)
  list(summary = summary, counts = counts, audit = audit)
}

#########
# Molecule-cluster entropy for all panel genes
#######
# 1. Load gene panel and saved read cohort
# 2. Per gene, read cluster labels and run analyze_assignments
# 3. Flag genes below the read/cluster filter
# 4. Write per-gene entropy, cluster proportions and group summary
main <- function() {
  setDTthreads(1L)
  td <- file.path(OUT, RUN_NAME, 'tables')
  dir.create(td, recursive = TRUE, showWarnings = FALSE)
  genes <- fread(file.path(PROJECT, 'code/Pol2/PolII/example_gene_list.tsv'))
  stopifnot(!anyDuplicated(genes$gene_name))
  # the saved cohort is the TSS +/- 1 kb read set; a TSS +/- FLANK run clusters every read
  # spanning its own window, so only its assignments define the reads
  cohort <- if (is.na(FLANK)) fread(file.path(BASE, 'read_features/tables/read_features.tsv.gz')) else
    data.table(gene = character(), RID = character(), sample_name = character())
  results <- lapply(seq_len(nrow(genes)), function(i) {
    g <- genes[i]
    path <- file.path(CLUSTER_DIR, g$group, paste0(g$gene_name, '_read_clusters.tsv'))
    exists <- file.exists(path)
    a <- if(exists) fread(path, colClasses = c(RID='character', cluster='character')) else
      data.table(RID=character(), sample_name=character(), cluster=character())
    stopifnot(all(c('RID','cluster') %in% names(a)))
    r <- analyze_assignments(a, cohort[gene == g$gene_name, .(RID, sample_name)])
    for (nm in names(r)) r[[nm]][, `:=`(gene_name = g$gene_name, gene_id = g$gene_id, group = g$group)]
    r$summary[, `:=`(assignment_file = path,
      status = if(n_assigned_reads == 0) 'no_valid_assignments' else
        if(n_assigned_reads <= MIN_READS || n_clusters <= MIN_CLUSTERS) 'below_min_reads_or_clusters' else 'valid')]
    r
  })
  write <- function(x,n) fwrite(x,file.path(td,n),sep='\t',na='NA')
  s <- rbindlist(lapply(results, `[[`, 'summary'), fill=TRUE)
  counts <- rbindlist(lapply(results, `[[`, 'counts'), fill=TRUE)
  stopifnot(all(abs(counts[, sum(proportion), by=gene_name]$V1 - 1) < 1e-12))
  write(s,'gene_molecule_cluster_entropy.tsv'); write(counts,'cluster_proportions.tsv')
  valid <- s[status == 'valid']
  med <- function(x) if(all(is.na(x))) NA_real_ else median(x,na.rm=TRUE)
  gs <- valid[, .(n_valid_genes=.N, median_shannon_entropy=median(shannon_entropy_bits),
    q25_shannon_entropy=quantile(shannon_entropy_bits,.25), q75_shannon_entropy=quantile(shannon_entropy_bits,.75),
    iqr_shannon_entropy=IQR(shannon_entropy_bits), median_normalized_entropy=med(normalized_entropy),
    median_effective_states=median(effective_states), median_cluster_number=as.numeric(median(n_clusters)),
    median_assigned_reads=as.numeric(median(n_assigned_reads))), by=group]
  write(gs,'gene_group_summary.tsv')
  # Read the anchors and original analysis bounds used to build the clusters, rather than
  # re-resolving TSSs from an annotation that may have changed since clustering.
  regions <- rbindlist(lapply(genes$gene_name, function(gene) {
    group <- genes[gene_name == gene, group]
    path <- file.path(BASE, 'recurrent_patterns/tables', group, paste0(gene, '_clustering.rds'))
    if (!file.exists(path)) return(data.table(gene_name = gene, chrom = NA_character_,
      tss1 = NA_integer_, strand = NA_character_, tss_source = NA_character_,
      start1 = NA_integer_, end1 = NA_integer_))
    region <- readRDS(path)$region
    data.table(gene_name = gene, chrom = region$chr, tss1 = region$tss,
      strand = region$strand, tss_source = region$tss_source,
      start1 = if (is.na(FLANK)) region$analysis_start else region$tss - FLANK,
      end1 = if (is.na(FLANK)) region$analysis_end else region$tss + FLANK)
  }))
  sequence <- extract_sequence_features(regions)
  sequence <- merge(s, sequence, by = 'gene_name', all.x = TRUE)
  expression <- fread(file.path(BASE, 'read_features/tables/gene_features.tsv'))[, .(gene_name, tpm_mean)]
  stopifnot(!anyDuplicated(expression$gene_name))
  sequence <- merge(sequence, expression, by = 'gene_name', all.x = TRUE)
  associations <- sequence_entropy_correlations(sequence)
  associations[, run := RUN_NAME]
  write(sequence, 'promoter_sequence_features.tsv')
  write(associations, 'sequence_entropy_correlations.tsv')
  plot_sequence_entropy(sequence, associations, file.path(OUT, RUN_NAME, 'plots'))
  cat('Analyzed',nrow(s),'genes;',nrow(valid),'valid;',sum(valid$n_assigned_reads),'assigned gene/fiber observations.\n')
  print(gs)
}
if(sys.nframe()==0L) main()
