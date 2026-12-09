#!/usr/bin/env Rscript
# Reuse the established ACF and nucleosome-position definitions on matched pairs.
ROOT <- '/project/spott/cshan/fiber-seq'
RUN <- file.path(ROOT, 'LCL_project/divergent_tss_enhancer/random_pair_comparison')
source(file.path(ROOT, 'code/nucleosome_positioning/process_nuc_pos.R'))
source(file.path(ROOT, 'code/clustering_methods/auto_correlation/02_compute_autocorrelations.R'))
source(file.path(ROOT, 'code/clustering_methods/auto_correlation/04_summarize_autocorrelations.R'))
data.table::setDTthreads(1L)
safe_mean <- function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm=TRUE)
safe_median <- function(x) if (!length(x) || all(is.na(x))) NA_real_ else as.numeric(median(x, na.rm=TRUE))

main <- function() {
  reads <- fread(file.path(RUN, 'reads.tsv.gz'), na.strings=c('NA',''))
  fp <- fread(file.path(RUN, 'nucleosomes.tsv.gz'))
  regions <- fread(file.path(RUN, 'regions.tsv'))
  stopifnot(!anyDuplicated(reads$RID), all(reads$region_id %in% regions$region_id),
    all(fp$fp_size == fp$fp_end-fp$fp_start), all(fp$rel_end-fp$rel_start+1 == fp$fp_size))
  metrics <- read_position_summary(fp, reads[, !'m6a_offsets'])
  setnames(metrics, 'nfr_width', 'flanking_gap_bp')
  # A gap is a central NFR only when the anchor is unoccupied and both flanks exist.
  metrics[, central_nfr_width_bp := fifelse(!anchor_occupied & flanking_gap_bp >= 0,
                                            flanking_gap_bp, NA_real_)]
  metrics[, center_unoccupied := as.numeric(!anchor_occupied)]
  width <- fp[fully_contained == TRUE, .(nucleosome_width_bp=safe_median(fp_size)), by=RID]
  metrics[width, on='RID', nucleosome_width_bp := i.nucleosome_width_bp]
  # Consecutive dyads on the same side of the center exclude the central NFR.
  spacing <- fp[fully_contained == TRUE][order(rel_mid),
    .(same_side_spacing_bp=safe_median(c(diff(rel_mid[rel_mid < 0]), diff(rel_mid[rel_mid >= 0])))), by=RID]
  metrics[spacing, on='RID', same_side_spacing_bp := i.same_side_spacing_bp]
  curves <- list(); profiles <- list(); molecular_acf <- list()
  for (rid in regions$region_id) {
    a <- reads[region_id == rid]
    if (!nrow(a)) next
    f <- fp[region_id == rid]
    nuc <- matrix(0L, nrow(a), 1000L)
    for (j in seq_len(nrow(f))) {
      i <- match(f$RID[j], a$RID)
      lo <- max(-500L, f$rel_start[j])+501L; hi <- min(499L, f$rel_end[j])+501L
      nuc[i, lo:hi] <- 1L
    }
    met <- matrix(0L, nrow(a), 1000L)
    for (i in which(a$m6a_available)) {
      x <- a$m6a_offsets[i]
      if (!is.na(x) && nzchar(x)) met[i, as.integer(strsplit(x, ',', fixed=TRUE)[[1]])+1L] <- 1L
    }
    mm <- data.table(RID=a$RID, nucleosome_occupancy=rowMeans(nuc),
                     m6a_fraction=fifelse(a$m6a_available, rowMeans(met), NA_real_))
    metrics[mm, on='RID', `:=`(nucleosome_occupancy=i.nucleosome_occupancy, m6a_fraction=i.m6a_fraction)]
    per_sample <- lapply(split(seq_len(nrow(a)), a$sample_name), function(ix) colMeans(nuc[ix,,drop=FALSE]))
    profiles[[rid]] <- data.table(region_id=rid, pos=-500:499,
                                  occupancy=rowMeans(do.call(cbind,per_sample)))
    for (track in c('nuc','m6a')) {
      binary <- if (track=='nuc') nuc else met
      for (side in c('full','left','right')) {
        bounds <- switch(side, full=c(-500L,499L), left=c(-500L,-25L), right=c(25L,499L))
        result <- autocorrelations(binary, n_features=301L, positions=-500:499, window=bounds)
        if (track=='m6a') {
          result$valid[!a$m6a_available] <- FALSE
          result$profiles[!a$m6a_available,] <- NA_real_
        }
        peaks <- t(vapply(seq_len(nrow(a)), function(i) repeat_peak(result$profiles[i,]), numeric(2L)))
        molecular_acf[[length(molecular_acf)+1L]] <- data.table(RID=a$RID, track=track, side=side,
          acf_valid=result$valid, repeat_peak_bp=peaks[,1], peak_acf=peaks[,2])
        per_sample <- lapply(split(seq_len(nrow(a)), a$sample_name), function(ix) {
          colMeans(result$profiles[ix,,drop=FALSE], na.rm=TRUE)
        })
        curves[[length(curves)+1L]] <- data.table(region_id=rid, track=track, side=side,
          lag_bp=0:300, acf=rowMeans(do.call(cbind, per_sample),na.rm=TRUE))
      }
    }
    message('Shared ACF and positioning: ', rid, ' (', nrow(a), ' reads)')
  }
  acf <- rbindlist(molecular_acf)
  acf[, peak_present := as.numeric(!is.na(repeat_peak_bp))]
  acf <- merge(acf, reads[, .(RID,m6a_available)], by='RID')
  # Missing m6A is NA, whereas a measured constant profile has no peak (0).
  acf[track=='m6a' & !m6a_available, `:=`(acf_valid=NA, peak_present=NA_real_)]
  wide <- dcast(acf, RID ~ track+side, value.var=c('repeat_peak_bp','peak_acf','peak_present','acf_valid'))
  metrics <- merge(metrics, wide, by='RID', all.x=TRUE)
  fwrite(metrics, file.path(RUN, 'read_metrics.tsv.gz'), sep='\t', na='NA')
  fwrite(rbindlist(curves), file.path(RUN, 'locus_acf_curves.tsv.gz'), sep='\t', na='NA')
  fwrite(rbindlist(profiles), file.path(RUN, 'locus_occupancy_profiles.tsv.gz'), sep='\t', na='NA')
  saveRDS(list(session=sessionInfo(), sources=tools::md5sum(file.path(ROOT,c(
    'code/nucleosome_positioning/process_nuc_pos.R',
    'code/clustering_methods/auto_correlation/02_compute_autocorrelations.R',
    'code/clustering_methods/auto_correlation/04_summarize_autocorrelations.R')))),
    file.path(RUN,'r_provenance.rds'))
}
if (sys.nframe()==0L) main()
