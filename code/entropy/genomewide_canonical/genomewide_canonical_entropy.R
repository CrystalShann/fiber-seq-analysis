suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)

PROJECT <- "/project/spott/cshan/fiber-seq"
ANNOTATIONS <- "/project/spott/cshan/annotations"
DEFAULT_OUT <- file.path(PROJECT, "LCL_project/entropy/molecule_cluster_entropy/gencode_v46_autosomal_tss_1kb/consensus_k15_n0.5")
SOURCE_FILES <- file.path(PROJECT, c(
  "code/parsing_functions/parsing_footprints_functions.r",
  "code/clustering_methods/Leiden_Manhattan/leiden_manhattan_functions.r",
  "code/entropy/molecule_cluster/molecule_cluster_entropy.R",
  "code/entropy/genomewide_canonical/genomewide_canonical_entropy.R"))
source(SOURCE_FILES[1L])
source(SOURCE_FILES[2L])
entropy_helpers <- new.env(parent = globalenv())
sys.source(SOURCE_FILES[3L], envir = entropy_helpers)

atomic_rds <- function(value, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  temporary <- tempfile(pattern = ".pending-", tmpdir = dirname(path))
  on.exit(unlink(temporary), add = TRUE)
  saveRDS(value, temporary)
  if (!file.rename(temporary, path)) stop("Cannot replace ", path)
}

atomic_tsv <- function(value, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  temporary <- tempfile(pattern = ".pending-", tmpdir = dirname(path))
  on.exit(unlink(temporary), add = TRUE)
  fwrite(value, temporary, sep = "\t", na = "NA")
  if (!file.rename(temporary, path)) stop("Cannot replace ", path)
}

read_options <- function(arguments) {
  if (!length(arguments) || !arguments[1L] %in% c("prepare", "run", "collect"))
    stop("Usage: genomewide_canonical_entropy.R prepare|run|collect [--out DIR] [--batch-size 100] [--workers 4] [--batch 0] [--gene-ids ID,ID]")
  mode <- arguments[1L]
  arguments <- arguments[-1L]
  if (length(arguments) %% 2L) stop("Every option requires a value")
  options <- list(out = DEFAULT_OUT, `batch-size` = "100",
                  workers = Sys.getenv("SLURM_CPUS_PER_TASK", "1"), batch = "0", `gene-ids` = "")
  if (length(arguments)) for (position in seq(1L, length(arguments), by = 2L)) {
    key <- sub("^--", "", arguments[position])
    if (!startsWith(arguments[position], "--") || !key %in% names(options))
      stop("Unknown option: ", arguments[position])
    options[[key]] <- arguments[position + 1L]
  }
  options$mode <- mode
  options
}

prepare_run <- function(options) {
  canonical_path <- file.path(ANNOTATIONS, "gencodev46_Ensembl_canonical_TSS.bed")
  gtf_path <- file.path(ANNOTATIONS, "gencode.v46.annotation.gtf.gz")
  sample_path <- "/project/spott/1_Shared_projects/LCL_Fiber_seq/Data/LCL_sample_metatable_merged_samples_31samples.csv"
  fasta_index <- file.path(ANNOTATIONS, "hg38.fa.fai")
  canonical <- fread(canonical_path, header = FALSE,
    col.names = c("chrom", "tss_start0", "tss1", "annotation", "score", "strand"))
  canonical[, c("gene_id", "transcript_id", "gene_name", "transcript_type", "tags") :=
    tstrsplit(annotation, ";", fixed = TRUE)]
  stopifnot(!anyDuplicated(canonical$gene_id), all(canonical$tss1 - canonical$tss_start0 == 1L),
            all(canonical$strand %in% c("+", "-")),
            all(grepl("(^|,)Ensembl_canonical(,|$)", canonical$tags)))
  gtf <- fread(cmd = sprintf("gzip -cd %s | awk -F '\t' '$3 == \"gene\"'", shQuote(gtf_path)),
               header = FALSE, select = c(1L, 9L), col.names = c("chrom", "attributes"))
  gtf[, gene_id := sub('.*gene_id "([^"]+)".*', '\\1', attributes)]
  gtf[, gene_type := sub('.*gene_type "([^"]+)".*', '\\1', attributes)]
  stopifnot(!anyDuplicated(gtf$gene_id), setequal(gtf$gene_id, canonical$gene_id))
  genes <- merge(canonical, gtf[, .(gene_id, chrom, gene_type)], by = c("gene_id", "chrom"))
  stopifnot(nrow(genes) == nrow(canonical))
  genes <- genes[gene_type == "protein_coding" & chrom %in% paste0("chr", 1:22),
    .(gene_id, gene_name, transcript_id, gene_type, transcript_type, chrom, strand, tss1)]
  stopifnot(nrow(genes) == 19130L)
  if (nzchar(options[["gene-ids"]])) {
    selected <- strsplit(options[["gene-ids"]], ",", fixed = TRUE)[[1L]]
    if (!all(selected %in% genes$gene_id)) stop("Unknown or ineligible gene IDs")
    genes <- genes[gene_id %in% selected]
  }
  genes[, `:=`(start1 = tss1 - 500L, end1 = tss1 + 500L,
                tss_source = "GENCODE v46 Ensembl canonical")]
  lengths <- fread(fasta_index, header = FALSE, select = 1:2,
                   col.names = c("chrom", "chromosome_length"))
  genes <- merge(genes, lengths, by = "chrom", all.x = TRUE)
  stopifnot(!anyNA(genes$chromosome_length))
  genes[, window_status := fifelse(start1 < 1L | end1 > chromosome_length, "out_of_bounds", "ok")]
  genes <- genes[order(as.integer(sub("chr", "", chrom)), tss1, gene_id)]
  batch_size <- as.integer(options[["batch-size"]])
  stopifnot(is.finite(batch_size), batch_size >= 1L)
  genes[, batch := (seq_len(.N) - 1L) %/% batch_size]
  samples <- fread(sample_path)[, .(sample_name, fire_dir)]
  stopifnot(nrow(samples) == 31L, !anyDuplicated(samples$sample_name))
  input_paths <- unlist(lapply(unique(genes$chrom), function(chromosome)
    file.path(samples$fire_dir, "extracted_results/m6a_by_chr",
      paste0(samples$sample_name, ".ft_extracted_m6a.", chromosome, ".bed.gz"))), use.names = FALSE)
  input_paths <- c(input_paths, paste0(input_paths, ".tbi"))
  if (!all(file.exists(input_paths))) stop("Missing input: ", paste(input_paths[!file.exists(input_paths)], collapse = ", "))
  input_info <- file.info(input_paths)
  config <- list(version = 2L, flank = 500L, bases = 1001L, k = 15L,
    resolution = 0.5, seed = 1L, n_partitions = 100L, tau = 0.5, max_rounds = 10L,
    min_reads_exclusive = 20L, batch_size = batch_size, n_batches = max(genes$batch) + 1L,
    input_md5 = tools::md5sum(c(canonical_path, gtf_path, sample_path, fasta_index)),
    source_md5 = tools::md5sum(SOURCE_FILES),
    read_inputs = data.frame(path = input_paths, size = input_info$size, mtime = as.numeric(input_info$mtime)),
    genes = genes, samples = samples)
  config_path <- file.path(options$out, "config.rds")
  if (file.exists(config_path) &&
      !isTRUE(all.equal(readRDS(config_path), config, tolerance = 0)))
    stop("Existing output has a different configuration; choose another --out directory")
  atomic_rds(config, config_path)
  atomic_tsv(genes, file.path(options$out, "source_tables/genes.tsv"))
  atomic_tsv(samples, file.path(options$out, "source_tables/samples.tsv"))
  message("Prepared ", nrow(genes), " genes at k = 15, resolution = 0.5 in ", config$n_batches, " batches")
  invisible(config)
}

record_path <- function(output, gene)
  file.path(output, "per_gene", gene$chrom, paste0(gene$gene_id, ".rds"))

empty_summary <- function(gene, config) {
  result <- copy(gene)
  result[, `:=`(k = config$k, resolution = config$resolution, n_partitions = config$n_partitions,
    seed = config$seed, tau = config$tau, window_bp = config$bases,
    n_total_unique_reads = NA_integer_, n_assigned_reads = NA_integer_, n_samples = NA_integer_,
    n_m6a_sites = NA_integer_, n_clusters = NA_integer_, k_eff = NA_integer_,
    shannon_entropy_bits = NA_real_, normalized_entropy = NA_real_, effective_states = NA_real_,
    largest_cluster = NA_real_, quality = NA_real_, n_rounds = NA_integer_, converged = NA,
    assignment_file = NA_character_, status = "pending", error = "")]
  result
}

empty_proportions <- function()
  data.table(gene_id = character(), gene_name = character(), resolution = numeric(),
    cluster = character(), n_reads = integer(), proportion = numeric())

analyze_gene <- function(gene, config, output) {
  saved_path <- record_path(output, gene)
  if (file.exists(saved_path)) {
    previous <- readRDS(saved_path)
    assigned_paths <- previous$summary$assignment_file[!is.na(previous$summary$assignment_file)]
    if (nrow(previous$summary) == 1L && identical(previous$summary$resolution, config$resolution) &&
        !any(previous$summary$status %in% c("error", "pending")) && all(file.exists(assigned_paths)))
      return(previous$summary[, .(gene_id, resolution, status)])
  }
  message(format(Sys.time()), " ", gene$gene_id, " ", gene$gene_name)
  summary <- empty_summary(gene, config)
  proportions <- empty_proportions()
  read_qc <- data.table()
  tryCatch({
    if (gene$window_status != "ok") {
      summary[, status := "out_of_bounds"]
    } else {
      region <- data.frame(region_id = gene$gene_id, chr = gene$chrom,
        start = gene$start1 - 1L, end = gene$end1,
        analysis_start = gene$start1, analysis_end = gene$end1)
      assembled <- assemble_region_m6a(as.data.frame(config$samples), region, full_span = TRUE,
        positions = seq.int(gene$start1, gene$end1), allow_empty = TRUE)
      metadata <- as.data.table(assembled$rids_df)
      read_qc <- as.data.table(assembled$qc)[, gene_id := gene$gene_id]
      read_count <- nrow(metadata)
      site_count <- sum(Matrix::colSums(assembled$met_mat) > 0)
      stopifnot(read_count == sum(read_qc$full_span_reads), !anyDuplicated(metadata$RID),
                read_count == 0L || identical(rownames(assembled$met_mat), as.character(metadata$RID)),
                ncol(assembled$met_mat) == config$bases)
      summary[, `:=`(n_total_unique_reads = read_count, n_assigned_reads = 0L,
                     n_samples = uniqueN(metadata$sample_name), n_m6a_sites = site_count)]
      if (read_count <= config$min_reads_exclusive) {
        summary[, status := "below_min_reads"]
      } else if (site_count == 0L) {
        summary[, status := "no_m6a_sites"]
      } else {
        features <- bin_read_matrix(assembled$met_mat, gene$start1, gene$end1, window_size = 0)$mat
        knn <- manhattan_knn_graph(features, k_neighbors = config$k, verbose = FALSE)
        knn$dist <- NULL
        partition <- leiden_consensus_partition(knn$graph, resolution = config$resolution,
          seed = config$seed, consensus = TRUE, n_partitions = config$n_partitions,
          tau = config$tau, max_rounds = config$max_rounds)
        clusters <- relabel_clusters_by_size(partition$membership[rownames(features)])
        stopifnot(!anyNA(clusters), length(clusters) == read_count)
        assignments <- copy(metadata)[, cluster := as.character(clusters)]
        order_index <- order(as.integer(clusters), match(assignments$sample_name, config$samples$sample_name),
                             assignments$start, assignments$RID)
        assignments[, clustered_row := match(seq_len(.N), order_index)]
        assignment_path <- file.path(output, "tables/assignments",
                                      gene$chrom, paste0(gene$gene_id, "_read_clusters.tsv"))
        atomic_tsv(assignments, assignment_path)
        counts <- assignments[, .(n_reads = .N), by = cluster]
        counts[, `:=`(gene_id = gene$gene_id, gene_name = gene$gene_name,
                       resolution = config$resolution, proportion = n_reads / sum(n_reads))]
        entropy <- entropy_helpers$entropy_from_counts(counts$n_reads)
        stopifnot(sum(counts$n_reads) == read_count, abs(sum(counts$proportion) - 1) < 1e-12)
        summary[, `:=`(n_assigned_reads = read_count, n_clusters = nrow(counts),
          k_eff = knn$k_eff, shannon_entropy_bits = entropy$H, normalized_entropy = entropy$normalized,
          effective_states = entropy$effective, largest_cluster = max(counts$proportion),
          quality = partition$quality, n_rounds = partition$n_rounds, converged = partition$converged,
          assignment_file = assignment_path,
          status = if (partition$converged) "valid" else "not_converged")]
        proportions <- counts
      }
    }
  }, error = function(condition) {
    summary[status == "pending", `:=`(status = "error", error = conditionMessage(condition))]
    message("ERROR ", gene$gene_id, ": ", conditionMessage(condition))
  })
  atomic_rds(list(summary = summary, proportions = proportions, read_qc = read_qc), saved_path)
  summary[, .(gene_id, resolution, status)]
}

run_batch <- function(config, options) {
  batch_index <- as.integer(options$batch)
  workers <- as.integer(options$workers)
  stopifnot(is.finite(batch_index), batch_index >= 0L, batch_index < config$n_batches,
            is.finite(workers), workers >= 1L)
  genes <- config$genes[batch == batch_index]
  results <- parallel::mclapply(seq_len(nrow(genes)), function(gene_index)
    analyze_gene(genes[gene_index], config, options$out),
    mc.cores = min(workers, nrow(genes)), mc.preschedule = FALSE, mc.set.seed = FALSE)
  failed <- vapply(results, function(result) is.null(result) || inherits(result, "try-error"), logical(1))
  if (any(failed)) stop(sum(failed), " workers failed in batch ", batch_index)
  statuses <- rbindlist(results)
  if (any(statuses$status == "error")) stop("Gene errors in batch ", batch_index, "; inspect per-gene records and rerun this batch")
  message("Completed batch ", batch_index, ": ", nrow(genes), " genes")
}

collect_results <- function(config, options) {
  records <- lapply(seq_len(nrow(config$genes)), function(gene_index) {
    gene <- config$genes[gene_index]
    path <- record_path(options$out, gene)
    if (!file.exists(path)) stop("Missing result: ", gene$gene_id)
    record <- readRDS(path)
    stopifnot(nrow(record$summary) == 1L,
              all(record$summary$gene_id == gene$gene_id),
              identical(record$summary$resolution, config$resolution),
              all(record$proportions$resolution == config$resolution),
              !any(record$summary$status %in% c("error", "pending")))
    record
  })
  summary <- rbindlist(lapply(records, `[[`, "summary"))
  proportions <- rbindlist(lapply(records, `[[`, "proportions"))
  read_qc <- rbindlist(lapply(records, `[[`, "read_qc"), fill = TRUE)
  stopifnot(nrow(summary) == nrow(config$genes),
            !anyDuplicated(summary[, .(gene_id, resolution)]))
  if (nrow(proportions)) {
    recalculated <- proportions[, .(assigned = sum(n_reads), clusters = .N,
      total = sum(proportion), entropy = -sum(proportion * log2(proportion))), by = .(gene_id, resolution)]
    checked <- merge(summary, recalculated, by = c("gene_id", "resolution"))
    stopifnot(nrow(checked) == sum(!is.na(summary$shannon_entropy_bits)),
      all(checked$n_assigned_reads == checked$assigned), all(checked$n_clusters == checked$clusters),
      all(abs(checked$total - 1) < 1e-12), all(abs(checked$shannon_entropy_bits - checked$entropy) < 1e-10))
  }
  assigned_paths <- summary$assignment_file[!is.na(summary$assignment_file)]
  stopifnot(all(file.exists(assigned_paths)),
            all(summary[status == "valid", n_assigned_reads > config$min_reads_exclusive & converged]),
            all(summary[status == "valid" & n_clusters == 1L, shannon_entropy_bits == 0]))
  tables <- file.path(options$out, "tables")
  atomic_tsv(summary, file.path(tables, "gene_molecule_cluster_entropy.tsv"))
  atomic_tsv(proportions, file.path(tables, "cluster_proportions.tsv"))
  atomic_tsv(summary, file.path(options$out, "source_tables/gene_molecule_cluster_entropy.tsv"))
  atomic_tsv(read_qc, file.path(options$out, "source_tables/read_qc.tsv"))
  status_summary <- summary[, .(n_genes = .N), by = .(resolution, status)]
  valid_summary <- summary[status == "valid", .(n_genes = .N,
    single_cluster_genes = sum(n_clusters == 1L), median_entropy_bits = median(shannon_entropy_bits),
    mean_entropy_bits = mean(shannon_entropy_bits),
    entropy_q25 = as.numeric(quantile(shannon_entropy_bits, 0.25)),
    entropy_q75 = as.numeric(quantile(shannon_entropy_bits, 0.75)),
    min_entropy_bits = min(shannon_entropy_bits), max_entropy_bits = max(shannon_entropy_bits),
    median_normalized_entropy = if (all(is.na(normalized_entropy))) NA_real_ else median(normalized_entropy, na.rm = TRUE),
    median_effective_states = median(effective_states), median_clusters = as.numeric(median(n_clusters)),
    median_assigned_reads = as.numeric(median(n_assigned_reads)),
    median_samples = as.numeric(median(n_samples))), by = resolution]
  atomic_tsv(valid_summary, file.path(options$out, "source_tables/valid_gene_summary.tsv"))
  print(status_summary)
  print(valid_summary)
  message("Collected every requested gene at resolution 0.5: ", nrow(summary), " rows")
}

main <- function(arguments = commandArgs(trailingOnly = TRUE)) {
  options <- read_options(arguments)
  if (options$mode == "prepare") return(invisible(prepare_run(options)))
  config <- readRDS(file.path(options$out, "config.rds"))
  stopifnot(config$version == 2L, config$k == 15L, identical(config$resolution, 0.5))
  if (!identical(config$source_md5, tools::md5sum(SOURCE_FILES)))
    stop("Analysis source changed after preparation; use a new output directory")
  if (options$mode == "run") run_batch(config, options) else collect_results(config, options)
}

if (sys.nframe() == 0L) main()
