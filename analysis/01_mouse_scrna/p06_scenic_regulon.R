#!/usr/bin/env Rscript

.libPaths(R.home("library"))
suppressPackageStartupMessages({
  library(SCENIC)
  library(GENIE3)
  library(RcisTarget)
  library(AUCell)
  library(Matrix)
})
options(stringsAsFactors = FALSE, width = 180)
set.seed(20260810L)

parse_args <- function(x) {
  result <- list(mode = "smoke", project_root = "/path/to/enpp1_project")
  i <- 1L
  while (i <= length(x)) {
    key <- sub("^--", "", x[[i]])
    if (i == length(x)) stop("Missing value for --", key)
    result[[key]] <- x[[i + 1L]]
    i <- i + 2L
  }
  result
}
args <- parse_args(commandArgs(trailingOnly = TRUE))
stopifnot(args$mode %in% c("smoke", "full"))
project_root <- normalizePath(args$project_root, mustWork = TRUE)
p06_root <- file.path(project_root, "计算分析结果_严格模板复现版", "P06_caf_state_regulon")
core_dir <- file.path(p06_root, if (args$mode == "smoke") "_smoke" else "core")
work_dir <- file.path(p06_root, if (args$mode == "smoke") "scenic_smoke" else "scenic")
dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(work_dir, "int"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(work_dir, "output"), recursive = TRUE, showWarnings = FALSE)
remove_internal_plot_artifacts <- function() {
  plot_files <- list.files(
    work_dir, pattern = "\\.(pdf|png|svg|tiff?)$", recursive = TRUE,
    full.names = TRUE, ignore.case = TRUE
  )
  if (length(plot_files)) unlink(plot_files, force = TRUE)
  invisible(length(plot_files))
}
old_wd <- getwd()
on.exit({
  remove_internal_plot_artifacts()
  setwd(old_wd)
}, add = TRUE)
setwd(work_dir)

write_tsv <- function(x, name) {
  write.table(x, file.path(work_dir, name), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}
write_tsv_gz <- function(x, name) {
  con <- gzfile(file.path(work_dir, name), open = "wt")
  on.exit(close(con), add = TRUE)
  write.table(x, con, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
  close(con)
  on.exit(NULL, add = FALSE)
}
write_status <- function(status, stage, message, extra = character()) {
  writeLines(c(
    "phase_id: P06", "component: scenic_regulon", paste0("mode: ", args$mode),
    paste0("status: ", status), paste0("stage: ", stage),
    paste0("message: \"", gsub('"', "'", message), "\""), extra
  ), file.path(work_dir, "scenic_status.yaml"))
}

tryCatch({
  counts_path <- file.path(core_dir, "scenic_input_counts.rds")
  metadata_path <- file.path(core_dir, "scenic_input_cell_metadata.tsv")
  db_dir <- file.path(
    project_root, "计算分析计划_严格模板复现版", "environment",
    "cisTarget_mm10_refseq_r80_mc9nr_feather_v1"
  )
  db_names <- c(
    "mm10__refseq-r80__10kb_up_and_down_tss.mc9nr.feather",
    "mm10__refseq-r80__500bp_up_and_100bp_down_tss.mc9nr.feather"
  )
  stopifnot(file.exists(counts_path), file.exists(metadata_path), all(file.exists(file.path(db_dir, db_names))))
  expr_raw <- as.matrix(readRDS(counts_path))
  cell_meta <- read.delim(metadata_path, check.names = FALSE)
  stopifnot(identical(colnames(expr_raw), cell_meta$cell_id), !anyDuplicated(rownames(expr_raw)))

  n_cores <- if (args$mode == "smoke") 2L else min(8L, max(1L, parallel::detectCores() - 2L))
  scenic_options <- SCENIC::initializeScenic(
    org = "mgi", dbDir = db_dir, dbs = db_names,
    datasetTitle = paste("ENPP1 mouse CAF P06", args$mode), nCores = n_cores
  )
  scenic_options@settings$seed <- 20260810L
  saveRDS(scenic_options, file.path(work_dir, "scenic_options_initialized.rds"))
  write_status("running", "gene_filtering", "SCENIC initialized with mouse feather-v1 databases")

  min_counts <- 3 * 0.01 * ncol(expr_raw)
  min_samples <- 0.01 * ncol(expr_raw)
  genes_kept_full <- SCENIC::geneFiltering(
    expr_raw, scenicOptions = scenic_options,
    minCountsPerGene = min_counts, minSamples = min_samples
  )
  expr_filtered <- expr_raw[genes_kept_full, , drop = FALSE]
  smoke_cap_applied <- FALSE
  if (args$mode == "smoke" && nrow(expr_filtered) > 600L) {
    expr_dense <- as.matrix(log2(expr_filtered + 1))
    gene_variance <- apply(expr_dense, 1L, var)
    all_tfs <- intersect(SCENIC::getDbTfs(scenic_options), rownames(expr_dense))
    top_tfs <- head(names(sort(gene_variance[all_tfs], decreasing = TRUE)), 120L)
    top_other <- head(names(sort(gene_variance[setdiff(names(gene_variance), top_tfs)], decreasing = TRUE)), 480L)
    smoke_genes <- unique(c(top_tfs, top_other))
    expr_filtered <- expr_filtered[smoke_genes, , drop = FALSE]
    smoke_cap_applied <- TRUE
  }
  filter_registry <- data.frame(
    metric = c(
      "input_genes", "input_cells", "minCountsPerGene", "minSamples",
      "genes_after_template_filter", "genes_used_for_run", "smoke_cap_applied",
      "n_cores", "genie3_trees"
    ),
    value = c(
      nrow(expr_raw), ncol(expr_raw), min_counts, min_samples,
      length(genes_kept_full), nrow(expr_filtered), smoke_cap_applied,
      n_cores, ifelse(args$mode == "smoke", 100L, 1000L)
    )
  )
  write_tsv(filter_registry, "scenic_filter_and_runtime_parameters.tsv")
  write_tsv(data.frame(gene = genes_kept_full), "genes_after_template_filter.tsv")
  write_tsv(data.frame(gene = rownames(expr_filtered)), "genes_used_for_scenic_run.tsv")
  saveRDS(expr_filtered, file.path(work_dir, "expr_filtered_raw.rds"), compress = TRUE)

  corr_file <- SCENIC::getIntName(scenic_options, "corrMat")
  if (!file.exists(corr_file)) {
    write_status("running", "correlation", "Running SCENIC correlation stage")
    SCENIC::runCorrelation(expr_filtered, scenic_options)
  }

  expr_filtered_log <- log2(expr_filtered + 1)
  genie_file <- SCENIC::getIntName(scenic_options, "genie3ll")
  if (!file.exists(genie_file)) {
    part_pattern <- sub("\\.Rds$", "_part_", basename(SCENIC::getIntName(scenic_options, "genie3wm")))
    resume_previous <- length(list.files(dirname(SCENIC::getIntName(scenic_options, "genie3wm")), pattern = part_pattern)) > 0L
    write_status("running", "GENIE3", paste0("Running GENIE3; resume_previous=", resume_previous))
    if (args$mode == "smoke") {
      smoke_tfs <- intersect(SCENIC::getDbTfs(scenic_options), rownames(expr_filtered_log))
      SCENIC::runGenie3(
        expr_filtered_log, scenic_options, nParts = 4L, resumePreviousRun = resume_previous,
        allTFs = smoke_tfs, nTrees = 100L
      )
    } else {
      SCENIC::runGenie3(
        expr_filtered_log, scenic_options, nParts = 10L, resumePreviousRun = resume_previous
      )
    }
  }

  regulons_file <- SCENIC::getIntName(scenic_options, "regulons")
  if (!file.exists(regulons_file)) {
    write_status("running", "coexpression_modules", "Building GENIE3 co-expression modules")
    scenic_options <- SCENIC::runSCENIC_1_coexNetwork2modules(scenic_options)
    write_status("running", "RcisTarget_regulons", "Pruning modules with both mm10 motif databases")
    scenic_options <- SCENIC::runSCENIC_2_createRegulons(
      scenic_options, coexMethod = c("top5perTarget")
    )
  }

  auc_file <- SCENIC::getIntName(scenic_options, "aucell_regulonAUC")
  if (!file.exists(auc_file)) {
    write_status("running", "AUCell", "Scoring motif-pruned regulons in CAF cells")
    scenic_options@settings$nCores <- 1L
    expr_log_all <- log2(expr_raw + 1)
    scenic_options <- SCENIC::runSCENIC_3_scoreCells(scenic_options, expr_log_all)
  }
  saveRDS(scenic_options, file.path(work_dir, "scenic_options_final.rds"))

  link_list <- SCENIC::loadInt(scenic_options, "genie3ll")
  regulons <- SCENIC::loadInt(scenic_options, "regulons")
  aucell_regulons <- SCENIC::loadInt(scenic_options, "aucell_regulons")
  targets_info <- SCENIC::loadInt(scenic_options, "regulonTargetsInfo")
  regulon_auc_object <- SCENIC::loadInt(scenic_options, "aucell_regulonAUC")
  auc_matrix <- AUCell::getAUC(regulon_auc_object)
  keep_regulons <- SCENIC::onlyNonDuplicatedExtended(rownames(auc_matrix))
  auc_matrix <- auc_matrix[keep_regulons, , drop = FALSE]
  stopifnot(setequal(colnames(auc_matrix), cell_meta$cell_id))
  auc_matrix <- auc_matrix[, cell_meta$cell_id, drop = FALSE]

  link_list_df <- as.data.frame(link_list)
  write_tsv_gz(link_list_df, "genie3_link_list.tsv.gz")
  if (is.data.frame(targets_info) || is.matrix(targets_info)) {
    targets_info_df <- as.data.frame(targets_info)
    targets_info_df <- cbind(row_id = rownames(targets_info_df), targets_info_df)
    write_tsv_gz(targets_info_df, "regulon_targets_info.tsv.gz")
  }
  auc_df <- as.data.frame(auc_matrix, check.names = FALSE)
  auc_df$regulon <- rownames(auc_df)
  auc_df <- auc_df[, c("regulon", setdiff(colnames(auc_df), "regulon")), drop = FALSE]
  write_tsv_gz(auc_df, "regulon_auc_by_cell.tsv.gz")

  regulon_sizes <- data.frame(
    regulon = names(aucell_regulons),
    n_targets = vapply(aucell_regulons, length, integer(1)),
    targets_include_Enpp1 = vapply(aucell_regulons, function(x) "Enpp1" %in% x, logical(1))
  )
  write_tsv(regulon_sizes, "regulon_sizes_and_enpp1_membership.tsv")
  enpp1_regulon_rows <- do.call(rbind, lapply(names(aucell_regulons), function(regulon) {
    if (!"Enpp1" %in% aucell_regulons[[regulon]]) return(NULL)
    data.frame(regulon = regulon, target = "Enpp1", n_targets = length(aucell_regulons[[regulon]]))
  }))
  if (is.null(enpp1_regulon_rows)) {
    enpp1_regulon_rows <- data.frame(regulon = character(), target = character(), n_targets = integer())
  }
  write_tsv(enpp1_regulon_rows, "regulons_targeting_enpp1.tsv")

  state_summary_rows <- list()
  library_state_rows <- list()
  global_medians <- apply(auc_matrix, 1L, median)
  for (regulon in rownames(auc_matrix)) {
    for (state in sort(unique(cell_meta$caf_state))) {
      idx <- cell_meta$caf_state == state
      state_summary_rows[[length(state_summary_rows) + 1L]] <- data.frame(
        regulon = regulon, caf_state = state, n_cells = sum(idx),
        mean_auc = mean(auc_matrix[regulon, idx]), median_auc = median(auc_matrix[regulon, idx]),
        fraction_above_global_median = mean(auc_matrix[regulon, idx] > global_medians[[regulon]])
      )
      for (sample_id in sort(unique(cell_meta$sample_id))) {
        idx2 <- idx & cell_meta$sample_id == sample_id
        library_state_rows[[length(library_state_rows) + 1L]] <- data.frame(
          regulon = regulon, caf_state = state, sample_id = sample_id,
          n_cells = sum(idx2), mean_auc = if (sum(idx2)) mean(auc_matrix[regulon, idx2]) else NA_real_
        )
      }
    }
  }
  state_summary <- do.call(rbind, state_summary_rows)
  state_summary$mean_auc_other_states <- vapply(seq_len(nrow(state_summary)), function(i) {
    other <- cell_meta$caf_state != state_summary$caf_state[i]
    mean(auc_matrix[state_summary$regulon[i], other])
  }, numeric(1))
  state_summary$delta_state_vs_other <- state_summary$mean_auc - state_summary$mean_auc_other_states
  write_tsv_gz(state_summary, "regulon_activity_by_caf_state.tsv.gz")
  write_tsv_gz(do.call(rbind, library_state_rows), "regulon_activity_by_library_caf_state.tsv.gz")
  top_regulons <- do.call(rbind, lapply(split(state_summary, state_summary$caf_state), function(x) {
    head(x[order(x$delta_state_vs_other, decreasing = TRUE), ], 20L)
  }))
  write_tsv(top_regulons, "top20_regulons_by_caf_state.tsv")

  remove_internal_plot_artifacts()
  stopifnot(length(list.files(
    work_dir, pattern = "\\.(pdf|png|svg|tiff?)$", recursive = TRUE,
    full.names = TRUE, ignore.case = TRUE
  )) == 0L)

  write_status(
    "complete", "complete", "SCENIC GENIE3-RcisTarget-AUCell chain completed",
    c(
      paste0("input_cells: ", ncol(expr_raw)),
      paste0("genes_after_template_filter: ", length(genes_kept_full)),
      paste0("genes_used_for_run: ", nrow(expr_filtered)),
      paste0("regulons: ", nrow(auc_matrix)),
      paste0("regulons_targeting_enpp1: ", nrow(enpp1_regulon_rows)),
      "org: mgi", "figures_generated: 0"
    )
  )
  cat("P06_SCENIC_REGULON=PASS\n")
}, error = function(e) {
  write_status("failed", "runtime_error", conditionMessage(e))
  stop(e)
})
