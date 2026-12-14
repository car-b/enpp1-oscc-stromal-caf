#!/usr/bin/env Rscript

.libPaths(R.home("library"))
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(AUCell)
  library(SCENIC)
})
options(stringsAsFactors = FALSE, width = 180)
set.seed(20260810L)

parse_args <- function(x) {
  result <- list(project_root = "/path/to/enpp1_project")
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
project_root <- normalizePath(args$project_root, mustWork = TRUE)
p06_root <- file.path(project_root, "计算分析结果_严格模板复现版", "P06_caf_state_regulon")
core_dir <- file.path(p06_root, "core")
scenic_dir <- file.path(p06_root, "scenic")
verify_dir <- file.path(p06_root, "_verification")
dir.create(verify_dir, recursive = TRUE, showWarnings = FALSE)

checks <- list()
add_check <- function(check_id, passed, observed, expected, evidence_file) {
  checks[[length(checks) + 1L]] <<- data.frame(
    check_id = check_id,
    passed = isTRUE(passed),
    observed = as.character(observed),
    expected = as.character(expected),
    evidence_file = evidence_file,
    stringsAsFactors = FALSE
  )
}
same_num <- function(x, y, tolerance = 1e-10) {
  isTRUE(all.equal(as.numeric(x), as.numeric(y), tolerance = tolerance, check.attributes = FALSE))
}

p01_path <- file.path(
  project_root, "计算分析结果_严格模板复现版", "P01_mouse_qc_annotation",
  "p01_mouse_seurat_annotated.rds"
)
required <- c(
  p01_path,
  file.path(core_dir, "scenic_input_counts.rds"),
  file.path(core_dir, "scenic_input_cell_metadata.tsv"),
  file.path(core_dir, "caf_state_counts.tsv"),
  file.path(core_dir, "caf_state_library_coverage.tsv"),
  file.path(core_dir, "enpp1_state_support.tsv"),
  file.path(core_dir, "resolution_sweep_cluster_diagnostics.tsv"),
  file.path(core_dir, "resolution_selection.tsv"),
  file.path(core_dir, "monocle_cds.rds"),
  file.path(core_dir, "monocle_cell_pseudotime.tsv"),
  file.path(core_dir, "monocle_state_differential_genes.tsv.gz"),
  file.path(scenic_dir, "int", "1.1_genesKept.Rds"),
  file.path(scenic_dir, "int", "3.1_regulons_forAUCell.Rds"),
  file.path(scenic_dir, "int", "3.3_aucellRankings.Rds"),
  file.path(scenic_dir, "int", "3.4_regulonAUC.Rds"),
  file.path(scenic_dir, "regulon_auc_by_cell.tsv.gz"),
  file.path(scenic_dir, "regulon_activity_by_caf_state.tsv.gz")
)
if (!all(file.exists(required))) {
  stop("Verification inputs missing: ", paste(required[!file.exists(required)], collapse = "; "))
}

message("Independently reloading P01 and reconstructing the frozen CAF input")
p01 <- readRDS(p01_path)
caf_cells <- rownames(p01[[]])[p01$parent_cell_type == "CAF_fibroblast"]
p01_counts <- GetAssayData(p01, assay = "RNA", slot = "counts")[, caf_cells, drop = FALSE]
p01_meta <- p01[[]][caf_cells, , drop = FALSE]
add_check("P01_CAF_CELL_COUNT", length(caf_cells) == 376L, length(caf_cells), 376L, basename(p01_path))
add_check("P01_CAF_LIBRARY_COUNT", length(unique(p01_meta$sample_id)) == 8L,
          length(unique(p01_meta$sample_id)), 8L, basename(p01_path))

scenic_counts <- readRDS(file.path(core_dir, "scenic_input_counts.rds"))
cell_meta <- read.delim(file.path(core_dir, "scenic_input_cell_metadata.tsv"), check.names = FALSE)
rownames(cell_meta) <- cell_meta$cell_id
add_check("CORE_CELL_IDS_MATCH_P01", setequal(colnames(scenic_counts), caf_cells),
          length(intersect(colnames(scenic_counts), caf_cells)), length(caf_cells), "scenic_input_counts.rds")
raw_equal <- identical(
  as.matrix(p01_counts[, colnames(scenic_counts), drop = FALSE]),
  as.matrix(scenic_counts)
)
add_check("CORE_RAW_COUNTS_MATCH_P01", raw_equal, raw_equal, TRUE, "scenic_input_counts.rds")
meta_sample_equal <- identical(
  as.character(p01_meta[cell_meta$cell_id, "sample_id"]),
  as.character(cell_meta$sample_id)
)
add_check("CORE_SAMPLE_IDS_MATCH_P01", meta_sample_equal, meta_sample_equal, TRUE,
          "scenic_input_cell_metadata.tsv")

message("Recomputing state counts, library recurrence, and Enpp1 support from raw counts")
state_counts_saved <- read.delim(file.path(core_dir, "caf_state_counts.tsv"), check.names = FALSE)
state_counts_new <- as.data.frame(table(cell_meta$caf_state), stringsAsFactors = FALSE)
names(state_counts_new) <- c("caf_state", "n_cells")
state_counts_saved <- state_counts_saved[order(state_counts_saved$caf_state), ]
state_counts_new <- state_counts_new[order(state_counts_new$caf_state), ]
state_counts_ok <- identical(as.character(state_counts_new$caf_state), as.character(state_counts_saved$caf_state)) &&
  identical(as.integer(state_counts_new$n_cells), as.integer(state_counts_saved$n_cells))
add_check("CAF_STATE_COUNTS_RECOMPUTED", state_counts_ok,
          paste(state_counts_new$n_cells, collapse = ","),
          paste(state_counts_saved$n_cells, collapse = ","), "caf_state_counts.tsv")

coverage_saved <- read.delim(file.path(core_dir, "caf_state_library_coverage.tsv"), check.names = FALSE)
coverage_new <- aggregate(
  rep(1L, nrow(cell_meta)),
  by = list(sample_id = cell_meta$sample_id, caf_state = cell_meta$caf_state),
  FUN = sum
)
names(coverage_new)[3L] <- "n_cells"
coverage_grid <- expand.grid(
  sample_id = sort(unique(cell_meta$sample_id)),
  caf_state = sort(unique(cell_meta$caf_state)),
  stringsAsFactors = FALSE
)
coverage_new <- merge(coverage_grid, coverage_new, by = c("sample_id", "caf_state"), all.x = TRUE)
coverage_new$n_cells[is.na(coverage_new$n_cells)] <- 0L
coverage_cmp <- merge(
  coverage_saved[, c("sample_id", "caf_state", "n_cells")], coverage_new,
  by = c("sample_id", "caf_state"), suffixes = c("_saved", "_new"), all = TRUE
)
coverage_ok <- nrow(coverage_cmp) == nrow(coverage_saved) &&
  all(coverage_cmp$n_cells_saved == coverage_cmp$n_cells_new)
add_check("CAF_STATE_LIBRARY_COVERAGE_RECOMPUTED", coverage_ok,
          nrow(coverage_cmp), nrow(coverage_saved), "caf_state_library_coverage.tsv")

lib_size <- Matrix::colSums(scenic_counts)
enpp1_raw <- as.numeric(scenic_counts["Enpp1", cell_meta$cell_id, drop = TRUE])
names(enpp1_raw) <- cell_meta$cell_id
enpp1_log <- log1p(enpp1_raw / lib_size[cell_meta$cell_id] * 10000)
enpp1_saved <- read.delim(file.path(core_dir, "enpp1_state_support.tsv"), check.names = FALSE)
enpp1_new <- do.call(rbind, lapply(sort(unique(cell_meta$caf_state)), function(state) {
  sample_rows <- lapply(sort(unique(cell_meta$sample_id)), function(sample_id) {
    cells <- cell_meta$cell_id[cell_meta$caf_state == state & cell_meta$sample_id == sample_id]
    data.frame(
      sample_id = sample_id, n_cells = length(cells),
      positive_cells = sum(enpp1_raw[cells] > 0), raw_umi = sum(enpp1_raw[cells]),
      mean_log = if (length(cells)) mean(enpp1_log[cells]) else NA_real_
    )
  })
  x <- do.call(rbind, sample_rows)
  eligible <- x$n_cells >= 3L
  detected <- x$positive_cells > 0L
  data.frame(
    caf_state = state, n_cells = sum(x$n_cells), total_enpp1_umi = sum(x$raw_umi),
    eligible_libraries_ge3cells = sum(eligible), detected_libraries = sum(detected),
    detected_eligible_libraries = sum(eligible & detected),
    library_balanced_mean_log = mean(x$mean_log[eligible], na.rm = TRUE)
  )
}))
enpp1_cmp <- merge(enpp1_saved, enpp1_new, by = "caf_state", suffixes = c("_saved", "_new"))
enpp1_exact_fields <- c(
  "n_cells", "total_enpp1_umi", "eligible_libraries_ge3cells",
  "detected_libraries", "detected_eligible_libraries"
)
enpp1_exact_ok <- all(vapply(enpp1_exact_fields, function(field) {
  identical(as.integer(enpp1_cmp[[paste0(field, "_saved")]]),
            as.integer(enpp1_cmp[[paste0(field, "_new")]]))
}, logical(1)))
enpp1_mean_ok <- same_num(
  enpp1_cmp$library_balanced_mean_log_saved,
  enpp1_cmp$library_balanced_mean_log_new,
  tolerance = 1e-10
)
add_check("ENPP1_RAW_SUPPORT_RECOMPUTED", enpp1_exact_ok, enpp1_exact_ok, TRUE, "enpp1_state_support.tsv")
add_check("ENPP1_BALANCED_MEAN_RECOMPUTED", enpp1_mean_ok,
          max(abs(enpp1_cmp$library_balanced_mean_log_saved - enpp1_cmp$library_balanced_mean_log_new)),
          "<=1e-10", "enpp1_state_support.tsv")
high_state_new <- enpp1_new$caf_state[which.max(enpp1_new$library_balanced_mean_log)]
high_state_saved <- enpp1_saved$caf_state[enpp1_saved$enpp1_highest_state]
add_check("ENPP1_HIGHEST_STATE_RECOMPUTED", identical(high_state_new, high_state_saved),
          high_state_new, paste(high_state_saved, collapse = ","), "enpp1_state_support.tsv")

message("Recomputing the frozen resolution gate and trajectory invariants")
diag <- read.delim(file.path(core_dir, "resolution_sweep_cluster_diagnostics.tsv"), check.names = FALSE)
res_saved <- read.delim(file.path(core_dir, "resolution_selection.tsv"), check.names = FALSE)
res_new <- do.call(rbind, lapply(split(diag, diag$resolution), function(x) {
  data.frame(
    resolution = unique(x$resolution), n_clusters = nrow(x),
    all_clusters_pass = all(x$n_cells >= 20L & x$n_libraries_ge2 >= 3L & x$max_library_fraction <= 0.65)
  )
}))
res_new$resolution_pass <- res_new$n_clusters >= 2L & res_new$n_clusters <= 6L & res_new$all_clusters_pass
selected_new <- max(res_new$resolution[res_new$resolution_pass])
selected_saved <- res_saved$resolution[res_saved$selected]
add_check("RESOLUTION_GATE_RECOMPUTED", same_num(selected_new, selected_saved),
          selected_new, paste(selected_saved, collapse = ","), "resolution_selection.tsv")

cds <- readRDS(file.path(core_dir, "monocle_cds.rds"))
pseudotime_saved <- read.delim(file.path(core_dir, "monocle_cell_pseudotime.tsv"), check.names = FALSE)
cds_pd <- Biobase::pData(cds)
cell_col <- if ("cell_id" %in% names(pseudotime_saved)) "cell_id" else names(pseudotime_saved)[1L]
pseudotime_cmp <- pseudotime_saved[match(rownames(cds_pd), pseudotime_saved[[cell_col]]), ]
pt_ok <- all(is.finite(cds_pd$Pseudotime)) && same_num(cds_pd$Pseudotime, pseudotime_cmp$Pseudotime, 1e-10)
add_check("MONOCLE_PSEUDOTIME_OBJECT_EXPORT_MATCH", pt_ok,
          sum(is.finite(cds_pd$Pseudotime)), nrow(cell_meta), "monocle_cell_pseudotime.tsv")
trajectory_de <- read.delim(file.path(core_dir, "monocle_state_differential_genes.tsv.gz"), check.names = FALSE)
p_col <- intersect(c("pval", "p_value", "pvalue"), names(trajectory_de))[1L]
ordering_count <- sum(trajectory_de[[p_col]] < 0.01, na.rm = TRUE)
add_check("MONOCLE_ORDERING_GENE_COUNT", ordering_count == 1688L,
          ordering_count, 1688L, "monocle_state_differential_genes.tsv.gz")

message("Independently checking SCENIC gene gates, regulon AUC, and state summaries")
genes_kept <- readRDS(file.path(scenic_dir, "int", "1.1_genesKept.Rds"))
min_counts <- 3 * 0.01 * ncol(scenic_counts)
min_samples <- 0.01 * ncol(scenic_counts)
manual_gate <- rownames(scenic_counts)[
  Matrix::rowSums(scenic_counts) > min_counts & Matrix::rowSums(scenic_counts > 0) > min_samples
]
add_check("SCENIC_FILTERED_GENES_PASS_NUMERIC_GATES", all(genes_kept %in% manual_gate),
          length(genes_kept), length(manual_gate), "int/1.1_genesKept.Rds")
genes_export <- read.delim(file.path(scenic_dir, "genes_after_template_filter.tsv"), check.names = FALSE)$gene
add_check("SCENIC_FILTERED_GENE_EXPORT_MATCH", identical(genes_kept, genes_export),
          length(genes_export), length(genes_kept), "genes_after_template_filter.tsv")

regulons <- readRDS(file.path(scenic_dir, "int", "3.1_regulons_forAUCell.Rds"))
rankings <- readRDS(file.path(scenic_dir, "int", "3.3_aucellRankings.Rds"))
auc_saved_object <- readRDS(file.path(scenic_dir, "int", "3.4_regulonAUC.Rds"))
auc_max_rank <- as.integer(rankings@nGenesDetected["1%"])
auc_recomputed_object <- AUCell::AUCell_calcAUC(
  regulons, rankings, aucMaxRank = auc_max_rank, nCores = 1L
)
auc_saved <- AUCell::getAUC(auc_saved_object)
auc_recomputed <- AUCell::getAUC(auc_recomputed_object)
auc_names_ok <- setequal(rownames(auc_saved), rownames(auc_recomputed)) &&
  setequal(colnames(auc_saved), colnames(auc_recomputed))
if (auc_names_ok) {
  auc_recomputed <- auc_recomputed[rownames(auc_saved), colnames(auc_saved), drop = FALSE]
}
auc_values_ok <- auc_names_ok && same_num(auc_saved, auc_recomputed, tolerance = 1e-12)
add_check("AUCELL_AUC_RECOMPUTED_FROM_REGULONS_AND_RANKINGS", auc_values_ok,
          if (auc_names_ok) max(abs(auc_saved - auc_recomputed)) else "name_mismatch",
          "<=1e-12", "int/3.4_regulonAUC.Rds")

keep_regulons <- SCENIC::onlyNonDuplicatedExtended(rownames(auc_saved))
auc_report <- auc_saved[keep_regulons, , drop = FALSE]

auc_export <- read.delim(file.path(scenic_dir, "regulon_auc_by_cell.tsv.gz"), check.names = FALSE)
auc_export_mat <- as.matrix(auc_export[, setdiff(names(auc_export), "regulon"), drop = FALSE])
rownames(auc_export_mat) <- auc_export$regulon
auc_export_ok <- setequal(rownames(auc_export_mat), rownames(auc_report)) &&
  setequal(colnames(auc_export_mat), colnames(auc_report))
if (auc_export_ok) {
  auc_export_cmp <- auc_export_mat[rownames(auc_report), colnames(auc_report), drop = FALSE]
  auc_export_ok <- same_num(auc_export_cmp, auc_report, tolerance = 1e-12)
}
add_check("AUCELL_CELL_EXPORT_MATCH", auc_export_ok, auc_export_ok, TRUE, "regulon_auc_by_cell.tsv.gz")

state_saved <- read.delim(file.path(scenic_dir, "regulon_activity_by_caf_state.tsv.gz"), check.names = FALSE)
state_rows <- list()
global_medians <- apply(auc_report, 1L, median)
for (regulon in rownames(auc_report)) {
  for (state in sort(unique(cell_meta$caf_state))) {
    idx <- cell_meta$caf_state == state
    state_rows[[length(state_rows) + 1L]] <- data.frame(
      regulon = regulon, caf_state = state, n_cells = sum(idx),
      mean_auc = mean(auc_report[regulon, idx]),
      median_auc = median(auc_report[regulon, idx]),
      fraction_above_global_median = mean(auc_report[regulon, idx] > global_medians[[regulon]])
    )
  }
}
state_new <- do.call(rbind, state_rows)
state_new$mean_auc_other_states <- vapply(seq_len(nrow(state_new)), function(i) {
  mean(auc_report[state_new$regulon[i], cell_meta$caf_state != state_new$caf_state[i]])
}, numeric(1))
state_new$delta_state_vs_other <- state_new$mean_auc - state_new$mean_auc_other_states
state_cmp <- merge(state_saved, state_new, by = c("regulon", "caf_state"), suffixes = c("_saved", "_new"))
state_fields <- c(
  "n_cells", "mean_auc", "median_auc", "fraction_above_global_median",
  "mean_auc_other_states", "delta_state_vs_other"
)
state_ok <- nrow(state_cmp) == nrow(state_saved) && all(vapply(state_fields, function(field) {
  same_num(state_cmp[[paste0(field, "_saved")]], state_cmp[[paste0(field, "_new")]], 1e-12)
}, logical(1)))
add_check("AUCELL_STATE_SUMMARIES_RECOMPUTED", state_ok,
          nrow(state_cmp), nrow(state_saved), "regulon_activity_by_caf_state.tsv.gz")

plot_files <- list.files(
  p06_root, pattern = "\\.(pdf|png|svg|tiff?)$", recursive = TRUE,
  full.names = TRUE, ignore.case = TRUE
)
add_check("P06_ZERO_PLOT_FILES", length(plot_files) == 0L, length(plot_files), 0L, p06_root)

checks_df <- do.call(rbind, checks)
write.table(
  checks_df, file.path(verify_dir, "P06_independent_verification.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
)
passed <- all(checks_df$passed)
writeLines(c(
  "phase_id: P06",
  "verification: independent_recomputation",
  paste0("status: ", if (passed) "PASS" else "FAIL"),
  paste0("checks_passed: ", sum(checks_df$passed)),
  paste0("checks_total: ", nrow(checks_df)),
  paste0("plot_files: ", length(plot_files))
), file.path(verify_dir, "P06_verification_status.yaml"))

if (!passed) {
  stop("P06 verification failed: ", paste(checks_df$check_id[!checks_df$passed], collapse = ", "))
}
cat("P06_INDEPENDENT_VERIFICATION=PASS\n")
