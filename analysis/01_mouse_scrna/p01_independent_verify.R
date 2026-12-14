#!/usr/bin/env Rscript

# Independent P01 verification.  Re-reads all eight raw 10x matrices and
# recomputes the S01 gene/cell QC before inspecting the final object.

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(Matrix))

root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
raw_root <- file.path(root, "\u539f\u59cb\u6570\u636e", "\u5ba2\u6237\u5c0f\u9f20\u5355\u7ec6\u80de\u6d4b\u5e8f_\u4e09\u8054\u77e9\u9635")
result_parent <- file.path(root, "\u8ba1\u7b97\u5206\u6790\u7ed3\u679c_\u4e25\u683c\u6a21\u677f\u590d\u73b0\u7248")
p00 <- file.path(result_parent, "P00_data_contract")
result <- file.path(result_parent, "P01_mouse_qc_annotation")

read_gz_table <- function(path, ...) {
  con <- gzfile(path, open = "rt")
  on.exit(close(con), add = TRUE)
  read.delim(con, ...)
}

read_10x_gz <- function(data_dir) {
  features <- read_gz_table(
    file.path(data_dir, "features.tsv.gz"), header = FALSE,
    col.names = c("feature_id", "feature_symbol", "feature_type"),
    check.names = FALSE
  )
  barcodes <- read_gz_table(
    file.path(data_dir, "barcodes.tsv.gz"), header = FALSE,
    col.names = "barcode", check.names = FALSE
  )
  con <- gzfile(file.path(data_dir, "matrix.mtx.gz"), open = "rt")
  mat <- Matrix::readMM(con)
  close(con)
  if (nrow(mat) != nrow(features) || ncol(mat) != nrow(barcodes)) stop("Raw 10x dimensions disagree")
  rownames(mat) <- make.unique(features$feature_symbol)
  colnames(mat) <- barcodes$barcode
  list(matrix = as(mat, "dgCMatrix"), features = features)
}

checks <- list()
add_check <- function(id, pass, observed, expected) {
  checks[[length(checks) + 1L]] <<- data.frame(
    check_id = id,
    status = if (isTRUE(pass)) "PASS" else "FAIL",
    observed = paste(observed, collapse = ";"),
    expected = paste(expected, collapse = ";"),
    stringsAsFactors = FALSE
  )
}

design <- read.delim(file.path(p00, "mouse_design_frozen.tsv"), check.names = FALSE)
colnames(design)[[1]] <- "library_id"
main <- toupper(as.character(design$include_in_main_inference)) == "TRUE"
sample_ids <- as.character(design$library_id[main])
expected_samples <- c("M10", "M18", "M19", "M2", "M6", "M8_9", "M93_81", "M96")
add_check("P01-IV-01_frozen_sample_set", identical(sample_ids, expected_samples), sample_ids, expected_samples)

matrices <- vector("list", length(sample_ids))
names(matrices) <- sample_ids
feature_reference <- NULL
feature_table <- NULL
gene_detection <- NULL
raw_cells_by_sample <- integer(length(sample_ids))
names(raw_cells_by_sample) <- sample_ids

for (sid in sample_ids) {
  loaded <- read_10x_gz(file.path(raw_root, sid))
  mat <- loaded$matrix
  if (is.null(feature_reference)) {
    feature_reference <- rownames(mat)
    feature_table <- loaded$features
    gene_detection <- integer(nrow(mat))
  } else if (!identical(rownames(mat), feature_reference)) {
    stop(sprintf("Feature order drift in %s", sid))
  }
  gene_detection <- gene_detection + Matrix::rowSums(mat > 0)
  raw_cells_by_sample[[sid]] <- ncol(mat)
  matrices[[sid]] <- mat
}

gene_keep <- gene_detection >= 3
add_check("P01-IV-02_gene_rule_nonempty", sum(gene_keep) > 0, sum(gene_keep), ">0")

recomputed <- list()
for (sid in sample_ids) {
  mat <- matrices[[sid]][gene_keep, , drop = FALSE]
  n_count <- Matrix::colSums(mat)
  n_feature <- Matrix::colSums(mat > 0)
  mito <- grepl("^mt-", rownames(mat))
  percent_mt <- if (any(mito)) 100 * Matrix::colSums(mat[mito, , drop = FALSE]) / n_count else rep(0, ncol(mat))
  qc_pass <- n_feature >= 500 & n_feature <= 6000 & percent_mt <= 20
  reason <- rep("retained", ncol(mat))
  for (i in seq_len(ncol(mat))) {
    flags <- character(0)
    if (n_feature[[i]] < 500) flags <- c(flags, "nFeature_RNA<500")
    if (n_feature[[i]] > 6000) flags <- c(flags, "nFeature_RNA>6000")
    if (percent_mt[[i]] > 20) flags <- c(flags, "percent.mt>20")
    if (length(flags) > 0) reason[[i]] <- paste(flags, collapse = ";")
  }
  recomputed[[sid]] <- data.frame(
    cell_id = paste(sid, colnames(mat), sep = "__"),
    sample_id = sid,
    nCount_RNA = as.numeric(n_count),
    nFeature_RNA = as.numeric(n_feature),
    percent_mt = as.numeric(percent_mt),
    qc_pass = qc_pass,
    qc_reason = reason,
    stringsAsFactors = FALSE
  )
}
rm(matrices)
invisible(gc())
recomputed <- do.call(rbind, recomputed)
rownames(recomputed) <- NULL

ledger <- read_gz_table(file.path(result, "qc_cell_ledger.tsv.gz"), check.names = FALSE)
ledger$qc_pass <- toupper(as.character(ledger$qc_pass)) == "TRUE"
ledger$analysis_selected <- toupper(as.character(ledger$analysis_selected)) == "TRUE"
ledger_idx <- match(recomputed$cell_id, ledger$cell_id)
add_check("P01-IV-03_raw_cell_count", nrow(recomputed) == sum(raw_cells_by_sample), nrow(recomputed), sum(raw_cells_by_sample))
add_check("P01-IV-04_ledger_exact_cell_set", !any(is.na(ledger_idx)) && nrow(ledger) == nrow(recomputed), sum(!is.na(ledger_idx)), nrow(recomputed))
ledger_match <- ledger[ledger_idx, , drop = FALSE]
add_check("P01-IV-05_nCount_exact", identical(as.numeric(ledger_match$nCount_RNA), recomputed$nCount_RNA), max(abs(as.numeric(ledger_match$nCount_RNA) - recomputed$nCount_RNA)), 0)
add_check("P01-IV-06_nFeature_exact", identical(as.numeric(ledger_match$nFeature_RNA), recomputed$nFeature_RNA), max(abs(as.numeric(ledger_match$nFeature_RNA) - recomputed$nFeature_RNA)), 0)
add_check("P01-IV-07_percent_mt_tolerance", max(abs(as.numeric(ledger_match$percent_mt) - recomputed$percent_mt)) < 1e-10, max(abs(as.numeric(ledger_match$percent_mt) - recomputed$percent_mt)), "<1e-10")
add_check("P01-IV-08_qc_pass_exact", identical(ledger_match$qc_pass, recomputed$qc_pass), sum(ledger_match$qc_pass != recomputed$qc_pass), 0)
add_check("P01-IV-09_qc_reason_exact", identical(as.character(ledger_match$qc_reason), recomputed$qc_reason), sum(as.character(ledger_match$qc_reason) != recomputed$qc_reason), 0)
add_check("P01-IV-10_full_run_selected_equals_qc", identical(ledger$analysis_selected, ledger$qc_pass), sum(ledger$analysis_selected != ledger$qc_pass), 0)

feature_ledger <- read_gz_table(file.path(result, "feature_ledger.tsv.gz"), check.names = FALSE)
feature_expected <- feature_table[gene_keep, , drop = FALSE]
feature_idx <- match(feature_expected$feature_id, feature_ledger$feature_id)
feature_detection_equal <- !any(is.na(feature_idx)) && all(
  as.numeric(feature_ledger$cells_detected_raw[feature_idx]) == gene_detection[gene_keep]
)
add_check("P01-IV-11_gene_keep_count", nrow(feature_ledger) == sum(gene_keep), nrow(feature_ledger), sum(gene_keep))
add_check("P01-IV-12_gene_detection_exact", feature_detection_equal, sum(feature_detection_equal), TRUE)

obj <- readRDS(file.path(result, "p01_mouse_seurat_annotated.rds"))
retained_ids <- recomputed$cell_id[recomputed$qc_pass]
add_check("P01-IV-13_object_cell_count", ncol(obj) == length(retained_ids), ncol(obj), length(retained_ids))
add_check("P01-IV-14_object_gene_count", nrow(obj) == sum(gene_keep), nrow(obj), sum(gene_keep))
add_check("P01-IV-15_object_exact_retained_set", identical(sort(colnames(obj)), sort(retained_ids)), length(intersect(colnames(obj), retained_ids)), length(retained_ids))
add_check("P01-IV-16_object_sample_set", identical(sort(unique(as.character(obj$sample_id))), sort(sample_ids)), sort(unique(as.character(obj$sample_id))), sort(sample_ids))
add_check("P01-IV-17_no_excluded_libraries", !any(obj$sample_id %in% c("M13_14", "M90")), paste(unique(obj$sample_id[obj$sample_id %in% c("M13_14", "M90")]), collapse = ";"), "none")
add_check("P01-IV-18_variable_features_200", length(VariableFeatures(obj)) == 200, length(VariableFeatures(obj)), 200)
add_check("P01-IV-19_pca_20", ncol(Embeddings(obj, "pca")) == 20, ncol(Embeddings(obj, "pca")), 20)
add_check("P01-IV-20_umap_2", ncol(Embeddings(obj, "umap")) == 2, ncol(Embeddings(obj, "umap")), 2)
add_check("P01-IV-21_global_clusters_8", length(unique(obj$p01_global_cluster)) == 8, length(unique(obj$p01_global_cluster)), 8)
add_check("P01-IV-22_unique_cell_parent_nested", !any(is.na(obj$parent_cell_type)) && !any(is.na(obj$nested_state)) && length(obj$parent_cell_type) == ncol(obj) && length(obj$nested_state) == ncol(obj), ncol(obj), ncol(obj))
add_check("P01-IV-23_no_pending_labels", !any(grepl("PENDING", obj$parent_cell_type)) && !any(grepl("PENDING", obj$nested_state)), sum(grepl("PENDING", c(obj$parent_cell_type, obj$nested_state))), 0)

evidence <- read.delim(file.path(result, "annotation_evidence.tsv"), check.names = FALSE)
add_check("P01-IV-24_nested_states_have_evidence", setequal(unique(obj$nested_state), unique(evidence$nested_state)), length(unique(evidence$nested_state)), length(unique(obj$nested_state)))
add_check("P01-IV-25_marker_evidence_nonempty", all(nzchar(evidence$marker_evidence)), sum(!nzchar(evidence$marker_evidence)), 0)

hierarchy <- read.delim(file.path(result, "parent_nested_hierarchy.tsv"), check.names = FALSE)
state_parent_counts <- tapply(hierarchy$parent_cell_type, hierarchy$nested_state, function(x) length(unique(x)))
add_check("P01-IV-26_nested_state_one_parent", all(state_parent_counts == 1), max(state_parent_counts), 1)
add_check("P01-IV-27_hierarchy_cell_conservation", sum(hierarchy$cells) == ncol(obj), sum(hierarchy$cells), ncol(obj))

parent_coverage <- read.delim(file.path(result, "parent_cell_type_library_coverage.tsv"), check.names = FALSE)
nested_coverage <- read.delim(file.path(result, "nested_state_library_coverage.tsv"), check.names = FALSE)
add_check("P01-IV-28_parent_coverage_grid", nrow(parent_coverage) == length(sample_ids) * length(unique(obj$parent_cell_type)), nrow(parent_coverage), length(sample_ids) * length(unique(obj$parent_cell_type)))
add_check("P01-IV-29_nested_coverage_grid", nrow(nested_coverage) == length(sample_ids) * length(unique(obj$nested_state)), nrow(nested_coverage), length(sample_ids) * length(unique(obj$nested_state)))
add_check("P01-IV-30_coverage_cell_conservation", sum(parent_coverage$cells) == ncol(obj) && sum(nested_coverage$cells) == ncol(obj), c(sum(parent_coverage$cells), sum(nested_coverage$cells)), ncol(obj))

figure_files <- list.files(result, recursive = TRUE, pattern = "\\.(png|pdf|svg|jpg|jpeg|tiff)$", ignore.case = TRUE)
add_check("P01-IV-31_no_figures", length(figure_files) == 0, length(figure_files), 0)
add_check("P01-IV-32_exact_Seurat_version", as.character(packageVersion("Seurat")) == "3.1.5", as.character(packageVersion("Seurat")), "3.1.5")

verification <- do.call(rbind, checks)
write.table(
  verification,
  file.path(result, "independent_verification.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
)
passed <- sum(verification$status == "PASS")
failed <- sum(verification$status == "FAIL")
summary_lines <- c(
  "phase_id: P01",
  "verification: independent_recomputation",
  sprintf("status: %s", if (failed == 0) "PASS" else "FAIL"),
  sprintf("checks_total: %d", nrow(verification)),
  sprintf("checks_passed: %d", passed),
  sprintf("checks_failed: %d", failed),
  sprintf("raw_cells_recomputed: %d", nrow(recomputed)),
  sprintf("retained_cells_recomputed: %d", sum(recomputed$qc_pass)),
  sprintf("genes_recomputed: %d", sum(gene_keep)),
  sprintf("final_object_cells: %d", ncol(obj)),
  sprintf("final_object_genes: %d", nrow(obj))
)
writeLines(summary_lines, file.path(result, "independent_verification_summary.yaml"), useBytes = TRUE)
if (failed > 0) stop(sprintf("Independent verification failed %d checks", failed))
cat(sprintf("P01_INDEPENDENT_VERIFICATION\tPASS\t%d/%d checks\n", passed, nrow(verification)))

