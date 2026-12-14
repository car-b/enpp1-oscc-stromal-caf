#!/usr/bin/env Rscript

# P01 stage A: exact S01 Seurat 3.1.5 QC, normalization, clustering and
# cluster-marker discovery.  This script deliberately does not integrate
# libraries, infer doublets, inspect treatment effects, or draw figures.

options(stringsAsFactors = FALSE)
set.seed(20230306)

suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(Matrix))

parse_arg <- function(name, default = NULL) {
  args <- commandArgs(trailingOnly = TRUE)
  prefix <- paste0("--", name, "=")
  hit <- args[startsWith(args, prefix)]
  if (length(hit) == 0) return(default)
  sub(prefix, "", hit[[1]], fixed = TRUE)
}

write_tsv <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  con <- if (grepl("\\.gz$", path)) gzfile(path, open = "wt") else file(path, open = "wt")
  on.exit(close(con), add = TRUE)
  write.table(x, con, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

stage <- function(text) {
  stamp <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  cat(sprintf("\n[%s] %s\n", stamp, text))
  flush.console()
}

read_10x_gz <- function(data_dir) {
  feature_path <- file.path(data_dir, "features.tsv.gz")
  barcode_path <- file.path(data_dir, "barcodes.tsv.gz")
  matrix_path <- file.path(data_dir, "matrix.mtx.gz")
  feature_con <- gzfile(feature_path, open = "rt")
  features <- read.delim(
    feature_con, header = FALSE, stringsAsFactors = FALSE,
    col.names = c("feature_id", "feature_symbol", "feature_type"),
    check.names = FALSE
  )
  close(feature_con)
  barcode_con <- gzfile(barcode_path, open = "rt")
  barcodes <- read.delim(
    barcode_con, header = FALSE, stringsAsFactors = FALSE,
    col.names = "barcode", check.names = FALSE
  )
  close(barcode_con)
  matrix_con <- gzfile(matrix_path, open = "rt")
  on.exit(close(matrix_con), add = TRUE)
  mat <- Matrix::readMM(matrix_con)
  if (nrow(mat) != nrow(features) || ncol(mat) != nrow(barcodes)) {
    stop("10x matrix, feature and barcode dimensions do not agree")
  }
  rownames(mat) <- make.unique(features$feature_symbol)
  colnames(mat) <- barcodes$barcode
  mat <- as(mat, "dgCMatrix")
  attr(mat, "feature_table") <- features
  mat
}

mode <- parse_arg("mode", "full")
if (!mode %in% c("smoke", "full")) stop("--mode must be smoke or full")

project_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
raw_root <- file.path(project_root, "\u539f\u59cb\u6570\u636e", "\u5ba2\u6237\u5c0f\u9f20\u5355\u7ec6\u80de\u6d4b\u5e8f_\u4e09\u8054\u77e9\u9635")
p00_root <- file.path(project_root, "\u8ba1\u7b97\u5206\u6790\u7ed3\u679c_\u4e25\u683c\u6a21\u677f\u590d\u73b0\u7248", "P00_data_contract")
result_root <- file.path(project_root, "\u8ba1\u7b97\u5206\u6790\u7ed3\u679c_\u4e25\u683c\u6a21\u677f\u590d\u73b0\u7248", "P01_mouse_qc_annotation")
out_root <- if (mode == "smoke") file.path(result_root, "_smoke") else result_root
checkpoint_root <- file.path(out_root, "checkpoints")
dir.create(checkpoint_root, recursive = TRUE, showWarnings = FALSE)

log_path <- file.path(out_root, paste0("p01_qc_cluster_", mode, ".log"))
log_con <- file(log_path, open = "wt")
sink(log_con, type = "output", split = TRUE)
sink(log_con, type = "message")
on.exit({
  sink(type = "message")
  sink(type = "output")
  close(log_con)
}, add = TRUE)

stage(sprintf("P01 stage A start; mode=%s", mode))
if (as.character(packageVersion("Seurat")) != "3.1.5") {
  stop("Seurat version drift: expected 3.1.5")
}

design_path <- file.path(p00_root, "mouse_design_frozen.tsv")
design <- read.delim(design_path, check.names = FALSE)
if (ncol(design) < 1) stop("P00 frozen design has no columns")
colnames(design)[[1]] <- "library_id"
design$include_in_main_inference <- toupper(as.character(design$include_in_main_inference)) == "TRUE"
design <- design[design$include_in_main_inference, , drop = FALSE]
sample_ids <- design$library_id
if (mode == "smoke") {
  sample_ids <- intersect(c("M19", "M8_9"), sample_ids)
  if (length(sample_ids) != 2) stop("Smoke libraries M19 and M8_9 were not both frozen in P00")
}

stage(sprintf("Reading %d frozen 10x libraries: %s", length(sample_ids), paste(sample_ids, collapse = ", ")))
matrices <- vector("list", length(sample_ids))
names(matrices) <- sample_ids
feature_reference <- NULL
feature_table <- NULL
raw_library_summary <- list()

for (sid in sample_ids) {
  data_dir <- file.path(raw_root, sid)
  required <- file.path(data_dir, c("matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz"))
  if (!all(file.exists(required))) stop(sprintf("Incomplete 10x triad for %s", sid))
  mat <- read_10x_gz(data_dir)
  if (is.null(feature_reference)) {
    feature_reference <- rownames(mat)
    feature_table <- attr(mat, "feature_table")
    feature_table$read10x_feature <- feature_reference
  } else if (!identical(rownames(mat), feature_reference)) {
    stop(sprintf("Feature order mismatch in %s", sid))
  }
  colnames(mat) <- paste(sid, colnames(mat), sep = "__")
  matrices[[sid]] <- mat
  raw_library_summary[[sid]] <- data.frame(
    sample_id = sid,
    raw_genes = nrow(mat),
    raw_cells = ncol(mat),
    raw_nonzero = length(mat@x),
    stringsAsFactors = FALSE
  )
  stage(sprintf("Loaded %s: %d genes x %d cells; nnz=%d", sid, nrow(mat), ncol(mat), length(mat@x)))
}

raw_summary <- do.call(rbind, raw_library_summary)
write_tsv(raw_summary, file.path(out_root, "raw_library_summary.tsv"))

stage("Combining sparse count matrices and applying the S01 gene-in-at-least-3-cells rule")
counts <- do.call(cbind, matrices)
rm(matrices)
in_cells <- Matrix::rowSums(counts > 0)
gene_keep <- in_cells >= 3
if (!any(gene_keep)) stop("No genes passed the >=3 cells rule")
counts <- counts[gene_keep, , drop = FALSE]

obj <- CreateSeuratObject(
  counts = counts,
  project = "ENPP1_mouse_P01",
  min.cells = 0,
  min.features = 0
)
rm(counts)
obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^mt-")

cell_names <- colnames(obj)
sample_id <- sub("__.*$", "", cell_names)
obj$sample_id <- sample_id

design_index <- match(sample_id, design$library_id)
if (any(is.na(design_index))) stop("Some cells do not map to the frozen P00 design")
for (field in setdiff(colnames(design), c("library_id", "include_in_main_inference"))) {
  obj[[field]] <- design[[field]][design_index]
}

md <- obj@meta.data
qc_low <- md$nFeature_RNA < 500
qc_high <- md$nFeature_RNA > 6000
qc_mito <- md$percent.mt > 20
qc_pass <- !(qc_low | qc_high | qc_mito)

reason <- rep("retained", nrow(md))
for (i in seq_len(nrow(md))) {
  flags <- character(0)
  if (qc_low[[i]]) flags <- c(flags, "nFeature_RNA<500")
  if (qc_high[[i]]) flags <- c(flags, "nFeature_RNA>6000")
  if (qc_mito[[i]]) flags <- c(flags, "percent.mt>20")
  if (length(flags) > 0) reason[[i]] <- paste(flags, collapse = ";")
}

ledger <- data.frame(
  cell_id = rownames(md),
  sample_id = sample_id,
  nCount_RNA = md$nCount_RNA,
  nFeature_RNA = md$nFeature_RNA,
  percent_mt = md$percent.mt,
  qc_pass = qc_pass,
  qc_reason = reason,
  stringsAsFactors = FALSE
)

selected_cells <- ledger$cell_id[ledger$qc_pass]
if (mode == "smoke") {
  selected_cells <- unlist(lapply(sample_ids, function(sid) {
    candidates <- ledger$cell_id[ledger$qc_pass & ledger$sample_id == sid]
    head(candidates, 1500)
  }), use.names = FALSE)
  ledger$analysis_selected <- ledger$cell_id %in% selected_cells
} else {
  ledger$analysis_selected <- ledger$qc_pass
}
write_tsv(ledger, file.path(out_root, "qc_cell_ledger.tsv.gz"))

qc_summary <- do.call(rbind, lapply(sample_ids, function(sid) {
  idx <- ledger$sample_id == sid
  data.frame(
    sample_id = sid,
    raw_cells = sum(idx),
    excluded_nFeature_below_500 = sum(idx & qc_low),
    excluded_nFeature_above_6000 = sum(idx & qc_high),
    excluded_percent_mt_above_20 = sum(idx & qc_mito),
    excluded_any_qc = sum(idx & !qc_pass),
    retained_qc = sum(idx & qc_pass),
    selected_for_run = sum(idx & ledger$analysis_selected),
    conservation_pass = sum(idx) == sum(idx & !qc_pass) + sum(idx & qc_pass),
    stringsAsFactors = FALSE
  )
}))
write_tsv(qc_summary, file.path(out_root, "qc_summary_by_sample.tsv"))
if (!all(qc_summary$conservation_pass)) stop("QC cell-count conservation failed")
if (length(selected_cells) < 100) stop("Too few cells passed S01 QC")

stage(sprintf("S01 QC retained %d/%d cells; analysis run uses %d cells", sum(qc_pass), length(qc_pass), length(selected_cells)))
obj <- subset(obj, cells = selected_cells)
obj$qc_pass <- TRUE
rm(ledger, md)
invisible(gc())

feature_kept <- feature_table[gene_keep, , drop = FALSE]
feature_kept$cells_detected_raw <- in_cells[gene_keep]
feature_kept$seurat_feature <- rownames(obj)
write_tsv(feature_kept, file.path(out_root, "feature_ledger.tsv.gz"))

stage("NormalizeData: LogNormalize, library size 10000")
obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000)
stage("FindVariableFeatures: top 200 using Seurat 3.1.5 default method")
obj <- FindVariableFeatures(obj, nfeatures = 200)
if (length(VariableFeatures(obj)) != 200) stop("Expected exactly 200 variable features")
stage("ScaleData: Seurat 3.1.5 default feature set (the 200 variable features)")
obj <- ScaleData(obj)
stage("RunPCA: 20 principal components")
obj <- RunPCA(obj, npcs = 20)
if (ncol(Embeddings(obj, "pca")) != 20) stop("Expected 20 PCA dimensions")
stage("FindNeighbors + FindClusters: PCs 1:20, resolution 0.06")
obj <- FindNeighbors(obj, dims = 1:20)
obj <- FindClusters(obj, resolution = 0.06, random.seed = 20230306)
stage("RunUMAP: PCs 1:20; coordinates only, no plot")
obj <- RunUMAP(obj, dims = 1:20, seed.use = 20230306)

obj$parent_cell_type <- "PENDING_MARKER_ANNOTATION"
obj$nested_state <- "PENDING_MARKER_ANNOTATION"
obj$p01_global_cluster <- as.character(Idents(obj))

checkpoint_path <- file.path(checkpoint_root, paste0("p01_clustered_", mode, ".rds"))
stage(sprintf("Saving clustered checkpoint: %s", checkpoint_path))
saveRDS(obj, checkpoint_path, compress = "gzip")

stage("FindAllMarkers: Seurat defaults with Wilcoxon rank-sum test")
markers <- FindAllMarkers(obj, test.use = "wilcox")
if (nrow(markers) == 0) stop("FindAllMarkers returned no significant cluster markers")
write_tsv(markers, file.path(out_root, "global_cluster_markers.tsv.gz"))

umap <- Embeddings(obj, "umap")
pca <- Embeddings(obj, "pca")
cell_metadata <- cbind(
  data.frame(cell_id = rownames(obj@meta.data), obj@meta.data, check.names = FALSE),
  data.frame(UMAP_1 = umap[, 1], UMAP_2 = umap[, 2], check.names = FALSE),
  data.frame(PC_1 = pca[, 1], PC_2 = pca[, 2], check.names = FALSE)
)
write_tsv(cell_metadata, file.path(out_root, "cell_metadata_clustered.tsv.gz"))

cluster_library <- as.data.frame.matrix(table(
  cluster = obj$p01_global_cluster,
  sample_id = obj$sample_id
))
cluster_library$p01_global_cluster <- rownames(cluster_library)
rownames(cluster_library) <- NULL
cluster_library <- cluster_library[, c("p01_global_cluster", setdiff(colnames(cluster_library), "p01_global_cluster"))]
write_tsv(cluster_library, file.path(out_root, "global_cluster_library_counts.tsv"))

parameter_table <- data.frame(
  parameter = c(
    "Seurat_version", "min_features", "max_features", "max_percent_mt",
    "min_cells_per_gene", "normalization", "scale_factor", "variable_features",
    "scaled_features", "pca_dimensions", "cluster_resolution", "marker_test",
    "batch_integration", "doublet_method", "random_seed"
  ),
  value = c(
    as.character(packageVersion("Seurat")), "500", "6000", "20", "3",
    "LogNormalize", "10000", "200", "Seurat_default_variable_features",
    "20", "0.06", "wilcox", "none", "none", "20230306"
  ),
  source = "S01 Methods p15",
  stringsAsFactors = FALSE
)
write_tsv(parameter_table, file.path(out_root, "p01_frozen_parameters.tsv"))

session_path <- file.path(out_root, "sessionInfo.txt")
capture.output(sessionInfo(), file = session_path)

stage(sprintf(
  "P01 stage A complete: %d cells, %d genes, %d clusters, %d marker rows",
  ncol(obj), nrow(obj), length(unique(obj$p01_global_cluster)), nrow(markers)
))
cat("P01_STAGE_A\tPASS\n")
