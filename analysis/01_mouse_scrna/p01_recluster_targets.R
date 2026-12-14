#!/usr/bin/env Rscript

# P01 stage B: apply treatment-blind global-family annotation and rerun the
# exact S01 Seurat chain inside the three pre-registered target compartments.

options(stringsAsFactors = FALSE)
set.seed(20230306)
suppressPackageStartupMessages(library(Seurat))

write_tsv <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  con <- if (grepl("\\.gz$", path)) gzfile(path, open = "wt") else file(path, open = "wt")
  on.exit(close(con), add = TRUE)
  write.table(x, con, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

stage <- function(text) {
  cat(sprintf("\n[%s] %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), text))
  flush.console()
}

root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
result <- file.path(
  root,
  "\u8ba1\u7b97\u5206\u6790\u7ed3\u679c_\u4e25\u683c\u6a21\u677f\u590d\u73b0\u7248",
  "P01_mouse_qc_annotation"
)
nested_root <- file.path(result, "nested_reclustering")
dir.create(nested_root, recursive = TRUE, showWarnings = FALSE)
log_con <- file(file.path(result, "p01_recluster_targets.log"), open = "wt")
sink(log_con, type = "output", split = TRUE)
sink(log_con, type = "message")
on.exit({
  sink(type = "message")
  sink(type = "output")
  close(log_con)
}, add = TRUE)

if (as.character(packageVersion("Seurat")) != "3.1.5") stop("Seurat version drift")
object_path <- file.path(result, "checkpoints", "p01_clustered_full.rds")
map_path <- file.path(result, "global_cluster_annotation.tsv")
if (!file.exists(object_path) || !file.exists(map_path)) stop("Missing full checkpoint or global annotation map")

stage("Loading full clustered checkpoint and frozen treatment-blind global map")
obj <- readRDS(object_path)
mapping <- read.delim(map_path, check.names = FALSE)
required <- c(
  "p01_global_cluster", "global_family", "direct_parent_cell_type",
  "recluster_group", "marker_evidence", "evidence_source", "confidence"
)
if (!all(required %in% colnames(mapping))) stop("Global annotation map is missing required columns")
if (anyDuplicated(mapping$p01_global_cluster)) stop("Global cluster map has duplicate cluster IDs")
observed <- sort(unique(as.character(obj$p01_global_cluster)))
declared <- sort(as.character(mapping$p01_global_cluster))
if (!identical(observed, declared)) stop("Global annotation map does not cover the exact observed cluster set")
if (!all(mapping$recluster_group %in% c("none", "CAF", "CD8_NK", "Myeloid_DC"))) {
  stop("Unexpected recluster_group")
}

idx <- match(as.character(obj$p01_global_cluster), as.character(mapping$p01_global_cluster))
obj$global_family <- mapping$global_family[idx]
obj$parent_cell_type <- mapping$direct_parent_cell_type[idx]
obj$nested_state <- paste0(obj$global_family, "__PENDING_NESTED_ANNOTATION")

write_tsv(mapping, file.path(result, "global_cluster_annotation_frozen.tsv"))
saveRDS(obj, file.path(result, "checkpoints", "p01_global_family_annotated.rds"), compress = "gzip")

all_assignments <- list()
run_summary <- list()
for (group_name in c("CAF", "CD8_NK", "Myeloid_DC")) {
  target_clusters <- as.character(mapping$p01_global_cluster[mapping$recluster_group == group_name])
  cells <- colnames(obj)[as.character(obj$p01_global_cluster) %in% target_clusters]
  if (length(cells) < 100) stop(sprintf("%s has fewer than 100 cells", group_name))
  stage(sprintf("%s: extracting %d cells from global clusters %s", group_name, length(cells), paste(target_clusters, collapse = ",")))
  sub <- subset(obj, cells = cells)
  sub@reductions <- list()
  sub@graphs <- list()
  sub@neighbors <- list()
  DefaultAssay(sub) <- "RNA"
  sub <- NormalizeData(sub, normalization.method = "LogNormalize", scale.factor = 10000)
  sub <- FindVariableFeatures(sub, nfeatures = 200)
  if (length(VariableFeatures(sub)) != 200) stop(sprintf("%s did not retain exactly 200 variable features", group_name))
  sub <- ScaleData(sub)
  sub <- RunPCA(sub, npcs = 20)
  sub <- FindNeighbors(sub, dims = 1:20)
  sub <- FindClusters(sub, resolution = 0.06, random.seed = 20230306)
  sub <- RunUMAP(sub, dims = 1:20, seed.use = 20230306)
  cluster_ids <- as.character(Idents(sub))
  nested_cluster <- paste0(group_name, "_C", cluster_ids)
  assignment <- data.frame(
    cell_id = colnames(sub),
    recluster_group = group_name,
    nested_cluster = nested_cluster,
    stringsAsFactors = FALSE
  )
  all_assignments[[group_name]] <- assignment
  sub$recluster_group <- group_name
  sub$nested_cluster <- nested_cluster

  n_clusters <- length(unique(cluster_ids))
  marker_path <- file.path(nested_root, paste0(group_name, "_markers.tsv.gz"))
  if (n_clusters > 1) {
    stage(sprintf("%s: FindAllMarkers across %d nested clusters", group_name, n_clusters))
    markers <- FindAllMarkers(sub, test.use = "wilcox")
    if (nrow(markers) == 0) stop(sprintf("%s returned no nested markers", group_name))
    write_tsv(markers, marker_path)
    marker_rows <- nrow(markers)
  } else {
    write_tsv(
      data.frame(note = "single_nested_cluster_no_within_group_contrast", stringsAsFactors = FALSE),
      marker_path
    )
    marker_rows <- 0
  }
  saveRDS(sub, file.path(nested_root, paste0(group_name, "_seurat.rds")), compress = "gzip")
  run_summary[[group_name]] <- data.frame(
    recluster_group = group_name,
    cells = ncol(sub),
    genes = nrow(sub),
    nested_clusters = n_clusters,
    marker_rows = marker_rows,
    global_clusters = paste(target_clusters, collapse = ";"),
    stringsAsFactors = FALSE
  )
  stage(sprintf("%s complete: %d nested clusters, %d marker rows", group_name, n_clusters, marker_rows))
}

assignments <- do.call(rbind, all_assignments)
write_tsv(assignments, file.path(nested_root, "cell_nested_clusters.tsv.gz"))
write_tsv(do.call(rbind, run_summary), file.path(nested_root, "nested_reclustering_summary.tsv"))
cat("P01_STAGE_B\tPASS\n")

