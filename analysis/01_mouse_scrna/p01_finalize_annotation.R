#!/usr/bin/env Rscript

# P01 stage C: write the frozen, mutually exclusive hierarchical annotations
# back to the full S01 object and emit numerical evidence/coverage tables.

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages(library(Seurat))

write_tsv <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  con <- if (grepl("\\.gz$", path)) gzfile(path, open = "wt") else file(path, open = "wt")
  on.exit(close(con), add = TRUE)
  write.table(x, con, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

coverage_table <- function(sample_id, label, sample_levels, label_levels, label_name) {
  observed <- as.data.frame(table(sample_id = sample_id, label = label), stringsAsFactors = FALSE)
  colnames(observed) <- c("sample_id", label_name, "cells")
  grid <- expand.grid(
    sample_id = sample_levels,
    label_value = label_levels,
    stringsAsFactors = FALSE
  )
  colnames(grid)[[2]] <- label_name
  out <- merge(grid, observed, by = c("sample_id", label_name), all.x = TRUE, sort = FALSE)
  out$cells[is.na(out$cells)] <- 0L
  out$present <- out$cells > 0
  out[order(match(out[[label_name]], label_levels), match(out$sample_id, sample_levels)), , drop = FALSE]
}

root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
result <- file.path(
  root,
  "\u8ba1\u7b97\u5206\u6790\u7ed3\u679c_\u4e25\u683c\u6a21\u677f\u590d\u73b0\u7248",
  "P01_mouse_qc_annotation"
)
nested_root <- file.path(result, "nested_reclustering")
obj <- readRDS(file.path(result, "checkpoints", "p01_global_family_annotated.rds"))
global_map <- read.delim(file.path(result, "global_cluster_annotation_frozen.tsv"), check.names = FALSE)
nested_map <- read.delim(file.path(result, "nested_cluster_annotation.tsv"), check.names = FALSE)
assignment_con <- gzfile(file.path(nested_root, "cell_nested_clusters.tsv.gz"), open = "rt")
assignments <- read.delim(assignment_con, check.names = FALSE)
close(assignment_con)

if (anyDuplicated(nested_map$nested_cluster)) stop("Nested map has duplicate cluster IDs")
if (!identical(sort(unique(assignments$nested_cluster)), sort(nested_map$nested_cluster))) {
  stop("Nested annotation map does not cover the exact nested cluster set")
}

obj$annotation_origin <- NA_character_
direct <- obj$parent_cell_type != "PENDING_NESTED_ANNOTATION"
obj$nested_state[direct] <- paste0(obj$parent_cell_type[direct], "_G", obj$p01_global_cluster[direct])
obj$annotation_origin[direct] <- "global_cluster"

assignment_idx <- match(colnames(obj), assignments$cell_id)
target <- !is.na(assignment_idx)
if (sum(target) != nrow(assignments)) stop("Nested assignment cells are not one-to-one with the full object")
map_idx <- match(assignments$nested_cluster[assignment_idx[target]], nested_map$nested_cluster)
if (any(is.na(map_idx))) stop("Some target cells lack a frozen nested annotation")
obj$parent_cell_type[target] <- nested_map$parent_cell_type[map_idx]
obj$nested_state[target] <- nested_map$nested_state[map_idx]
obj$annotation_origin[target] <- paste0("nested_", assignments$recluster_group[assignment_idx[target]])

if (any(is.na(obj$parent_cell_type)) || any(is.na(obj$nested_state)) || any(is.na(obj$annotation_origin))) {
  stop("Final annotation contains missing labels")
}
if (any(obj$parent_cell_type == "PENDING_NESTED_ANNOTATION") ||
    any(grepl("PENDING", obj$nested_state))) {
  stop("Pending labels remain after finalization")
}

Idents(obj) <- obj$parent_cell_type
umap <- Embeddings(obj, "umap")
pca <- Embeddings(obj, "pca")
cell_metadata <- cbind(
  data.frame(cell_id = rownames(obj@meta.data), obj@meta.data, check.names = FALSE),
  data.frame(UMAP_1 = umap[, 1], UMAP_2 = umap[, 2], check.names = FALSE),
  data.frame(PC_1 = pca[, 1], PC_2 = pca[, 2], check.names = FALSE)
)
write_tsv(cell_metadata, file.path(result, "cell_metadata.tsv.gz"))

parent_counts <- as.data.frame(table(parent_cell_type = obj$parent_cell_type), stringsAsFactors = FALSE)
colnames(parent_counts)[[2]] <- "cells"
nested_counts <- as.data.frame(table(nested_state = obj$nested_state), stringsAsFactors = FALSE)
colnames(nested_counts)[[2]] <- "cells"
write_tsv(parent_counts, file.path(result, "parent_cell_type_counts.tsv"))
write_tsv(nested_counts, file.path(result, "nested_state_counts.tsv"))

sample_levels <- unique(as.character(obj$sample_id))
parent_levels <- sort(unique(as.character(obj$parent_cell_type)))
nested_levels <- sort(unique(as.character(obj$nested_state)))
write_tsv(
  coverage_table(obj$sample_id, obj$parent_cell_type, sample_levels, parent_levels, "parent_cell_type"),
  file.path(result, "parent_cell_type_library_coverage.tsv")
)
write_tsv(
  coverage_table(obj$sample_id, obj$nested_state, sample_levels, nested_levels, "nested_state"),
  file.path(result, "nested_state_library_coverage.tsv")
)

hierarchy <- as.data.frame(table(
  parent_cell_type = obj$parent_cell_type,
  nested_state = obj$nested_state
), stringsAsFactors = FALSE)
hierarchy <- hierarchy[hierarchy$Freq > 0, , drop = FALSE]
colnames(hierarchy)[[3]] <- "cells"
write_tsv(hierarchy, file.path(result, "parent_nested_hierarchy.tsv"))

direct_evidence <- global_map[global_map$recluster_group == "none", c(
  "p01_global_cluster", "direct_parent_cell_type", "marker_evidence",
  "evidence_source", "confidence", "note"
), drop = FALSE]
colnames(direct_evidence)[1:2] <- c("annotation_unit", "parent_cell_type")
direct_evidence$annotation_unit <- paste0("global_cluster_", direct_evidence$annotation_unit)
direct_evidence$nested_state <- paste0(
  direct_evidence$parent_cell_type,
  "_G",
  sub("global_cluster_", "", direct_evidence$annotation_unit)
)
direct_evidence$annotation_origin <- "global_cluster"

nested_evidence <- nested_map[, c(
  "nested_cluster", "parent_cell_type", "marker_evidence", "evidence_source",
  "confidence", "note", "nested_state", "recluster_group"
), drop = FALSE]
colnames(nested_evidence)[[1]] <- "annotation_unit"
nested_evidence$annotation_origin <- paste0("nested_", nested_evidence$recluster_group)
nested_evidence$recluster_group <- NULL

annotation_evidence <- rbind(
  direct_evidence[, c("annotation_unit", "parent_cell_type", "nested_state", "marker_evidence", "evidence_source", "confidence", "note", "annotation_origin")],
  nested_evidence[, c("annotation_unit", "parent_cell_type", "nested_state", "marker_evidence", "evidence_source", "confidence", "note", "annotation_origin")]
)
if (any(!nzchar(annotation_evidence$marker_evidence))) stop("An annotation label lacks marker evidence")
write_tsv(annotation_evidence, file.path(result, "annotation_evidence.tsv"))

saveRDS(obj, file.path(result, "p01_mouse_seurat_annotated.rds"), compress = "gzip")
capture.output(sessionInfo(), file = file.path(result, "sessionInfo_finalization.txt"))
cat(sprintf(
  "P01_STAGE_C\tPASS\t%d cells\t%d parent labels\t%d nested states\n",
  ncol(obj), length(parent_levels), length(nested_levels)
))

