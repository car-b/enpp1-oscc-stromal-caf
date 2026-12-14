#!/usr/bin/env Rscript

# Verify that Seurat 3.1.5's automatically selected limma Wilcoxon backend
# preserves the marker result on the real-data smoke object.

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(limma))

write_tsv <- function(x, path) {
  write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
smoke <- file.path(
  root,
  "\u8ba1\u7b97\u5206\u6790\u7ed3\u679c_\u4e25\u683c\u6a21\u677f\u590d\u73b0\u7248",
  "P01_mouse_qc_annotation", "_smoke"
)
obj <- readRDS(file.path(smoke, "checkpoints", "p01_clustered_smoke.rds"))
base_con <- gzfile(file.path(smoke, "global_cluster_markers.tsv.gz"), open = "rt")
base <- read.delim(base_con, check.names = FALSE)
close(base_con)

started <- Sys.time()
accelerated <- FindAllMarkers(obj, test.use = "wilcox")
elapsed <- as.numeric(difftime(Sys.time(), started, units = "secs"))

key <- c("cluster", "gene")
base$key <- paste(base$cluster, base$gene, sep = "::")
accelerated$key <- paste(accelerated$cluster, accelerated$gene, sep = "::")
common <- intersect(base$key, accelerated$key)
base_i <- base[match(common, base$key), , drop = FALSE]
fast_i <- accelerated[match(common, accelerated$key), , drop = FALSE]

summary <- data.frame(
  check = c(
    "Seurat_version", "limma_version", "base_rows", "accelerated_rows",
    "common_rows", "identical_marker_keys", "max_abs_avg_logFC_difference",
    "max_abs_pct1_difference", "max_abs_pct2_difference", "elapsed_seconds"
  ),
  value = c(
    as.character(packageVersion("Seurat")), as.character(packageVersion("limma")),
    nrow(base), nrow(accelerated), length(common),
    identical(sort(base$key), sort(accelerated$key)),
    max(abs(base_i$avg_logFC - fast_i$avg_logFC)),
    max(abs(base_i$pct.1 - fast_i$pct.1)),
    max(abs(base_i$pct.2 - fast_i$pct.2)),
    elapsed
  ),
  stringsAsFactors = FALSE
)
write_tsv(summary, file.path(smoke, "wilcox_backend_validation.tsv"))

out_con <- gzfile(file.path(smoke, "global_cluster_markers_limma_backend.tsv.gz"), open = "wt")
write.table(accelerated[, setdiff(colnames(accelerated), "key"), drop = FALSE], out_con,
            sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
close(out_con)

if (!identical(sort(base$key), sort(accelerated$key))) {
  stop("Marker key set changed under the limma backend")
}
if (max(abs(base_i$avg_logFC - fast_i$avg_logFC)) > 1e-12 ||
    max(abs(base_i$pct.1 - fast_i$pct.1)) > 1e-12 ||
    max(abs(base_i$pct.2 - fast_i$pct.2)) > 1e-12) {
  stop("Marker effect statistics changed under the limma backend")
}
cat(sprintf("WILCOX_BACKEND_VALIDATION\tPASS\t%.3f seconds\n", elapsed))

