#!/usr/bin/env Rscript

# Treatment-blind numerical evidence used only to assign the S01 clusters.

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(Matrix))

root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
result <- file.path(
  root,
  "\u8ba1\u7b97\u5206\u6790\u7ed3\u679c_\u4e25\u683c\u6a21\u677f\u590d\u73b0\u7248",
  "P01_mouse_qc_annotation"
)
obj <- readRDS(file.path(result, "checkpoints", "p01_clustered_full.rds"))
data <- GetAssayData(obj, assay = "RNA", slot = "data")
cluster <- as.character(obj$p01_global_cluster)

catalog <- list(
  Epithelial_malignant = c("Epcam", "Krt8", "Krt18", "Krt19", "Krt14", "Krt5", "Krt17", "Krt6a", "Krt16", "Krt4"),
  CAF_fibroblast = c("Col1a1", "Col1a2", "Col3a1", "Dcn", "Lum", "Pdgfra", "Postn"),
  Endothelial = c("Pecam1", "Cdh5", "Kdr", "Emcn", "Klf2", "Esam", "Eng"),
  Myeloid = c("Lyz2", "Tyrobp", "Fcer1g", "Lst1", "Adgre1", "Cd68"),
  Dendritic = c("Itgax", "H2-Ab1", "Cd74", "Flt3", "Clec10a"),
  T_cell = c("Cd3d", "Cd3e", "Trac", "Cd4", "Cd8a", "Cd8b1", "Il7r"),
  NK = c("Nkg7", "Ncr1", "Klrb1c", "Prf1", "Gzmb"),
  B_cell = c("Ms4a1", "Cd79a", "Cd79b", "Cd37", "Cd74"),
  Plasma = c("Jchain", "Mzb1", "Sdc1", "Xbp1", "Igha"),
  Erythroid = c("Hbb-bs", "Hbb-bt", "Hba-a1", "Hba-a2", "Gypa", "Alas2"),
  Cycling = c("Mki67", "Top2a", "Tpx2", "Cdk1", "Ube2c"),
  Mechanism_anchor = c("Enpp1")
)

rows <- list()
position <- 0L
for (lineage in names(catalog)) {
  for (gene in catalog[[lineage]]) {
    if (!gene %in% rownames(data)) next
    for (cid in sort(unique(cluster))) {
      cells <- which(cluster == cid)
      values <- data[gene, cells]
      position <- position + 1L
      rows[[position]] <- data.frame(
        p01_global_cluster = cid,
        lineage = lineage,
        gene = gene,
        average_log_normalized_expression = mean(values),
        detection_fraction = mean(values > 0),
        cluster_cells = length(cells),
        stringsAsFactors = FALSE
      )
    }
  }
}
evidence <- do.call(rbind, rows)
write.table(
  evidence,
  file.path(result, "global_cluster_canonical_marker_evidence.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
)
cat(sprintf("CANONICAL_MARKER_EVIDENCE\tPASS\t%d rows\n", nrow(evidence)))

