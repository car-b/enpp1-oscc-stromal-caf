#!/usr/bin/env Rscript

# Treatment-blind canonical-marker evidence for the three pre-registered
# nested runs.  This is annotation evidence, not an additional inference.

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(Matrix))

root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
nested_root <- file.path(
  root,
  "\u8ba1\u7b97\u5206\u6790\u7ed3\u679c_\u4e25\u683c\u6a21\u677f\u590d\u73b0\u7248",
  "P01_mouse_qc_annotation", "nested_reclustering"
)

catalog <- list(
  Epithelial_malignant = c("Epcam", "Krt8", "Krt18", "Krt19"),
  CAF_fibroblast = c("Col1a1", "Col1a2", "Col3a1", "Dcn", "Lum", "Pdgfra", "Postn"),
  Endothelial = c("Pecam1", "Cdh5", "Kdr", "Emcn", "Egfl7", "Esam"),
  Lymphatic_endothelial = c("Ccl21a", "Lyve1", "Prox1", "Flt4", "Pdpn"),
  Perivascular = c("Rgs5", "Pdgfrb", "Acta2", "Tagln", "Myh11", "Notch3"),
  Myeloid = c("Lyz2", "Tyrobp", "Fcer1g", "Lst1", "Cd68"),
  Macrophage = c("C1qa", "C1qb", "C1qc", "Adgre1", "Mrc1", "Pf4"),
  Dendritic = c("Itgax", "H2-Ab1", "Cd74", "Flt3", "Cd209a", "Clec10a", "Fscn1"),
  Neutrophil = c("S100a8", "S100a9", "Csf3r", "Retnlg"),
  Osteoclast_like = c("Ctsk", "Acp5", "Mmp9", "Dcstamp", "Nfatc1"),
  T_cell = c("Cd3d", "Cd3e", "Trac"),
  CD4_T = c("Cd4", "Il7r", "Icos"),
  CD8_T = c("Cd8a", "Cd8b1", "Ccl5"),
  NK = c("Nkg7", "Ncr1", "Klrb1c", "Prf1", "Xcl1"),
  B_cell = c("Cd79a", "Cd79b", "Ms4a1"),
  Plasma = c("Jchain", "Mzb1"),
  Mast = c("Cma1", "Tpsb2", "Cpa3", "Kit", "Ms4a2"),
  Cycling = c("Mki67", "Top2a", "Tpx2", "Ube2c"),
  Mechanism_anchor = c("Enpp1")
)

rows <- list()
position <- 0L
for (group_name in c("CAF", "CD8_NK", "Myeloid_DC")) {
  obj <- readRDS(file.path(nested_root, paste0(group_name, "_seurat.rds")))
  data <- GetAssayData(obj, assay = "RNA", slot = "data")
  cluster <- as.character(obj$nested_cluster)
  for (lineage in names(catalog)) {
    for (gene in catalog[[lineage]]) {
      if (!gene %in% rownames(data)) next
      for (cid in sort(unique(cluster))) {
        cells <- which(cluster == cid)
        values <- data[gene, cells]
        position <- position + 1L
        rows[[position]] <- data.frame(
          recluster_group = group_name,
          nested_cluster = cid,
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
  rm(obj, data)
  invisible(gc())
}

evidence <- do.call(rbind, rows)
write.table(
  evidence,
  file.path(nested_root, "nested_canonical_marker_evidence.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
)
cat(sprintf("NESTED_CANONICAL_MARKER_EVIDENCE\tPASS\t%d rows\n", nrow(evidence)))

