#!/usr/bin/env Rscript

.libPaths(R.home("library"))
suppressPackageStartupMessages(library(msigdbr))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) {
  stop("Usage: p06_freeze_hallmark_resource.R <output_dir>")
}
out_dir <- normalizePath(args[[1]], mustWork = FALSE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

fixed_sets <- c(
  "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
  "HALLMARK_ANGIOGENESIS",
  "HALLMARK_TGF_BETA_SIGNALING",
  "HALLMARK_INFLAMMATORY_RESPONSE",
  "HALLMARK_INTERFERON_ALPHA_RESPONSE",
  "HALLMARK_INTERFERON_GAMMA_RESPONSE",
  "HALLMARK_HYPOXIA"
)

hallmark <- msigdbr::msigdbr(species = "Mus musculus", category = "H")
hallmark <- hallmark[hallmark$gs_name %in% fixed_sets, c(
  "gs_name", "gene_symbol", "human_gene_symbol", "ortholog_sources",
  "num_ortholog_sources"
)]
hallmark <- unique(hallmark)
stopifnot(setequal(unique(hallmark$gs_name), fixed_sets))
hallmark <- hallmark[order(hallmark$gs_name, hallmark$gene_symbol), ]

write.table(
  hallmark,
  file.path(out_dir, "mouse_hallmark_fixed_7_term2gene.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

gmt_lines <- vapply(fixed_sets, function(set_name) {
  genes <- sort(unique(hallmark$gene_symbol[hallmark$gs_name == set_name]))
  paste(c(set_name, "MSigDB_v7.5.1_mouse_ortholog", genes), collapse = "\t")
}, character(1))
writeLines(gmt_lines, file.path(out_dir, "mouse_hallmark_fixed_7.gmt"))

registry <- data.frame(
  field = c(
    "msigdbr_version", "babelgene_version", "msigdb_version",
    "species", "collection", "set_count", "gene_set_rule"
  ),
  value = c(
    as.character(packageVersion("msigdbr")),
    as.character(packageVersion("babelgene")),
    "7.5.1", "Mus musculus", "H", length(fixed_sets),
    "Pre-frozen before P06 state/treatment inspection; Template-02 Hallmark method only"
  )
)
write.table(
  registry,
  file.path(out_dir, "resource_registry.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

counts <- as.data.frame(table(hallmark$gs_name), stringsAsFactors = FALSE)
names(counts) <- c("gene_set", "mouse_gene_count")
write.table(
  counts,
  file.path(out_dir, "gene_set_sizes.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
cat("P06_HALLMARK_RESOURCE_FREEZE=PASS\n")
