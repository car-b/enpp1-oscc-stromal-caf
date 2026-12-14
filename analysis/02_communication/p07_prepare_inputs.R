#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(SeuratObject); library(Matrix)})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 6L) stop(paste(
  "Usage: p07_prepare_inputs.R <p01.rds> <p06_caf_meta.tsv>",
  "<ortholog_core.tsv> <cpdb_hgnc.tsv> <outdir> <mode>"
))
p01 <- normalizePath(args[[1]], mustWork = TRUE)
p06_meta_path <- normalizePath(args[[2]], mustWork = TRUE)
orth_path <- normalizePath(args[[3]], mustWork = TRUE)
cpdb_gene_path <- normalizePath(args[[4]], mustWork = TRUE)
outdir <- args[[5]]
mode <- args[[6]]
if (!mode %in% c("smoke", "formal")) stop("mode must be smoke or formal")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

obj <- readRDS(p01)
counts <- GetAssayData(obj, assay = "RNA", slot = "counts")
meta <- obj@meta.data
meta$cell_id <- rownames(meta)
needed <- c("sample_id", "treatment_label", "parent_cell_type")
if (!all(needed %in% names(meta))) stop("P01 metadata contract changed")
if (any(counts@x < 0) || any(abs(counts@x - round(counts@x)) > 1e-8)) stop("Counts are not nonnegative integer UMI")

p06 <- read.delim(p06_meta_path, check.names = FALSE, stringsAsFactors = FALSE)
if (!all(c("cell_id", "caf_state") %in% names(p06))) stop("P06 CAF-state contract changed")
s03 <- unique(p06$cell_id[p06$caf_state == "CAF_S03"])
if (!length(s03)) stop("CAF_S03 absent from P06")

receivers <- c("CD8_T", "Dendritic", "Macrophage_myeloid", "Neutrophil_myeloid",
               "Osteoclast_like_myeloid", "NK")
if (!all(receivers %in% unique(meta$parent_cell_type))) stop("One or more frozen receivers absent")
caf_all <- meta$cell_id[meta$parent_cell_type == "CAF_fibroblast"]
s03 <- intersect(s03, caf_all)
if (!length(s03)) stop("P06 CAF_S03 does not overlap P01 CAF cells")

orth <- read.delim(orth_path, check.names = FALSE, stringsAsFactors = FALSE)
if (anyDuplicated(orth$mouse_symbol) || anyDuplicated(orth$human_hgnc)) stop("Ortholog core is not bidirectionally unique")
orth <- orth[orth$mouse_symbol %in% rownames(counts), , drop = FALSE]
cpdb_genes <- read.delim(cpdb_gene_path, stringsAsFactors = FALSE)$hgnc_symbol
map <- setNames(orth$human_hgnc, orth$mouse_symbol)

receiver_cells <- meta$cell_id[meta$parent_cell_type %in% receivers]
contexts <- list(CAF_all = caf_all, CAF_S03 = s03)
if (mode == "smoke") {
  set.seed(13)
  contexts <- lapply(contexts, function(x) if (length(x) > 60L) sample(x, 60L) else x)
  receiver_cells <- unlist(lapply(receivers, function(r) {
    x <- meta$cell_id[meta$parent_cell_type == r]
    if (length(x) > 80L) sample(x, 80L) else x
  }), use.names = FALSE)
}

coverage <- list(); frac_out <- list(); cov_i <- 0L; frac_i <- 0L
for (context in names(contexts)) {
  sender_cells <- contexts[[context]]
  selected <- unique(c(sender_cells, receiver_cells))
  selected <- selected[selected %in% colnames(counts)]
  cell_type <- meta[selected, "parent_cell_type"]
  cell_type[selected %in% sender_cells] <- context
  if (any(cell_type == "CAF_fibroblast")) stop("Unlabelled CAF cells leaked into receiver side")
  cpdb_dir <- file.path(outdir, "cpdb", context)
  dir.create(cpdb_dir, recursive = TRUE, showWarnings = FALSE)
  cp_meta <- data.frame(Cell = selected, cell_type = unname(cell_type), stringsAsFactors = FALSE)
  write.table(cp_meta, file.path(cpdb_dir, "meta.tsv"), sep = "\t",
              row.names = FALSE, quote = FALSE)

  keep_mouse_cpdb <- orth$mouse_symbol[orth$human_hgnc %in% cpdb_genes]
  mat <- counts[keep_mouse_cpdb, selected, drop = FALSE]
  rownames(mat) <- unname(map[rownames(mat)])
  if (anyDuplicated(rownames(mat))) stop("Duplicate human rows in CPDB counts")
  dense <- as.matrix(mat)
  storage.mode(dense) <- "integer"
  write.table(dense, file.path(cpdb_dir, "counts.tsv"), sep = "\t",
              row.names = TRUE, col.names = NA, quote = FALSE)
  rm(mat, dense); invisible(gc())

  groups <- unique(cp_meta$cell_type)
  for (g in groups) {
    cells_g <- cp_meta$Cell[cp_meta$cell_type == g]
    pct <- Matrix::rowMeans(counts[orth$mouse_symbol, cells_g, drop = FALSE] > 0)
    frac_i <- frac_i + 1L
    frac_out[[frac_i]] <- data.frame(
      context = context, cell_type = g, mouse_symbol = names(pct),
      human_hgnc = unname(map[names(pct)]), n_cells = length(cells_g),
      pct_expressed = as.numeric(pct), stringsAsFactors = FALSE
    )
    tab <- as.data.frame(table(meta[cells_g, "sample_id"], meta[cells_g, "treatment_label"]),
                         stringsAsFactors = FALSE)
    tab <- tab[tab$Freq > 0L, , drop = FALSE]
    names(tab) <- c("sample_id", "treatment_label", "n_cells")
    tab$context <- context; tab$cell_type <- g
    cov_i <- cov_i + 1L; coverage[[cov_i]] <- tab[c("context", "cell_type", "sample_id", "treatment_label", "n_cells")]
  }
}

frac <- do.call(rbind, frac_out)
gz <- gzfile(file.path(outdir, "nichenet_expression_fractions.tsv.gz"), "wt", compression = 6)
write.table(frac, gz, sep = "\t", row.names = FALSE, quote = FALSE); close(gz)
saveRDS(frac, file.path(outdir, "nichenet_expression_fractions.rds"), compress = "xz")
coverage <- do.call(rbind, coverage)
write.table(coverage, file.path(outdir, "cell_coverage_by_context_sample.tsv"), sep = "\t",
            row.names = FALSE, quote = FALSE)
context_summary <- aggregate(n_cells ~ context + cell_type, coverage, sum)
write.table(context_summary, file.path(outdir, "cell_coverage_summary.tsv"), sep = "\t",
            row.names = FALSE, quote = FALSE)

params <- data.frame(
  parameter = c("mode", "sender_contexts", "receivers", "ortholog_rule", "cpdb_counts",
                "expression_fraction_cutoff", "CAF_S03_full_cells"),
  value = c(mode, "CAF_all;CAF_S03", paste(receivers, collapse = ";"),
            "Ensembl ortholog_one2one plus bidirectional symbol uniqueness",
            "raw non-log nonnegative integer UMI", "strictly greater than 0.10", length(s03))
)
write.table(params, file.path(outdir, "p07_frozen_input_parameters.tsv"), sep = "\t",
            row.names = FALSE, quote = FALSE)
writeLines(c("component: P07_prepare_inputs", "status: PASS", paste0("mode: ", mode),
             paste0("ortholog_core_genes: ", nrow(orth)),
             paste0("CAF_all_cells: ", length(caf_all)), paste0("CAF_S03_cells: ", length(s03)),
             paste0("receiver_cells: ", length(unique(meta$cell_id[meta$parent_cell_type %in% receivers])))),
           file.path(outdir, "prepare_status.yaml"))
message("P07 input preparation PASS")
