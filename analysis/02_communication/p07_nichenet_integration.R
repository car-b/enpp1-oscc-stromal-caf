#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(nichenetr); library(data.table)})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 8L) stop(paste(
  "Usage: p07_nichenet_integration.R <cpdb_dir> <fractions.rds> <p03_root>",
  "<ortholog.tsv> <lr_network.rds> <ligand_target_matrix.rds> <outdir> <mode>"
))
cpdb_dir <- args[[1]]; fractions_path <- args[[2]]; p03_root <- args[[3]]
orth_path <- args[[4]]; lr_path <- args[[5]]; ltm_path <- args[[6]]
outdir <- args[[7]]; mode <- args[[8]]
if (!mode %in% c("smoke", "formal")) stop("mode must be smoke or formal")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

contexts <- c("CAF_all", "CAF_S03")
receivers <- c("CD8_T", "Dendritic", "Macrophage_myeloid", "Neutrophil_myeloid",
               "Osteoclast_like_myeloid", "NK")
contrasts <- c("C1", "C2", "C3", "C4", "C5", "INT")
fractions <- readRDS(fractions_path)
orth <- fread(orth_path, data.table = FALSE)
map <- setNames(orth$human_hgnc, orth$mouse_symbol)
lr_network <- readRDS(lr_path)
ligand_target_matrix <- readRDS(ltm_path)
if (!all(c("from", "to") %in% names(lr_network))) stop("NicheNet LR network contract changed")
if (is.null(rownames(ligand_target_matrix)) || is.null(colnames(ligand_target_matrix))) stop("Ligand-target matrix lacks dimnames")

parse_cpdb <- function(context) {
  pv <- fread(file.path(cpdb_dir, context, "pvalues.tsv"), data.table = FALSE, check.names = FALSE)
  mn <- fread(file.path(cpdb_dir, context, "means.tsv"), data.table = FALSE, check.names = FALSE)
  key <- "id_cp_interaction"
  meta_cols <- c("id_cp_interaction", "interacting_pair", "partner_a", "partner_b", "gene_a", "gene_b",
                 "secreted", "receptor_a", "receptor_b", "annotation_strategy", "is_integrin")
  out <- list(); excluded <- list(); oi <- 0L; ei <- 0L
  for (receiver in receivers) {
    forward <- paste(context, receiver, sep = "|")
    reverse <- paste(receiver, context, sep = "|")
    for (direction in c("forward", "reverse")) {
      col <- if (direction == "forward") forward else reverse
      if (!col %in% names(pv)) next
      z <- pv[meta_cols]
      z$cpdb_p_value <- as.numeric(pv[[col]])
      m_idx <- match(z[[key]], mn[[key]])
      z$cpdb_mean <- as.numeric(mn[[col]][m_idx])
      z$receiver <- receiver; z$context <- context; z$direction <- direction
      ra <- as.logical(z$receptor_a); rb <- as.logical(z$receptor_b)
      if (direction == "forward") {
        valid <- !is.na(ra) & !is.na(rb) & !ra & rb &
          !is.na(z$gene_a) & !is.na(z$gene_b) & nzchar(z$gene_a) & nzchar(z$gene_b)
        z$ligand <- z$gene_a; z$receptor <- z$gene_b
      } else {
        valid <- !is.na(ra) & !is.na(rb) & !rb & ra &
          !is.na(z$gene_a) & !is.na(z$gene_b) & nzchar(z$gene_a) & nzchar(z$gene_b)
        z$ligand <- z$gene_b; z$receptor <- z$gene_a
      }
      sig <- !is.na(z$cpdb_p_value) & z$cpdb_p_value < 0.05
      excluded_idx <- !(valid & sig)
      ex <- z[excluded_idx, , drop = FALSE]
      ex$exclusion_reason <- ifelse(!valid[excluded_idx],
                                    "not_simple_sender_ligand_receiver_receptor",
                                    "cpdb_p_not_below_0.05")
      ei <- ei + 1L
      excluded[[ei]] <- ex
      if (any(valid & sig)) {oi <- oi + 1L; out[[oi]] <- z[valid & sig, ]}
    }
  }
  list(valid = if (length(out)) do.call(rbind, out) else data.frame(),
       excluded = if (length(excluded)) do.call(rbind, excluded) else data.frame())
}

cpdb_all <- list(); excluded_all <- list()
for (context in contexts) {
  x <- parse_cpdb(context)
  cpdb_all[[context]] <- x$valid; excluded_all[[context]] <- x$excluded
}
cpdb_edges <- if (any(lengths(cpdb_all))) unique(do.call(rbind, cpdb_all)) else data.frame()
cpdb_excluded <- do.call(rbind, excluded_all)
fwrite(cpdb_excluded, file.path(outdir, "cpdb_oriented_edges_excluded.tsv.gz"), sep = "\t")

# Require exact CPDB ligand-receptor support in the template NicheNet LR network.
lr_key <- unique(lr_network[c("from", "to")])
if (nrow(cpdb_edges)) {
  cpdb_edges <- merge(cpdb_edges, lr_key, by.x = c("ligand", "receptor"), by.y = c("from", "to"))
}
if (!nrow(cpdb_edges)) cpdb_edges <- data.frame(
  ligand = character(), receptor = character(), context = character(), receiver = character(),
  cpdb_p_value = numeric(), cpdb_mean = numeric(), stringsAsFactors = FALSE
)
fwrite(cpdb_edges, file.path(outdir, "cpdb_nichenet_lr_intersection.tsv.gz"), sep = "\t")

activities_out <- list(); links_out <- list(); evidence_out <- list(); target_registry <- list()
vis_matrices <- list(); summary_out <- list()
ai <- li <- ei <- ti <- si <- 0L
for (context in contexts) for (receiver in receivers) {
  sender_frac <- fractions[fractions$context == context & fractions$cell_type == context, ]
  recv_frac <- fractions[fractions$context == context & fractions$cell_type == receiver, ]
  sender_expr <- sender_frac$human_hgnc[sender_frac$pct_expressed > 0.10]
  recv_expr <- recv_frac$human_hgnc[recv_frac$pct_expressed > 0.10]
  lr_ctx <- cpdb_edges[cpdb_edges$context == context & cpdb_edges$receiver == receiver, , drop = FALSE]
  if (nrow(lr_ctx)) {
    lr_ctx <- lr_ctx[lr_ctx$ligand %in% sender_expr & lr_ctx$receptor %in% recv_expr, , drop = FALSE]
  }
  p03_file <- file.path(p03_root, "models", receiver, "contrast_results.tsv.gz")
  p03 <- fread(p03_file, data.table = FALSE)
  for (contrast in contrasts) {
    de <- p03[p03$contrast == contrast & !is.na(p03$log_fc) & p03$log_fc > 0, , drop = FALSE]
    de <- de[order(-de$log_fc, de$p_value, de$feature_symbol), , drop = FALSE]
    de <- de[!duplicated(de$feature_symbol), , drop = FALSE]
    de$source_rank <- seq_len(nrow(de))
    top20 <- head(de, 20L)
    top20$human_hgnc <- unname(map[top20$feature_symbol])
    top20$mapped_one_to_one <- !is.na(top20$human_hgnc) & nzchar(top20$human_hgnc)
    top20$receiver_expressed_gt_0.10 <- top20$human_hgnc %in% recv_expr
    top20$in_ligand_target_matrix <- top20$human_hgnc %in% rownames(ligand_target_matrix)
    top20$context <- context; top20$receiver <- receiver
    ti <- ti + 1L; target_registry[[ti]] <- top20
    geneset <- unique(top20$human_hgnc[top20$mapped_one_to_one &
                                       top20$receiver_expressed_gt_0.10 &
                                       top20$in_ligand_target_matrix])
    background <- intersect(recv_expr, rownames(ligand_target_matrix))
    potential <- if (nrow(lr_ctx)) unique(lr_ctx$ligand) else character()
    potential <- intersect(potential, colnames(ligand_target_matrix))
    status <- "PASS"
    reason <- "computed"
    if (length(geneset) < 2L || length(setdiff(background, geneset)) < 2L || !length(potential)) {
      status <- "EMPTY_VALID"; reason <- paste0("geneset=", length(geneset), ";background=", length(background),
                                                ";potential_ligands=", length(potential))
    } else {
      acts <- predict_ligand_activities(
        geneset = geneset, background_expressed_genes = background,
        ligand_target_matrix = ligand_target_matrix, potential_ligands = potential
      )
      acts <- acts[order(-acts$pearson, -acts$aupr, acts$test_ligand), , drop = FALSE]
      acts <- head(acts, 30L)
      acts$ligand_rank <- seq_len(nrow(acts)); acts$context <- context
      acts$receiver <- receiver; acts$contrast <- contrast
      ai <- ai + 1L; activities_out[[ai]] <- acts
      link_list <- lapply(acts$test_ligand, function(lig) get_weighted_ligand_target_links(
        ligand = lig, geneset = geneset, ligand_target_matrix = ligand_target_matrix, n = 200L
      ))
      links <- do.call(rbind, link_list)
      links <- links[!is.na(links$target), , drop = FALSE]
      if (nrow(links)) {
        links$context <- context; links$receiver <- receiver; links$contrast <- contrast
        li <- li + 1L; links_out[[li]] <- links
        vis_key <- paste(context, receiver, contrast, sep = "__")
        vis_matrices[[vis_key]] <- prepare_ligand_target_visualization(
          ligand_target_df = links[c("ligand", "target", "weight")],
          ligand_target_matrix = ligand_target_matrix, cutoff = 0.33
        )
        evidence <- merge(links, acts, by.x = "ligand", by.y = "test_ligand")
        evidence <- merge(evidence, lr_ctx, by = "ligand")
        de_map <- top20
        evidence <- merge(evidence, de_map,
                          by.x = "target", by.y = "human_hgnc", suffixes = c("", "_p03"))
        sf <- sender_frac[c("human_hgnc", "pct_expressed")]
        names(sf)[2] <- "sender_ligand_pct_expressed"
        rf <- recv_frac[c("human_hgnc", "pct_expressed")]
        names(rf) <- c("receptor", "receiver_receptor_pct_expressed")
        evidence <- merge(evidence, sf, by.x = "ligand", by.y = "human_hgnc")
        evidence <- merge(evidence, rf, by = "receptor")
        evidence$three_layer_complete <- TRUE
        ei <- ei + 1L; evidence_out[[ei]] <- evidence
      } else {status <- "EMPTY_VALID"; reason <- "no_top200_links_overlap_top20_geneset"}
    }
    si <- si + 1L
    summary_out[[si]] <- data.frame(
      context = context, receiver = receiver, contrast = contrast,
      top20_source_genes = nrow(top20), mapped_expressed_targets = length(geneset),
      background_genes = length(background), cpdb_nichenet_expressed_lr_edges = nrow(lr_ctx),
      potential_ligands = length(potential), status = status, reason = reason,
      stringsAsFactors = FALSE
    )
  }
}

bind_or_empty <- function(x) if (length(x)) do.call(rbind, x) else data.frame()
activities <- bind_or_empty(activities_out); links <- bind_or_empty(links_out)
evidence <- bind_or_empty(evidence_out); targets <- bind_or_empty(target_registry)
summary <- do.call(rbind, summary_out)
fwrite(activities, file.path(outdir, "nichenet_ligand_activities.tsv.gz"), sep = "\t")
fwrite(links, file.path(outdir, "nichenet_weighted_ligand_target_links.tsv.gz"), sep = "\t")
fwrite(evidence, file.path(outdir, "caf_immune_three_layer_evidence.tsv.gz"), sep = "\t")
fwrite(targets, file.path(outdir, "p03_top20_positive_response_gene_registry.tsv.gz"), sep = "\t")
fwrite(summary, file.path(outdir, "context_receiver_contrast_summary.tsv"), sep = "\t")
saveRDS(vis_matrices, file.path(outdir, "ligand_target_visualization_matrices_cutoff_0.33.rds"), compress = "xz")

versions <- data.frame(package = c("R", "nichenetr", "biomaRt", "data.table"),
                       version = c(as.character(getRversion()), as.character(packageVersion("nichenetr")),
                                   as.character(packageVersion("biomaRt")), as.character(packageVersion("data.table"))))
fwrite(versions, file.path(outdir, "package_versions.tsv"), sep = "\t")
writeLines(c("component: P07_nichenet_integration", "status: PASS", paste0("mode: ", mode),
             "cpdb_p_cutoff: 0.05", "expression_fraction_rule: strictly_greater_than_0.10",
             "response_rule: top20_positive_logFC_no_FDR_gate", "ligand_rule: top30_by_pearson",
             "weighted_target_n: 200", "visualization_matrix_cutoff: 0.33", "plots_created: 0",
             paste0("three_layer_rows: ", nrow(evidence))), file.path(outdir, "nichenet_status.yaml"))
message("P07 NicheNet integration PASS; three-layer rows = ", nrow(evidence))
