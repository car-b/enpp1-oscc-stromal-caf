#!/usr/bin/env Rscript

.libPaths(R.home("library"))
suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratWrappers)
  library(monocle)
  library(Matrix)
  library(clusterProfiler)
  library(org.Mm.eg.db)
  library(GSVA)
})

options(stringsAsFactors = FALSE, width = 180)
set.seed(20260810L)

parse_args <- function(x) {
  result <- list(mode = "smoke", project_root = "/path/to/enpp1_project", out_dir = NULL)
  i <- 1L
  while (i <= length(x)) {
    key <- sub("^--", "", x[[i]])
    if (i == length(x)) stop("Missing value for --", key)
    result[[key]] <- x[[i + 1L]]
    i <- i + 2L
  }
  result
}

args <- parse_args(commandArgs(trailingOnly = TRUE))
stopifnot(args$mode %in% c("smoke", "full"))
project_root <- normalizePath(args$project_root, mustWork = TRUE)
default_out <- file.path(
  project_root, "计算分析结果_严格模板复现版", "P06_caf_state_regulon",
  if (args$mode == "smoke") "_smoke" else "core"
)
out_dir <- if (is.null(args$out_dir)) default_out else args$out_dir
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

write_tsv <- function(x, name) {
  write.table(x, file.path(out_dir, name), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}
write_tsv_gz <- function(x, name) {
  con <- gzfile(file.path(out_dir, name), open = "wt")
  on.exit(close(con), add = TRUE)
  write.table(x, con, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
  close(con)
  on.exit(NULL, add = FALSE)
}
write_status <- function(status, message, extra = character()) {
  lines <- c(
    paste0("phase_id: P06"),
    paste0("component: caf_state_trajectory"),
    paste0("mode: ", args$mode),
    paste0("status: ", status),
    paste0("message: \"", gsub('"', "'", message), "\""),
    extra
  )
  writeLines(lines, file.path(out_dir, "core_status.yaml"))
}

tryCatch({
  p01_path <- file.path(
    project_root, "计算分析结果_严格模板复现版", "P01_mouse_qc_annotation",
    "p01_mouse_seurat_annotated.rds"
  )
  p02_path <- file.path(project_root, "计算分析结果_严格模板复现版", "P02_composition")
  p03_path <- file.path(
    project_root, "计算分析结果_严格模板复现版", "P03_pseudobulk_factorial",
    "models", "CAF_fibroblast", "contrast_results.tsv.gz"
  )
  hallmark_path <- file.path(
    project_root, "计算分析计划_严格模板复现版", "environment", "P06_gene_sets",
    "mouse_hallmark_fixed_7_term2gene.tsv"
  )
  stopifnot(file.exists(p01_path), dir.exists(p02_path), file.exists(p03_path), file.exists(hallmark_path))

  frozen <- data.frame(
    parameter = c(
      "random_seed", "input_parent", "normalization", "scale_factor", "variable_features",
      "regressors", "pca_max_dims", "mnn_batch", "resolution_candidates", "resolution_gate",
      "marker_test", "marker_min_pct", "marker_logfc", "enpp1_high_rule",
      "monocle_expression_fraction", "monocle_state_p", "monocle_method",
      "pseudotime_interpretation", "hallmark_collection", "go_kegg_selection"
    ),
    value = c(
      "20260810", "P01 parent_cell_type=CAF_fibroblast", "Seurat LogNormalize", "10000", "2000",
      "nCount_RNA,percent.mt", "30", "sample_id", "0.2,0.4,0.6,0.8,1.0,1.2,1.4",
      "2-6 clusters; every cluster n>=20, >=3 libraries with >=2 cells, max single-library fraction<=0.65",
      "wilcox", "0.25", "0.25", "highest library-balanced Enpp1 mean; support graded by detected-library coverage",
      ">=10% CAF cells", "raw p<0.01 for state ordering genes", "DDRTree,2 components",
      "cross-sectional state continuity only; never treatment time or causal direction",
      "MSigDB 7.5.1 mouse ortholog Hallmark fixed seven sets", "state-positive genes raw p<0.01 and log2FC>0.25"
    )
  )
  write_tsv(frozen, "p06_frozen_parameters.tsv")

  package_names <- c(
    "Seurat", "SeuratWrappers", "batchelor", "monocle", "clusterProfiler", "GSVA",
    "org.Mm.eg.db", "Matrix"
  )
  package_versions <- data.frame(
    package = package_names,
    version = vapply(package_names, function(pkg) as.character(packageVersion(pkg)), character(1))
  )
  write_tsv(package_versions, "package_versions.tsv")

  message("Reading P01 and isolating frozen CAF cells")
  p01 <- readRDS(p01_path)
  caf_cells <- rownames(p01[[]])[p01$parent_cell_type == "CAF_fibroblast"]
  stopifnot(length(caf_cells) == 376L, length(unique(p01$sample_id[caf_cells])) == 8L)
  counts <- GetAssayData(p01, assay = "RNA", slot = "counts")[, caf_cells, drop = FALSE]
  meta <- p01[[]][caf_cells, , drop = FALSE]
  rm(p01)
  gc()

  if (args$mode == "smoke") {
    keep <- unlist(lapply(split(rownames(meta), meta$sample_id), function(cells) {
      set.seed(20260810L + length(cells))
      if (length(cells) <= 20L) cells else sort(sample(cells, 20L))
    }), use.names = FALSE)
    counts <- counts[, keep, drop = FALSE]
    meta <- meta[keep, , drop = FALSE]
  }
  input_ledger <- as.data.frame(table(meta$sample_id), stringsAsFactors = FALSE)
  names(input_ledger) <- c("sample_id", "n_caf_cells")
  input_ledger$mode <- args$mode
  write_tsv(input_ledger, "caf_input_library_counts.tsv")

  caf <- CreateSeuratObject(counts = counts, meta.data = meta, project = "ENPP1_P06_CAF")
  caf <- NormalizeData(caf, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
  caf <- FindVariableFeatures(caf, selection.method = "vst", nfeatures = min(2000L, nrow(caf)), verbose = FALSE)
  caf <- ScaleData(
    caf, features = rownames(caf), vars.to.regress = c("nCount_RNA", "percent.mt"), verbose = FALSE
  )
  n_pcs <- min(30L, length(VariableFeatures(caf)) - 1L, ncol(caf) - 1L)
  caf <- RunPCA(caf, features = VariableFeatures(caf), npcs = n_pcs, verbose = FALSE)

  message("Running template FastMNN integration")
  # Seurat 4.1 can retain full-matrix scale/PCA slots after SplitObject while
  # as.SingleCellExperiment subsets only integration features. Rebuild each
  # batch from the same raw counts and metadata so all assay dimnames are
  # identical; normalization and FastMNN mathematics remain unchanged.
  batch_cells <- split(colnames(caf), caf$sample_id)
  object_list <- lapply(batch_cells, function(cells) {
    batch <- CreateSeuratObject(
      counts = GetAssayData(caf, assay = "RNA", slot = "counts")[, cells, drop = FALSE],
      meta.data = caf[[]][cells, , drop = FALSE], project = "ENPP1_P06_CAF_batch"
    )
    batch <- NormalizeData(batch, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
    VariableFeatures(batch) <- VariableFeatures(caf)
    batch
  })
  caf_mnn <- SeuratWrappers::RunFastMNN(
    object.list = object_list, features = VariableFeatures(caf), d = n_pcs
  )
  mnn_dims <- min(30L, ncol(Embeddings(caf_mnn, "mnn")))
  stopifnot(mnn_dims >= 5L)
  caf_mnn <- FindNeighbors(caf_mnn, reduction = "mnn", dims = seq_len(mnn_dims), verbose = FALSE)

  resolution_candidates <- c(0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4)
  sweep_rows <- list()
  assignments <- list()
  for (resolution in resolution_candidates) {
    clustered <- FindClusters(
      caf_mnn, resolution = resolution, algorithm = 1L, random.seed = 20260810L, verbose = FALSE
    )
    cl <- as.character(Idents(clustered))
    assignments[[as.character(resolution)]] <- cl
    names(assignments[[as.character(resolution)]]) <- colnames(clustered)
    for (cluster_id in sort(unique(cl))) {
      idx <- which(cl == cluster_id)
      lib_counts <- table(clustered$sample_id[idx])
      sweep_rows[[length(sweep_rows) + 1L]] <- data.frame(
        resolution = resolution,
        cluster = cluster_id,
        n_cells = length(idx),
        n_libraries_ge2 = sum(lib_counts >= 2L),
        max_library_fraction = max(lib_counts) / length(idx),
        cluster_pass = length(idx) >= 20L && sum(lib_counts >= 2L) >= 3L &&
          max(lib_counts) / length(idx) <= 0.65
      )
    }
  }
  sweep <- do.call(rbind, sweep_rows)
  resolution_summary <- do.call(rbind, lapply(split(sweep, sweep$resolution), function(x) {
    data.frame(
      resolution = unique(x$resolution), n_clusters = nrow(x),
      pass_fraction = mean(x$cluster_pass), all_clusters_pass = all(x$cluster_pass),
      resolution_pass = all(x$cluster_pass) && nrow(x) >= 2L && nrow(x) <= 6L
    )
  }))
  qualified <- resolution_summary$resolution[resolution_summary$resolution_pass]
  if (length(qualified) > 0L) {
    selected_resolution <- max(qualified)
    selection_rule <- "highest_resolution_passing_all_prefrozen_recurrence_gates"
  } else {
    eligible_resolutions <- resolution_summary[resolution_summary$n_clusters >= 2L, , drop = FALSE]
    if (nrow(eligible_resolutions) == 0L) stop("No resolution produced at least two CAF states")
    best_fraction <- max(eligible_resolutions$pass_fraction)
    selected_resolution <- min(eligible_resolutions$resolution[
      eligible_resolutions$pass_fraction == best_fraction
    ])
    selection_rule <- "fallback_lowest_resolution_with_maximum_cluster_pass_fraction"
  }
  write_tsv(sweep, "resolution_sweep_cluster_diagnostics.tsv")
  resolution_summary$selected <- resolution_summary$resolution == selected_resolution
  resolution_summary$selection_rule <- selection_rule
  write_tsv(resolution_summary, "resolution_selection.tsv")

  selected_clusters <- assignments[[as.character(selected_resolution)]][colnames(caf_mnn)]
  cluster_levels <- sort(unique(selected_clusters))
  state_map <- setNames(sprintf("CAF_S%02d", seq_along(cluster_levels)), cluster_levels)
  caf_mnn$caf_state <- unname(state_map[selected_clusters])
  Idents(caf_mnn) <- caf_mnn$caf_state

  markers <- FindAllMarkers(
    caf_mnn, only.pos = TRUE, test.use = "wilcox", min.pct = 0.25,
    logfc.threshold = 0.25, verbose = FALSE
  )
  markers$gene <- rownames(markers)
  markers <- markers[, c("gene", setdiff(colnames(markers), "gene")), drop = FALSE]
  write_tsv_gz(markers, "caf_state_positive_markers.tsv.gz")

  state_marker_programs <- list(
    myofibroblast = c("Acta2", "Tagln", "Myh11", "Myl9", "Cnn1", "Col1a1", "Col3a1", "Postn", "Lox"),
    inflammatory = c("Fap", "Tgfb1", "Cxcl12", "Il6", "Ccl2", "Ccl7", "Cxcl14", "Pi16", "Dpt", "Col14a1"),
    adipogenic = c("Cfd", "Apoe", "Apod", "Fabp4", "Adipoq"),
    antigen_presenting = c("Cd74", "H2-Aa", "H2-Ab1", "H2-Eb1"),
    endmt = c("Pecam1", "Vwf", "Kdr", "Cdh5", "Emcn"),
    peripheral_nerve = c("S100b", "Plp1", "Sox10", "Mpz")
  )
  log_expr <- GetAssayData(caf_mnn, assay = "RNA", slot = "data")
  raw_counts <- GetAssayData(caf_mnn, assay = "RNA", slot = "counts")
  states <- sort(unique(caf_mnn$caf_state))
  program_rows <- list()
  for (state in states) {
    state_cells <- colnames(caf_mnn)[caf_mnn$caf_state == state]
    for (program in names(state_marker_programs)) {
      genes <- intersect(state_marker_programs[[program]], rownames(log_expr))
      program_rows[[length(program_rows) + 1L]] <- data.frame(
        caf_state = state, program = program, n_markers_present = length(genes),
        mean_log_expression = if (length(genes)) mean(log_expr[genes, state_cells, drop = FALSE]) else NA_real_,
        mean_detection_fraction = if (length(genes)) mean(rowMeans(raw_counts[genes, state_cells, drop = FALSE] > 0)) else NA_real_
      )
    }
  }
  program_evidence <- do.call(rbind, program_rows)
  program_evidence$relative_score <- ave(
    program_evidence$mean_log_expression, program_evidence$program,
    FUN = function(x) if (sd(x, na.rm = TRUE) > 0) as.numeric(scale(x)) else rep(0, length(x))
  )
  write_tsv(program_evidence, "caf_state_template_program_evidence.tsv")
  annotations <- do.call(rbind, lapply(split(program_evidence, program_evidence$caf_state), function(x) {
    x <- x[order(x$relative_score, decreasing = TRUE), ]
    margin <- if (nrow(x) >= 2L) x$relative_score[1L] - x$relative_score[2L] else NA_real_
    data.frame(
      caf_state = x$caf_state[1L], top_template_program = x$program[1L],
      top_relative_score = x$relative_score[1L], second_program = x$program[min(2L, nrow(x))],
      score_margin = margin,
      annotation_strength = ifelse(is.na(margin), "unresolved", ifelse(margin >= 0.5, "clear", "mixed")),
      interpretation = ifelse(
        is.na(margin) || margin < 0.5,
        paste0(x$caf_state[1L], "__mixed_template_program"),
        paste0(x$caf_state[1L], "__", x$program[1L], "_like")
      )
    )
  }))
  write_tsv(annotations, "caf_state_annotation.tsv")

  cell_metadata <- caf_mnn[[]]
  cell_metadata$cell_id <- rownames(cell_metadata)
  state_counts <- as.data.frame(table(cell_metadata$caf_state), stringsAsFactors = FALSE)
  names(state_counts) <- c("caf_state", "n_cells")
  state_library <- as.data.frame(table(cell_metadata$sample_id, cell_metadata$caf_state), stringsAsFactors = FALSE)
  names(state_library) <- c("sample_id", "caf_state", "n_cells")
  state_library <- merge(
    state_library,
    unique(cell_metadata[, c("sample_id", "treatment_label", "ENPP1_inhibition", "PD1_blockade")]),
    by = "sample_id", all.x = TRUE
  )
  state_library$total_caf_cells <- ave(state_library$n_cells, state_library$sample_id, FUN = sum)
  state_library$state_fraction <- state_library$n_cells / state_library$total_caf_cells
  write_tsv(state_counts, "caf_state_counts.tsv")
  write_tsv(state_library, "caf_state_library_coverage.tsv")

  contrast_definitions <- list(
    C1 = list(a = c(1, 0), b = c(0, 0), label = "ENPP1_inhibitor-Control"),
    C2 = list(a = c(0, 1), b = c(0, 0), label = "anti_PD1-Control"),
    C3 = list(a = c(1, 1), b = c(0, 0), label = "Combination-Control"),
    C4 = list(a = c(1, 1), b = c(1, 0), label = "Combination-ENPP1_inhibitor"),
    C5 = list(a = c(1, 1), b = c(0, 1), label = "Combination-anti_PD1")
  )
  descriptive_contrasts <- function(df, value_column) {
    rows <- list()
    for (state in sort(unique(df$caf_state))) {
      state_df <- df[df$caf_state == state, , drop = FALSE]
      for (contrast in names(contrast_definitions)) {
        definition <- contrast_definitions[[contrast]]
        a <- state_df$ENPP1_inhibition == definition$a[1L] & state_df$PD1_blockade == definition$a[2L]
        b <- state_df$ENPP1_inhibition == definition$b[1L] & state_df$PD1_blockade == definition$b[2L]
        a_values <- state_df[[value_column]][a]
        b_values <- state_df[[value_column]][b]
        rows[[length(rows) + 1L]] <- data.frame(
          caf_state = state, contrast = contrast, contrast_label = definition$label,
          metric = value_column, mean_a = mean(a_values, na.rm = TRUE), mean_b = mean(b_values, na.rm = TRUE),
          difference = mean(a_values, na.rm = TRUE) - mean(b_values, na.rm = TRUE),
          n_a = sum(is.finite(a_values)), n_b = sum(is.finite(b_values))
        )
      }
    }
    do.call(rbind, rows)
  }
  write_tsv(descriptive_contrasts(state_library, "state_fraction"), "caf_state_abundance_contrasts_descriptive.tsv")

  stopifnot("Enpp1" %in% rownames(raw_counts))
  enpp1_rows <- list()
  for (sample_id in sort(unique(cell_metadata$sample_id))) {
    for (state in states) {
      cells <- rownames(cell_metadata)[cell_metadata$sample_id == sample_id & cell_metadata$caf_state == state]
      design <- unique(cell_metadata[cell_metadata$sample_id == sample_id, c(
        "treatment_label", "ENPP1_inhibition", "PD1_blockade"
      ), drop = FALSE])
      if (length(cells) == 0L) {
        values_raw <- numeric(); values_log <- numeric()
      } else {
        values_raw <- as.numeric(raw_counts["Enpp1", cells, drop = TRUE])
        values_log <- as.numeric(log_expr["Enpp1", cells, drop = TRUE])
      }
      enpp1_rows[[length(enpp1_rows) + 1L]] <- data.frame(
        sample_id = sample_id, caf_state = state, treatment_label = design$treatment_label[1L],
        ENPP1_inhibition = design$ENPP1_inhibition[1L], PD1_blockade = design$PD1_blockade[1L],
        n_cells = length(cells), enpp1_positive_cells = sum(values_raw > 0),
        enpp1_detection_fraction = if (length(cells)) mean(values_raw > 0) else NA_real_,
        enpp1_raw_umi = sum(values_raw), enpp1_mean_raw = if (length(cells)) mean(values_raw) else NA_real_,
        enpp1_mean_log_normalized = if (length(cells)) mean(values_log) else NA_real_
      )
    }
  }
  enpp1_library_state <- do.call(rbind, enpp1_rows)
  write_tsv(enpp1_library_state, "enpp1_by_library_caf_state.tsv")
  write_tsv(
    descriptive_contrasts(enpp1_library_state, "enpp1_mean_log_normalized"),
    "enpp1_state_contrasts_descriptive.tsv"
  )
  enpp1_state_support <- do.call(rbind, lapply(split(enpp1_library_state, enpp1_library_state$caf_state), function(x) {
    eligible <- x$n_cells >= 3L
    detected <- x$enpp1_positive_cells > 0L
    data.frame(
      caf_state = x$caf_state[1L], n_cells = sum(x$n_cells), total_enpp1_umi = sum(x$enpp1_raw_umi),
      eligible_libraries_ge3cells = sum(eligible), detected_libraries = sum(detected),
      detected_eligible_libraries = sum(eligible & detected),
      library_balanced_mean_log = mean(x$enpp1_mean_log_normalized[eligible], na.rm = TRUE),
      support_grade = ifelse(
        sum(eligible & detected) >= 3L, "multi_library_supported",
        ifelse(sum(detected) >= 2L, "limited_multi_library", "not_multi_library_supported")
      )
    )
  }))
  enpp1_state_support$library_balanced_mean_log[!is.finite(enpp1_state_support$library_balanced_mean_log)] <- NA_real_
  high_idx <- which.max(replace(enpp1_state_support$library_balanced_mean_log,
    !is.finite(enpp1_state_support$library_balanced_mean_log), -Inf
  ))
  enpp1_state_support$enpp1_highest_state <- FALSE
  enpp1_state_support$enpp1_highest_state[high_idx] <- TRUE
  write_tsv(enpp1_state_support, "enpp1_state_support.tsv")

  p03 <- read.delim(p03_path, check.names = FALSE)
  p03_enpp1 <- p03[p03$feature_symbol == "Enpp1", , drop = FALSE]
  stopifnot(nrow(p03_enpp1) == 6L)
  write_tsv(p03_enpp1, "p03_caf_enpp1_contrast_context.tsv")

  message("Running Monocle2 state-ordering trajectory")
  monocle_pd <- cell_metadata[colnames(raw_counts), c(
    "sample_id", "treatment_label", "ENPP1_inhibition", "PD1_blockade", "caf_state"
  ), drop = FALSE]
  monocle_fd <- data.frame(gene_id = rownames(raw_counts), gene_short_name = rownames(raw_counts))
  rownames(monocle_fd) <- rownames(raw_counts)
  cds <- monocle::newCellDataSet(
    as(raw_counts, "dgCMatrix"),
    phenoData = new("AnnotatedDataFrame", data = monocle_pd),
    featureData = new("AnnotatedDataFrame", data = monocle_fd),
    lowerDetectionLimit = 0.1,
    expressionFamily = negbinomial.size()
  )
  cds <- estimateSizeFactors(cds)
  cds <- estimateDispersions(cds)
  cds <- monocle::detectGenes(cds, min_expr = 0.1)
  min_expressed_cells <- ceiling(0.10 * ncol(cds))
  eligible_genes <- rownames(subset(fData(cds), num_cells_expressed >= min_expressed_cells))
  state_de <- monocle::differentialGeneTest(
    cds[eligible_genes, ], fullModelFormulaStr = "~caf_state",
    cores = if (args$mode == "smoke") 2L else 6L
  )
  state_de$gene_id <- rownames(state_de)
  state_de <- state_de[order(state_de$pval), ]
  write_tsv_gz(state_de, "monocle_state_differential_genes.tsv.gz")
  ordering_genes <- state_de$gene_id[state_de$pval < 0.01]
  stopifnot(length(ordering_genes) >= 10L)
  cds <- monocle::setOrderingFilter(cds, ordering_genes)
  cds <- monocle::reduceDimension(cds, max_components = 2L, method = "DDRTree")
  cds <- monocle::orderCells(cds)

  contractile <- program_evidence[program_evidence$program == "myofibroblast", ]
  root_caf_state <- contractile$caf_state[which.min(contractile$relative_score)]
  root_cells <- rownames(pData(cds))[pData(cds)$caf_state == root_caf_state]
  root_monocle_state <- names(which.max(table(pData(cds)[root_cells, "State"])))
  cds <- monocle::orderCells(cds, root_state = as.numeric(root_monocle_state))
  trajectory_meta <- pData(cds)
  trajectory_meta$cell_id <- rownames(trajectory_meta)
  trajectory_meta$root_caf_state <- root_caf_state
  trajectory_meta$root_monocle_state <- root_monocle_state
  trajectory_meta$orientation_note <- "Root oriented by the CAF state with the lowest relative myofibroblast template-marker evidence; pseudotime is cross-sectional continuity, not treatment time."
  write_tsv(trajectory_meta, "monocle_cell_pseudotime.tsv")
  write_tsv(data.frame(
    metric = c("n_cells", "min_expressed_cells", "eligible_genes", "ordering_genes_raw_p_lt_0.01", "root_caf_state", "root_monocle_state"),
    value = c(ncol(cds), min_expressed_cells, length(eligible_genes), length(ordering_genes), root_caf_state, root_monocle_state)
  ), "monocle_trajectory_parameters_and_counts.tsv")

  pseudotime_de <- monocle::differentialGeneTest(
    cds[eligible_genes, ], fullModelFormulaStr = "~sm.ns(Pseudotime)",
    cores = if (args$mode == "smoke") 2L else 6L
  )
  pseudotime_de$gene_id <- rownames(pseudotime_de)
  pseudotime_de <- pseudotime_de[order(pseudotime_de$pval), ]
  write_tsv_gz(pseudotime_de, "monocle_pseudotime_genes.tsv.gz")

  message("Running fixed Hallmark GSVA/GSEA and template GO/KEGG enrichment")
  hallmark <- read.delim(hallmark_path, check.names = FALSE)
  gene_sets <- split(hallmark$gene_symbol, hallmark$gs_name)
  gene_sets <- lapply(gene_sets, unique)
  gsva_matrix <- GSVA::gsva(
    as.matrix(log_expr), gene_sets, method = "gsva", kcdf = "Gaussian",
    min.sz = 10L, max.sz = 500L, parallel.sz = 1L, verbose = FALSE
  )
  gsva_cells <- as.data.frame(t(gsva_matrix), check.names = FALSE)
  gsva_cells$cell_id <- rownames(gsva_cells)
  gsva_cells <- merge(gsva_cells, cell_metadata[, c("cell_id", "sample_id", "caf_state")], by = "cell_id")
  write_tsv_gz(gsva_cells, "hallmark_gsva_cell_scores.tsv.gz")
  gsva_long <- do.call(rbind, lapply(names(gene_sets), function(set_name) {
    aggregate(
      gsva_cells[[set_name]],
      by = gsva_cells[, c("sample_id", "caf_state")],
      FUN = mean
    ) |>
      transform(gene_set = set_name) |>
      setNames(c("sample_id", "caf_state", "mean_gsva_score", "gene_set"))
  }))
  write_tsv(gsva_long, "hallmark_gsva_library_state_means.tsv")

  all_state_de <- list()
  gsea_results <- list()
  enrich_results <- list()
  enrichment_errors <- list()
  term2gene <- hallmark[, c("gs_name", "gene_symbol")]
  colnames(term2gene) <- c("term", "gene")
  for (state in states) {
    de <- FindMarkers(
      caf_mnn, ident.1 = state, test.use = "wilcox", min.pct = 0,
      logfc.threshold = 0, only.pos = FALSE, verbose = FALSE
    )
    de$gene <- rownames(de)
    de$caf_state <- state
    all_state_de[[state]] <- de
    fc_col <- if ("avg_log2FC" %in% colnames(de)) "avg_log2FC" else "avg_logFC"
    gene_list <- de[[fc_col]]
    names(gene_list) <- de$gene
    gene_list <- sort(gene_list[is.finite(gene_list) & !duplicated(names(gene_list))], decreasing = TRUE)
    gsea_obj <- tryCatch(
      clusterProfiler::GSEA(
        geneList = gene_list, TERM2GENE = term2gene, pvalueCutoff = 1,
        pAdjustMethod = "BH", minGSSize = 10L, maxGSSize = 500L,
        eps = 0, seed = TRUE, verbose = FALSE
      ),
      error = function(e) e
    )
    if (inherits(gsea_obj, "error")) {
      enrichment_errors[[length(enrichment_errors) + 1L]] <- data.frame(
        caf_state = state, method = "Hallmark_GSEA", error = conditionMessage(gsea_obj)
      )
    } else if (nrow(as.data.frame(gsea_obj)) > 0L) {
      x <- as.data.frame(gsea_obj); x$caf_state <- state; gsea_results[[state]] <- x
    }

    selected <- de$gene[de$p_val < 0.01 & de[[fc_col]] > 0.25]
    mapping <- tryCatch(
      suppressMessages(clusterProfiler::bitr(selected, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Mm.eg.db)),
      error = function(e) data.frame()
    )
    if (nrow(mapping) > 0L) {
      entrez <- unique(mapping$ENTREZID)
      go_obj <- tryCatch(
        clusterProfiler::enrichGO(
          gene = entrez, OrgDb = org.Mm.eg.db, keyType = "ENTREZID", ont = "BP",
          pvalueCutoff = 1, qvalueCutoff = 1, pAdjustMethod = "BH", readable = TRUE
        ), error = function(e) e
      )
      kegg_obj <- tryCatch(
        clusterProfiler::enrichKEGG(
          gene = entrez, organism = "mmu", pvalueCutoff = 1, pAdjustMethod = "BH",
          minGSSize = 10L, maxGSSize = 500L, use_internal_data = FALSE
        ), error = function(e) e
      )
      enrichment_objects <- list(GO_BP = go_obj, KEGG = kegg_obj)
      for (method in names(enrichment_objects)) {
        obj <- enrichment_objects[[method]]
        if (inherits(obj, "error")) {
          enrichment_errors[[length(enrichment_errors) + 1L]] <- data.frame(
            caf_state = state, method = method, error = conditionMessage(obj)
          )
        } else if (nrow(as.data.frame(obj)) > 0L) {
          x <- as.data.frame(obj); x$caf_state <- state; x$method <- method
          enrich_results[[paste(state, method)]] <- x
        }
      }
    }
  }
  all_state_de_df <- do.call(rbind, all_state_de)
  write_tsv_gz(all_state_de_df, "caf_state_all_gene_differential.tsv.gz")
  if (length(gsea_results)) write_tsv(do.call(rbind, gsea_results), "hallmark_gsea_by_caf_state.tsv")
  if (length(enrich_results)) write_tsv(do.call(rbind, enrich_results), "go_kegg_by_caf_state.tsv")
  if (length(enrichment_errors)) {
    write_tsv(do.call(rbind, enrichment_errors), "enrichment_runtime_errors.tsv")
  } else {
    write_tsv(data.frame(caf_state = character(), method = character(), error = character()), "enrichment_runtime_errors.tsv")
  }

  cell_metadata <- caf_mnn[[]]
  cell_metadata$cell_id <- rownames(cell_metadata)
  write_tsv_gz(cell_metadata, "caf_state_cell_metadata.tsv.gz")
  saveRDS(caf_mnn, file.path(out_dir, "caf_fastmnn_states.rds"), compress = TRUE)
  saveRDS(cds, file.path(out_dir, "monocle_cds.rds"), compress = TRUE)
  saveRDS(raw_counts, file.path(out_dir, "scenic_input_counts.rds"), compress = TRUE)
  write_tsv(cell_metadata[, c(
    "cell_id", "sample_id", "treatment_label", "ENPP1_inhibition", "PD1_blockade", "caf_state"
  )], "scenic_input_cell_metadata.tsv")

  write_status(
    "complete", "CAF FastMNN states, direct Enpp1 quantification, Monocle2 trajectory and template enrichment completed",
    c(
      paste0("caf_cells: ", ncol(caf_mnn)),
      paste0("caf_states: ", length(states)),
      paste0("selected_resolution: ", selected_resolution),
      paste0("ordering_genes: ", length(ordering_genes)),
      paste0("enpp1_highest_state: ", enpp1_state_support$caf_state[high_idx]),
      paste0("enpp1_support_grade: ", enpp1_state_support$support_grade[high_idx]),
      "figures_generated: 0"
    )
  )
  cat("P06_CAF_STATE_TRAJECTORY=PASS\n")
}, error = function(e) {
  write_status("failed", conditionMessage(e))
  stop(e)
})
