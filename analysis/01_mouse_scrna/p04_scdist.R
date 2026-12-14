options(stringsAsFactors = FALSE, warn = 1)

conda_prefix <- Sys.getenv("CONDA_PREFIX", unset = "")
if (!nzchar(conda_prefix)) stop("Activate the dedicated r_scdist environment before execution")
.libPaths(file.path(conda_prefix, "Lib", "R", "library"))

script_path <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) != 1L) stop("Cannot resolve script path")
  normalizePath(sub("^--file=", "", file_arg), winslash = "/", mustWork = TRUE)
}

parse_mode <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  hit <- grep("^--mode=", args, value = TRUE)
  if (length(hit) != 1L) stop("Use exactly one of --mode=prepare, --mode=smoke, --mode=formal")
  mode <- sub("^--mode=", "", hit)
  if (!mode %in% c("prepare", "smoke", "formal")) stop("Unsupported mode: ", mode)
  mode
}

write_tsv <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  con <- if (grepl("\\.gz$", path)) gzfile(path, open = "wt") else path
  on.exit(if (inherits(con, "connection")) close(con), add = TRUE)
  utils::write.table(x, con, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

capture_warnings <- function(expr) {
  warnings_seen <- character()
  value <- withCallingHandlers(
    expr,
    warning = function(w) {
      warnings_seen <<- c(warnings_seen, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  list(value = value, warnings = unique(warnings_seen))
}

script_dir <- dirname(script_path())
project_root <- normalizePath(file.path(script_dir, "..", ".."), winslash = "/", mustWork = TRUE)
result_root <- file.path(project_root, "计算分析结果_严格模板复现版")
p00_dir <- file.path(result_root, "P00_data_contract")
p01_dir <- file.path(result_root, "P01_mouse_qc_annotation")
p04_dir <- file.path(result_root, "P04_scdist")
normalized_dir <- file.path(p04_dir, "normalized")
model_root <- file.path(p04_dir, "models")
dir.create(p04_dir, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(scDist)
  library(yaml)
})

if (as.character(utils::packageVersion("scDist")) != "1.1.5") {
  stop("P04 requires scDist 1.1.5")
}

mode <- parse_mode()
design <- utils::read.delim(file.path(p00_dir, "mouse_design_frozen.tsv"), check.names = FALSE)
design <- design[tolower(as.character(design$include_in_main_inference)) == "true", , drop = FALSE]
metadata <- utils::read.delim(gzfile(file.path(p01_dir, "cell_metadata.tsv.gz")), check.names = FALSE)
feature_ledger <- utils::read.delim(gzfile(file.path(p01_dir, "feature_ledger.tsv.gz")), check.names = FALSE)
hierarchy <- utils::read.delim(file.path(p01_dir, "parent_nested_hierarchy.tsv"), check.names = FALSE)

if (nrow(metadata) != 46976L) stop("P01 retained-cell count drifted")
if (nrow(feature_ledger) != 24439L) stop("P01 retained-gene count drifted")
if (anyDuplicated(metadata$cell_id)) stop("P01 cell_id is not unique")
if (anyDuplicated(feature_ledger$seurat_feature)) stop("P01 seurat_feature is not unique")
if (!setequal(unique(metadata$sample_id), design$library_id)) stop("P00/P01 library mismatch")
if (!all(c("parent_cell_type", "nested_state", "sample_id") %in% names(metadata))) {
  stop("P01 annotation fields are incomplete")
}

comparisons <- data.frame(
  contrast = paste0("C", 1:5),
  reference = c("Control", "Control", "Control", "PC-1/ENPP1 inhibitor", "anti-PD-1"),
  target = c("PC-1/ENPP1 inhibitor", "anti-PD-1", "Combination", "Combination", "Combination"),
  seed_parent = 2026080911:2026080915,
  seed_nested = 2026080921:2026080925,
  stringsAsFactors = FALSE
)

frozen_parameters <- data.frame(
  parameter = c(
    "normalization", "normalized_values", "variable_feature_policy", "distance_method",
    "pc_count", "gene_weights", "fixed_effect", "random_effect", "monte_carlo_reps",
    "minimum_cells_package", "minimum_cells_operational", "comparisons", "interaction_test",
    "fdr_scope", "annotation_resolutions", "feature_importance_selection",
    "feature_importance_component", "figures"
  ),
  value = c(
    "Seurat::SCTransform with vst.flavor='v1'; all other arguments at package defaults", "SCT scale.data Pearson residuals",
    "Seurat::SCTransform exact default variable features", "scDist::scDist 1.1.5",
    "20 fixed before results", "NULL (unweighted)", "binary condition",
    "(1|sample_id)", "100000 hard-coded in scDist 1.1.5", "20",
    ">20 because prcomp_irlba n=20 requires more than 20 cells", "C1;C2;C3;C4;C5",
    "not run; P03 owns INT", "BH within contrast and annotation resolution",
    "P01 parent_cell_type and P01 nested_state only",
    "within each contrast, parent lineage with smallest raw scDist p; tie by larger distance then label",
    "PC with largest absolute fitted condition coefficient in selected parent lineage",
    "none"
  ),
  stringsAsFactors = FALSE
)
write_tsv(frozen_parameters, file.path(p04_dir, "p04_frozen_parameters.tsv"))
write_tsv(comparisons, file.path(p04_dir, "contrast_registry.tsv"))

if (mode == "prepare") {
  dir.create(normalized_dir, recursive = TRUE, showWarnings = FALSE)
  set.seed(2026080900)
  p01_object <- readRDS(file.path(p01_dir, "p01_mouse_seurat_annotated.rds"))
  update_result <- capture_warnings(SeuratObject::UpdateSeuratObject(p01_object))
  p01_object <- update_result$value
  counts <- tryCatch(
    SeuratObject::LayerData(p01_object, assay = "RNA", layer = "counts"),
    error = function(e) Seurat::GetAssayData(p01_object, assay = "RNA", slot = "counts")
  )
  if (!inherits(counts, "dgCMatrix")) counts <- methods::as(counts, "dgCMatrix")
  if (!identical(dim(counts), c(24439L, 46976L))) stop("P01 count matrix shape drifted")
  cell_order <- metadata$cell_id
  if (!setequal(colnames(counts), cell_order)) stop("P01 object and cell ledger keys differ")
  if (!setequal(rownames(counts), feature_ledger$seurat_feature)) stop("P01 object and feature ledger differ")
  counts <- counts[feature_ledger$seurat_feature, cell_order, drop = FALSE]
  observed_umi <- Matrix::colSums(counts)
  if (max(abs(observed_umi - metadata$nCount_RNA)) != 0) stop("P01 object count totals do not match ledger")

  sct_meta <- metadata
  rownames(sct_meta) <- sct_meta$cell_id
  clean_object <- Seurat::CreateSeuratObject(counts = counts, assay = "RNA", meta.data = sct_meta)
  rm(p01_object, counts)
  invisible(gc())
  set.seed(2026080900)
  sct_result <- capture_warnings(
    Seurat::SCTransform(
      object = clean_object,
      assay = "RNA",
      new.assay.name = "SCT_P04",
      vst.flavor = "v1",
      verbose = TRUE
    )
  )
  sct_object <- sct_result$value
  residuals <- SeuratObject::LayerData(sct_object, assay = "SCT_P04", layer = "scale.data")
  residuals <- as.matrix(residuals)
  if (ncol(residuals) != 46976L || nrow(residuals) < 20L) stop("Unexpected SCT residual shape")
  if (!identical(colnames(residuals), cell_order)) stop("SCT residual cell order drifted")
  if (any(!is.finite(residuals))) stop("SCT residual matrix contains non-finite values")
  saveRDS(residuals, file.path(normalized_dir, "sct_pearson_residuals.rds"), compress = TRUE)
  saveRDS(sct_meta[cell_order, , drop = FALSE], file.path(normalized_dir, "cell_metadata.rds"), compress = TRUE)
  write_tsv(
    data.frame(feature_rank = seq_len(nrow(residuals)), feature = rownames(residuals)),
    file.path(normalized_dir, "sct_residual_features.tsv")
  )
  write_tsv(
    data.frame(
      source = "P01 Seurat RNA counts",
      raw_genes = nrow(feature_ledger),
      retained_cells = nrow(metadata),
      residual_genes = nrow(residuals),
      residual_cells = ncol(residuals),
      max_abs_nCount_difference = max(abs(observed_umi - metadata$nCount_RNA)),
      all_finite = all(is.finite(residuals)),
      sctransform_seed = 2026080900L,
      stringsAsFactors = FALSE
    ),
    file.path(normalized_dir, "normalization_contract.tsv")
  )
  writeLines(
    c(update_result$warnings, sct_result$warnings),
    file.path(normalized_dir, "normalization_warnings.log"),
    useBytes = TRUE
  )
  yaml::write_yaml(
    list(
      phase_id = "P04", stage = "prepare", status = "PASS",
      cells = ncol(residuals), genes = nrow(residuals),
      normalization = "Seurat::SCTransform vst.flavor=v1; other defaults; SCT_P04 scale.data Pearson residuals",
      figures_written = 0L
    ),
    file.path(p04_dir, "prepare_status.yaml")
  )
  message("P04 prepare PASS")
  quit(save = "no", status = 0)
}

residuals <- readRDS(file.path(normalized_dir, "sct_pearson_residuals.rds"))
sct_meta <- readRDS(file.path(normalized_dir, "cell_metadata.rds"))
if (!identical(colnames(residuals), rownames(sct_meta))) stop("Residual/metadata cell order mismatch")
if (!identical(sct_meta$cell_id, rownames(sct_meta))) stop("Metadata row key mismatch")

coverage_for <- function(meta_sub, cluster_col, comparison) {
  labels <- sort(unique(as.character(meta_sub[[cluster_col]])))
  rows <- lapply(labels, function(label) {
    ix <- as.character(meta_sub[[cluster_col]]) == label
    x <- meta_sub[ix, , drop = FALSE]
    ref <- x[x$condition == "reference", , drop = FALSE]
    tgt <- x[x$condition == "target", , drop = FALSE]
    ref_libs <- sort(unique(as.character(ref$sample_id)))
    tgt_libs <- sort(unique(as.character(tgt$sample_id)))
    total_cells <- nrow(x)
    eligible <- total_cells > 20L && length(ref_libs) > 0L && length(tgt_libs) > 0L &&
      length(unique(as.character(x$sample_id))) > 1L
    reason <- if (eligible) "eligible" else if (total_cells <= 20L) {
      "not_more_than_20_cells_for_fixed_20_pc_pca"
    } else if (length(ref_libs) == 0L) {
      "no_reference_library_with_cells"
    } else if (length(tgt_libs) == 0L) {
      "no_target_library_with_cells"
    } else {
      "fewer_than_two_sample_levels"
    }
    data.frame(
      contrast = comparison$contrast,
      hierarchy = cluster_col,
      cluster = label,
      reference_label = comparison$reference,
      target_label = comparison$target,
      reference_cells = nrow(ref),
      target_cells = nrow(tgt),
      total_cells = total_cells,
      reference_libraries = length(ref_libs),
      target_libraries = length(tgt_libs),
      reference_library_ids = paste(ref_libs, collapse = ";"),
      target_library_ids = paste(tgt_libs, collapse = ";"),
      eligible_for_scdist = eligible,
      eligibility_reason = reason,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

run_one <- function(comparison, cluster_col, seed, smoke = FALSE) {
  keep_samples <- design$library_id[design$treatment_label %in% c(comparison$reference, comparison$target)]
  ix <- sct_meta$sample_id %in% keep_samples
  expr <- residuals[, ix, drop = FALSE]
  meta_sub <- sct_meta[ix, , drop = FALSE]
  meta_sub$condition <- ifelse(meta_sub$treatment_label == comparison$reference, "reference", "target")
  meta_sub$condition <- factor(meta_sub$condition, levels = c("reference", "target"))
  meta_sub$sample_id <- factor(meta_sub$sample_id, levels = keep_samples)
  meta_sub[[cluster_col]] <- as.character(meta_sub[[cluster_col]])
  coverage <- coverage_for(meta_sub, cluster_col, comparison)
  eligible_labels <- coverage$cluster[coverage$eligible_for_scdist]
  if (smoke) {
    desired <- c("CAF_fibroblast", "Epithelial_malignant")
    eligible_labels <- intersect(desired, eligible_labels)
    if (length(eligible_labels) != 2L) stop("Smoke-test parent clusters are not both eligible")
  }
  eligible_ix <- meta_sub[[cluster_col]] %in% eligible_labels
  expr_fit <- expr[, eligible_ix, drop = FALSE]
  meta_fit <- meta_sub[eligible_ix, , drop = FALSE]
  meta_fit[[cluster_col]] <- factor(meta_fit[[cluster_col]], levels = sort(eligible_labels))
  if (length(eligible_labels) == 0L) stop("No eligible clusters for ", comparison$contrast, " ", cluster_col)
  set.seed(seed)
  fit_capture <- capture_warnings(
    scDist::scDist(
      normalized_counts = expr_fit,
      meta.data = meta_fit,
      fixed.effects = "condition",
      random.effects = "sample_id",
      clusters = cluster_col,
      d = 20,
      truncate = FALSE,
      min.count.per.cell = 20,
      weights = NULL
    )
  )
  fit <- fit_capture$value
  if (!setequal(rownames(fit$results), eligible_labels)) {
    stop("scDist result/eligibility mismatch in ", comparison$contrast, " ", cluster_col)
  }
  results <- data.frame(cluster = rownames(fit$results), fit$results, row.names = NULL, check.names = FALSE)
  names(results)[names(results) == "Dist."] <- "distance_posterior_median"
  names(results)[names(results) == "95% CI (low)"] <- "distance_ci95_low"
  names(results)[names(results) == "95% CI (upper)"] <- "distance_ci95_high"
  names(results)[names(results) == "p.val"] <- "monte_carlo_p"
  results$contrast <- comparison$contrast
  results$hierarchy <- cluster_col
  results$reference_label <- comparison$reference
  results$target_label <- comparison$target
  results$BH_FDR <- stats::p.adjust(results$monte_carlo_p, method = "fdr")
  results$distance_rank_desc <- rank(-results$distance_posterior_median, ties.method = "min")
  results$p_rank_asc <- rank(results$monte_carlo_p, ties.method = "min")
  results <- merge(results, coverage, by = c("contrast", "hierarchy", "cluster", "reference_label", "target_label"), all.x = TRUE, sort = FALSE)
  results <- results[match(rownames(fit$results), results$cluster), , drop = FALSE]
  list(
    fit = fit, results = results, coverage = coverage, warnings = fit_capture$warnings,
    expr_fit = expr_fit, meta_fit = meta_fit, seed = seed
  )
}

if (mode == "smoke") {
  smoke_dir <- file.path(p04_dir, "_smoke")
  dir.create(smoke_dir, recursive = TRUE, showWarnings = FALSE)
  comparison <- comparisons[comparisons$contrast == "C1", , drop = FALSE]
  smoke <- run_one(comparison, "parent_cell_type", comparison$seed_parent, smoke = TRUE)
  write_tsv(smoke$coverage, file.path(smoke_dir, "coverage.tsv"))
  write_tsv(smoke$results, file.path(smoke_dir, "scdist_results.tsv"))
  writeLines(smoke$warnings, file.path(smoke_dir, "warnings.log"), useBytes = TRUE)
  saveRDS(smoke$fit, file.path(smoke_dir, "scdist_fit.rds"), compress = TRUE)
  if (nrow(smoke$results) != 2L || any(!is.finite(smoke$results$distance_posterior_median))) {
    stop("Real-data smoke test output contract failed")
  }
  yaml::write_yaml(
    list(
      phase_id = "P04", stage = "real_data_smoke", status = "PASS",
      contrast = "C1", clusters = smoke$results$cluster,
      pc_count = 20L, random_effect = "sample_id", figures_written = 0L
    ),
    file.path(smoke_dir, "smoke_status.yaml")
  )
  message("P04 real-data smoke PASS")
  quit(save = "no", status = 0)
}

all_results <- list()
all_coverage <- list()
all_directions <- list()
fits_parent <- list()
formal_warning_rows <- list()

for (i in seq_len(nrow(comparisons))) {
  comparison <- comparisons[i, , drop = FALSE]
  for (cluster_col in c("parent_cell_type", "nested_state")) {
    seed <- if (cluster_col == "parent_cell_type") comparison$seed_parent else comparison$seed_nested
    message("Running ", comparison$contrast, " ", cluster_col, " seed=", seed)
    run <- run_one(comparison, cluster_col, seed, smoke = FALSE)
    out_dir <- file.path(model_root, cluster_col, comparison$contrast)
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    saveRDS(run$fit, file.path(out_dir, "scdist_fit.rds"), compress = TRUE)
    write_tsv(run$results, file.path(out_dir, "scdist_results.tsv"))
    write_tsv(run$coverage, file.path(out_dir, "coverage.tsv"))
    writeLines(run$warnings, file.path(out_dir, "warnings.log"), useBytes = TRUE)
    yaml::write_yaml(
      list(
        contrast = comparison$contrast, hierarchy = cluster_col, seed = as.integer(seed),
        d = 20L, weights = NULL, random_effect = "sample_id",
        monte_carlo_reps = 100000L, eligible_clusters = nrow(run$results),
        skipped_clusters = sum(!run$coverage$eligible_for_scdist), figures_written = 0L
      ),
      file.path(out_dir, "run_metadata.yaml")
    )
    all_results[[paste(comparison$contrast, cluster_col, sep = "__")]] <- run$results
    all_coverage[[paste(comparison$contrast, cluster_col, sep = "__")]] <- run$coverage
    if (length(run$warnings)) {
      formal_warning_rows[[length(formal_warning_rows) + 1L]] <- data.frame(
        contrast = comparison$contrast, hierarchy = cluster_col,
        warning = run$warnings, stringsAsFactors = FALSE
      )
    }
    direction_rows <- lapply(names(run$fit$vals), function(cluster) {
      beta_hat <- as.numeric(run$fit$vals[[cluster]]$beta.hat)
      data.frame(
        contrast = comparison$contrast,
        hierarchy = cluster_col,
        cluster = cluster,
        gene = run$fit$gene.names,
        condition_difference_beta_hat = beta_hat,
        abs_condition_difference = abs(beta_hat),
        stringsAsFactors = FALSE
      )
    })
    all_directions[[paste(comparison$contrast, cluster_col, sep = "__")]] <- do.call(rbind, direction_rows)
    if (cluster_col == "parent_cell_type") fits_parent[[comparison$contrast]] <- run
    rm(run)
    invisible(gc())
  }
}

results_all <- do.call(rbind, all_results)
row.names(results_all) <- NULL
coverage_all <- do.call(rbind, all_coverage)
row.names(coverage_all) <- NULL
directions_all <- do.call(rbind, all_directions)
row.names(directions_all) <- NULL
write_tsv(results_all, file.path(p04_dir, "scdist_results_all.tsv"))
write_tsv(coverage_all, file.path(p04_dir, "cluster_estimability.tsv"))
write_tsv(directions_all, file.path(p04_dir, "gene_direction_beta_hat.tsv.gz"))
warnings_all <- if (length(formal_warning_rows)) do.call(rbind, formal_warning_rows) else data.frame(
  contrast = character(), hierarchy = character(), warning = character()
)
write_tsv(warnings_all, file.path(p04_dir, "formal_warnings.tsv"))

diagnostic_rows <- list()
for (i in seq_len(nrow(comparisons))) {
  contrast <- comparisons$contrast[i]
  parent_res <- results_all[results_all$contrast == contrast & results_all$hierarchy == "parent_cell_type", , drop = FALSE]
  nested_res <- results_all[results_all$contrast == contrast & results_all$hierarchy == "nested_state", , drop = FALSE]
  for (parent in sort(unique(hierarchy$parent_cell_type))) {
    child_labels <- hierarchy$nested_state[hierarchy$parent_cell_type == parent]
    p_row <- parent_res[parent_res$cluster == parent, , drop = FALSE]
    c_rows <- nested_res[nested_res$cluster %in% child_labels, , drop = FALSE]
    multi_child <- length(child_labels) >= 2L
    evaluable <- nrow(p_row) == 1L && nrow(c_rows) > 0L && multi_child
    possible <- evaluable && p_row$BH_FDR < 0.05 && all(c_rows$BH_FDR >= 0.05) &&
      p_row$distance_posterior_median > max(c_rows$distance_posterior_median)
    diagnostic_rows[[length(diagnostic_rows) + 1L]] <- data.frame(
      contrast = contrast,
      parent_cell_type = parent,
      frozen_child_count = length(child_labels),
      estimable_child_count = nrow(c_rows),
      parent_estimable = nrow(p_row) == 1L,
      parent_distance = if (nrow(p_row) == 1L) p_row$distance_posterior_median else NA_real_,
      parent_FDR = if (nrow(p_row) == 1L) p_row$BH_FDR else NA_real_,
      max_child_distance = if (nrow(c_rows)) max(c_rows$distance_posterior_median) else NA_real_,
      median_child_distance = if (nrow(c_rows)) stats::median(c_rows$distance_posterior_median) else NA_real_,
      minimum_child_FDR = if (nrow(c_rows)) min(c_rows$BH_FDR) else NA_real_,
      diagnostic_status = if (!multi_child) "not_informative_single_child" else if (!evaluable) {
        "not_evaluable"
      } else if (possible) {
        "possible_overclustering_parent_significant_children_weaker"
      } else {
        "not_flagged"
      },
      stringsAsFactors = FALSE
    )
  }
}
hierarchy_diagnostics <- do.call(rbind, diagnostic_rows)
write_tsv(hierarchy_diagnostics, file.path(p04_dir, "annotation_hierarchy_diagnostics.tsv"))

feature_rows <- list()
selection_rows <- list()
for (contrast in comparisons$contrast) {
  run <- fits_parent[[contrast]]
  ordering <- order(
    run$results$monte_carlo_p,
    -run$results$distance_posterior_median,
    run$results$cluster
  )
  selected_cluster <- run$results$cluster[ordering[1]]
  selected_component <- which.max(abs(run$fit$vals[[selected_cluster]]$beta))
  dist_gene_object <- scDist::distGenes(
    run$fit, cluster = selected_cluster, num_genes = 5, add_reference_group = TRUE
  )
  if (!inherits(dist_gene_object, "ggplot")) stop("distGenes contract failed in ", contrast)
  feature_console <- utils::capture.output(
    fi <- scDist::featureImportance(
      expr = run$expr_fit,
      meta.data = transform(run$meta_fit, cell_type = as.character(parent_cell_type)),
      scd = run$fit,
      cluster = selected_cluster,
      component = selected_component
    )
  )
  fi_dir <- file.path(model_root, "parent_cell_type", contrast, "feature_importance")
  dir.create(fi_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(feature_console, file.path(fi_dir, "featureImportance_console.log"), useBytes = TRUE)
  fi_table <- data.frame(
    contrast = contrast,
    cluster = selected_cluster,
    component = selected_component,
    gene = names(fi$FI),
    signed_importance = as.numeric(fi$FI),
    abs_importance = abs(as.numeric(fi$FI)),
    gene_p_value = as.numeric(fi$pval),
    gene_BH_FDR = stats::p.adjust(as.numeric(fi$pval), method = "fdr"),
    stringsAsFactors = FALSE
  )
  fi_table$importance_rank <- rank(-fi_table$abs_importance, ties.method = "min")
  write_tsv(fi_table, file.path(fi_dir, "feature_importance.tsv.gz"))
  feature_rows[[contrast]] <- fi_table
  selection_rows[[contrast]] <- data.frame(
    contrast = contrast,
    selected_parent_cluster = selected_cluster,
    selection_raw_p = run$results$monte_carlo_p[ordering[1]],
    selection_distance = run$results$distance_posterior_median[ordering[1]],
    selected_component = selected_component,
    component_beta = run$fit$vals[[selected_cluster]]$beta[selected_component],
    feature_count = nrow(fi_table),
    distGenes_real_call = TRUE,
    featureImportance_real_call = TRUE,
    figure_written = FALSE,
    stringsAsFactors = FALSE
  )
  rm(fi, fi_table, dist_gene_object)
  invisible(gc())
}
write_tsv(do.call(rbind, feature_rows), file.path(p04_dir, "feature_importance_selected_lineages.tsv.gz"))
write_tsv(do.call(rbind, selection_rows), file.path(p04_dir, "feature_importance_selection.tsv"))

package_versions <- data.frame(
  package = c("R", "scDist", "sctransform", "Seurat", "lme4", "lmerTest", "irlba", "ashr"),
  version = c(
    paste(R.version$major, R.version$minor, sep = "."),
    vapply(c("scDist", "sctransform", "Seurat", "lme4", "lmerTest", "irlba", "ashr"), function(x) as.character(utils::packageVersion(x)), character(1))
  ),
  stringsAsFactors = FALSE
)
write_tsv(package_versions, file.path(p04_dir, "package_versions.tsv"))
writeLines(capture.output(sessionInfo()), file.path(p04_dir, "sessionInfo.txt"), useBytes = TRUE)
yaml::write_yaml(
  list(
    phase_id = "P04", stage = "formal", status = "PASS_PENDING_INDEPENDENT_VERIFICATION",
    result_rows = nrow(results_all), coverage_rows = nrow(coverage_all),
    parent_models = sum(results_all$hierarchy == "parent_cell_type"),
    nested_models = sum(results_all$hierarchy == "nested_state"),
    feature_importance_rows = nrow(do.call(rbind, feature_rows)),
    possible_overclustering_flags = sum(grepl("^possible_overclustering", hierarchy_diagnostics$diagnostic_status)),
    figures_written = 0L
  ),
  file.path(p04_dir, "main_run_status.yaml")
)
message("P04 formal run PASS_PENDING_INDEPENDENT_VERIFICATION")
