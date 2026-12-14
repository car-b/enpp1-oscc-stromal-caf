options(stringsAsFactors = FALSE, warn = 1)

conda_prefix <- Sys.getenv("CONDA_PREFIX", unset = "")
if (!nzchar(conda_prefix)) stop("Activate the dedicated P12 Azimuth/scDist environment")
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
  if (length(hit) != 1L) stop("Use exactly one of --mode=smoke, --mode=prepare, --mode=formal")
  mode <- sub("^--mode=", "", hit)
  if (!mode %in% c("smoke", "prepare", "formal")) stop("Unsupported mode: ", mode)
  mode
}

write_tsv <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  con <- if (grepl("\\.gz$", path)) gzfile(path, open = "wt") else path
  on.exit(if (inherits(con, "connection")) close(con), add = TRUE)
  utils::write.table(x, con, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

capture_conditions <- function(expr) {
  warnings_seen <- character()
  messages_seen <- character()
  value <- withCallingHandlers(
    expr,
    warning = function(w) {
      warnings_seen <<- c(warnings_seen, conditionMessage(w))
      invokeRestart("muffleWarning")
    },
    message = function(m) {
      messages_seen <<- c(messages_seen, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  list(value = value, warnings = unique(warnings_seen), messages = messages_seen)
}

script_dir <- dirname(script_path())
project_root <- normalizePath(file.path(script_dir, "..", ".."), winslash = "/", mustWork = TRUE)
data_dir <- file.path(project_root, "公共数据", "05_HNSCC_scRNA_ICI", "GSE200996")
p12_dir <- file.path(project_root, "计算分析结果_严格模板复现版", "P12_ici_validation")
scrna_dir <- file.path(p12_dir, "scRNA_GSE200996")
normalized_dir <- file.path(scrna_dir, "normalized")
model_dir <- file.path(scrna_dir, "models")
smoke_dir <- file.path(p12_dir, "_smoke", "scRNA_GSE200996")
ref_dir <- file.path(
  project_root, "计算分析计划_严格模板复现版", "environment", "P12_runtime",
  "azimuth_pbmc_reference_zenodo_v1_seurat5_compat"
)
dir.create(scrna_dir, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(Azimuth)
  library(scDist)
  library(yaml)
})

if (as.character(utils::packageVersion("scDist")) != "1.1.5") stop("P12 requires scDist 1.1.5")
if (as.character(utils::packageVersion("Azimuth")) != "0.4.6") stop("P12 requires the template-era Azimuth 0.4.6")
if (!all(file.exists(file.path(ref_dir, c("ref.Rds", "idx.annoy"))))) stop("Validated Azimuth PBMC v1 reference is incomplete")

mode <- parse_mode()
seed_azimuth <- 2026081012L
seed_sct <- 2026081013L
seed_scdist <- c(`Pre-Tx` = 2026081014L, `Post-Tx` = 2026081015L)

read_author_metadata <- function() {
  path <- file.path(data_dir, "GSE200996_CD45.tumor.single.cell.meta.data.txt.gz")
  m <- utils::read.delim(gzfile(path), row.names = 1, check.names = FALSE)
  m$cell_id <- rownames(m)
  required <- c("Patient_ID", "Stage", "Cohort", "Path_response", "CellType_ID", "cell_id")
  if (!all(required %in% names(m))) stop("Author CD45 metadata fields are incomplete")
  if (anyDuplicated(m$cell_id)) stop("Author CD45 cell IDs are not unique")
  if (!all(m$Stage %in% c("Pre-Tx", "Post-Tx"))) stop("Unexpected treatment stage")
  if (!all(m$Path_response %in% c("High", "Medium", "Low"))) stop("Unexpected pathologic response")
  patient_response <- stats::aggregate(Path_response ~ Patient_ID, m, function(x) paste(sort(unique(x)), collapse = ";"))
  if (any(grepl(";", patient_response$Path_response, fixed = TRUE))) stop("Pathologic response changes within patient")
  patient_cohort <- stats::aggregate(Cohort ~ Patient_ID, m, function(x) paste(sort(unique(x)), collapse = ";"))
  if (any(grepl(";", patient_cohort$Cohort, fixed = TRUE))) stop("Cohort changes within patient")
  m$response_inference_included <- m$Path_response %in% c("High", "Low")
  m$cohort_sample <- paste(m$Cohort, m$Patient_ID, sep = ":")
  m
}

parse_h5_key <- function(path) {
  b <- basename(path)
  patient <- sub(".*_(P[0-9]+)_(pre|post)-Tx_.*", "\\1", b)
  if (identical(patient, b)) stop("Cannot parse patient from ", b)
  stage <- if (grepl("_pre-Tx_", b, fixed = TRUE)) "Pre-Tx" else if (grepl("_post-Tx_", b, fixed = TRUE)) "Post-Tx" else stop("Cannot parse stage from ", b)
  list(patient = patient, stage = stage)
}

load_counts_for_metadata <- function(selected_meta) {
  if (!nrow(selected_meta)) stop("No selected cells")
  if (anyDuplicated(selected_meta$cell_id)) stop("Selected cell IDs are not unique")
  h5_files <- sort(list.files(data_dir, pattern = "raw_feature_bc_matrix_.*\\.h5$", full.names = TRUE))
  if (length(h5_files) != 25L) stop("Expected 25 GSE200996 raw H5 files, observed ", length(h5_files))
  mats <- list()
  map_rows <- list()
  first_features <- NULL
  for (h5 in h5_files) {
    key <- parse_h5_key(h5)
    sm <- selected_meta[selected_meta$Patient_ID == key$patient & selected_meta$Stage == key$stage, , drop = FALSE]
    if (!nrow(sm)) next
    message("Reading ", basename(h5), " for ", nrow(sm), " retained CD45 cells")
    mat <- Seurat::Read10X_h5(h5, use.names = TRUE, unique.features = TRUE)
    if (is.list(mat)) {
      pick <- if ("Gene Expression" %in% names(mat)) "Gene Expression" else names(mat)[1]
      mat <- mat[[pick]]
    }
    barcode_base <- sub("_P[0-9]+_(Pre|Post)-Tx$", "", sm$cell_id)
    if (any(grepl("_P[0-9]+_(Pre|Post)-Tx$", barcode_base))) stop("Cell ID suffix parsing failed")
    wanted <- paste0(barcode_base, "-1")
    ix <- match(wanted, colnames(mat))
    if (anyNA(ix)) stop("Author metadata barcode absent from ", basename(h5), ": ", sum(is.na(ix)))
    mat <- mat[, ix, drop = FALSE]
    colnames(mat) <- sm$cell_id
    if (is.null(first_features)) {
      first_features <- rownames(mat)
    } else if (!identical(rownames(mat), first_features)) {
      stop("Feature order drift across H5 files")
    }
    mats[[length(mats) + 1L]] <- mat
    map_rows[[length(map_rows) + 1L]] <- data.frame(
      h5_file = basename(h5), patient_id = key$patient, stage = key$stage,
      selected_metadata_cells = nrow(sm), matched_h5_barcodes = length(ix),
      unique_h5_barcodes = length(unique(ix)), stringsAsFactors = FALSE
    )
    rm(mat)
    invisible(gc())
  }
  if (!length(mats)) stop("No H5 matrices were loaded")
  counts <- Reduce(Matrix::cbind2, mats)
  rm(mats)
  invisible(gc())
  if (!setequal(colnames(counts), selected_meta$cell_id)) stop("H5 and metadata cell keys differ")
  counts <- counts[, selected_meta$cell_id, drop = FALSE]
  if (any(Matrix::colSums(counts) <= 0)) stop("Selected CD45 cells include zero-count droplets")
  list(counts = counts, mapping = do.call(rbind, map_rows))
}

run_mapping_and_sct <- function(counts, meta, verbose = TRUE) {
  if (!identical(colnames(counts), meta$cell_id)) stop("Counts/metadata order mismatch before Azimuth")
  rownames(meta) <- meta$cell_id
  query <- Seurat::CreateSeuratObject(counts = counts, assay = "RNA", meta.data = meta)
  set.seed(seed_azimuth)
  az_capture <- capture_conditions(
    Azimuth::RunAzimuth(
      query = query,
      reference = ref_dir,
      annotation.levels = c("celltype.l1", "celltype.l2"),
      verbose = verbose,
      assay = "RNA",
      k.weight = 50,
      n.trees = 20,
      mapping.score.k = 100
    )
  )
  mapped <- az_capture$value
  md <- mapped[[]]
  required_predictions <- c("predicted.celltype.l1", "predicted.celltype.l2")
  if (!all(required_predictions %in% names(md))) stop("Azimuth prediction fields are incomplete")
  if (anyNA(md$predicted.celltype.l2) || any(!nzchar(as.character(md$predicted.celltype.l2)))) stop("Azimuth L2 produced missing labels")
  md$azimuth_celltype_l1 <- as.character(md$predicted.celltype.l1)
  md$azimuth_celltype_l2 <- as.character(md$predicted.celltype.l2)
  md$cell_id <- rownames(md)
  counts_clean <- tryCatch(
    SeuratObject::LayerData(mapped, assay = "RNA", layer = "counts"),
    error = function(e) Seurat::GetAssayData(mapped, assay = "RNA", slot = "counts")
  )
  counts_clean <- counts_clean[, md$cell_id, drop = FALSE]
  rm(query, mapped, counts)
  invisible(gc())
  clean <- Seurat::CreateSeuratObject(counts = counts_clean, assay = "RNA", meta.data = md)
  set.seed(seed_sct)
  sct_capture <- capture_conditions(
    Seurat::SCTransform(
      object = clean,
      assay = "RNA",
      new.assay.name = "SCT_P12",
      vst.flavor = "v1",
      verbose = verbose
    )
  )
  sct <- sct_capture$value
  residuals <- SeuratObject::LayerData(sct, assay = "SCT_P12", layer = "scale.data")
  residuals <- as.matrix(residuals)
  md <- sct[[]]
  md$cell_id <- rownames(md)
  if (!identical(colnames(residuals), md$cell_id)) stop("SCT residual/metadata order mismatch")
  if (nrow(residuals) <= 20L || any(!is.finite(residuals))) stop("Invalid P12 Pearson residual matrix")
  list(
    residuals = residuals,
    metadata = md,
    azimuth_warnings = az_capture$warnings,
    azimuth_messages = az_capture$messages,
    sct_warnings = sct_capture$warnings,
    sct_messages = sct_capture$messages
  )
}

coverage_for_stage <- function(meta_stage, stage) {
  labels <- sort(unique(as.character(meta_stage$azimuth_celltype_l2)))
  rows <- lapply(labels, function(label) {
    x <- meta_stage[meta_stage$azimuth_celltype_l2 == label, , drop = FALSE]
    low <- x[x$Path_response == "Low", , drop = FALSE]
    high <- x[x$Path_response == "High", , drop = FALSE]
    low_patients <- sort(unique(as.character(low$Patient_ID)))
    high_patients <- sort(unique(as.character(high$Patient_ID)))
    all_levels <- sort(unique(as.character(x$cohort_sample)))
    eligible <- nrow(x) > 20L && nrow(low) > 0L && nrow(high) > 0L && length(all_levels) > 1L
    reason <- if (eligible) "eligible" else if (nrow(x) <= 20L) {
      "not_more_than_20_cells_for_fixed_20_pc_pca"
    } else if (!nrow(low)) {
      "no_low_response_cells"
    } else if (!nrow(high)) {
      "no_high_response_cells"
    } else {
      "fewer_than_two_cohort_sample_levels"
    }
    data.frame(
      dataset_id = "GSE200996", stage = stage, cell_type_l2 = label,
      low_cells = nrow(low), high_cells = nrow(high), total_cells = nrow(x),
      low_patients = length(low_patients), high_patients = length(high_patients),
      total_patients = length(unique(x$Patient_ID)), cohorts = length(unique(x$Cohort)),
      cohort_sample_levels = length(all_levels),
      low_patient_ids = paste(low_patients, collapse = ";"),
      high_patient_ids = paste(high_patients, collapse = ";"),
      eligible_for_scdist = eligible, eligibility_reason = reason,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

run_stage_scdist <- function(residuals, meta, stage, smoke = FALSE) {
  ix <- meta$Stage == stage & meta$Path_response %in% c("Low", "High")
  expr <- residuals[, ix, drop = FALSE]
  md <- meta[ix, , drop = FALSE]
  md$condition <- factor(md$Path_response, levels = c("Low", "High"))
  md$cohort_sample <- factor(md$cohort_sample)
  md$azimuth_celltype_l2 <- as.character(md$azimuth_celltype_l2)
  coverage <- coverage_for_stage(md, stage)
  eligible <- coverage$cell_type_l2[coverage$eligible_for_scdist]
  if (smoke) {
    if (!length(eligible)) stop("No real-data post-Tx L2 lineage is eligible in smoke test")
    eligible <- coverage$cell_type_l2[order(-coverage$total_cells, coverage$cell_type_l2)][1]
  }
  if (!length(eligible)) stop("No eligible Azimuth L2 cell types for ", stage)
  keep <- md$azimuth_celltype_l2 %in% eligible
  expr_fit <- expr[, keep, drop = FALSE]
  meta_fit <- md[keep, , drop = FALSE]
  meta_fit$azimuth_celltype_l2 <- factor(meta_fit$azimuth_celltype_l2, levels = sort(eligible))
  set.seed(if (smoke) 2026081016L else unname(seed_scdist[stage]))
  fit_capture <- capture_conditions(
    scDist::scDist(
      normalized_counts = expr_fit,
      meta.data = meta_fit,
      fixed.effects = "condition",
      random.effects = "cohort_sample",
      clusters = "azimuth_celltype_l2",
      d = 20,
      truncate = FALSE,
      min.count.per.cell = 20,
      weights = NULL
    )
  )
  fit <- fit_capture$value
  if (!setequal(names(fit$vals), eligible)) stop("scDist fitted clusters differ from frozen eligibility")
  results <- data.frame(cell_type_l2 = rownames(fit$results), fit$results, row.names = NULL, check.names = FALSE)
  names(results)[names(results) == "Dist."] <- "distance_posterior_median"
  names(results)[names(results) == "95% CI (low)"] <- "distance_ci95_low"
  names(results)[names(results) == "95% CI (upper)"] <- "distance_ci95_high"
  names(results)[names(results) == "p.val"] <- "monte_carlo_p"
  results$dataset_id <- "GSE200996"
  results$stage <- stage
  results$comparison <- "High_pathologic_response_minus_Low_pathologic_response"
  results$BH_FDR_diagnostic <- stats::p.adjust(results$monte_carlo_p, method = "fdr")
  results$biology_effect_rank <- rank(-results$distance_posterior_median, ties.method = "min")
  results$raw_p_rank <- rank(results$monte_carlo_p, ties.method = "min")
  results <- merge(results, coverage, by = c("dataset_id", "stage", "cell_type_l2"), all.x = TRUE, sort = FALSE)
  results <- results[match(names(fit$vals), results$cell_type_l2), , drop = FALSE]
  list(
    fit = fit, results = results, coverage = coverage, expr_fit = expr_fit,
    meta_fit = meta_fit, warnings = fit_capture$warnings, messages = fit_capture$messages
  )
}

author_meta <- read_author_metadata()

if (mode == "smoke") {
  dir.create(smoke_dir, recursive = TRUE, showWarnings = FALSE)
  candidates <- author_meta[author_meta$Stage == "Post-Tx" & author_meta$response_inference_included, , drop = FALSE]
  set.seed(2026081011L)
  by_patient <- split(candidates, candidates$Patient_ID)
  smoke_meta <- do.call(rbind, lapply(by_patient, function(x) x[sample.int(nrow(x), min(100L, nrow(x))), , drop = FALSE]))
  smoke_meta <- smoke_meta[order(smoke_meta$cell_id), , drop = FALSE]
  loaded <- load_counts_for_metadata(smoke_meta)
  mapped <- run_mapping_and_sct(loaded$counts, smoke_meta, verbose = TRUE)
  smoke <- run_stage_scdist(mapped$residuals, mapped$metadata, "Post-Tx", smoke = TRUE)
  write_tsv(loaded$mapping, file.path(smoke_dir, "barcode_mapping.tsv"))
  write_tsv(mapped$metadata, file.path(smoke_dir, "mapped_cell_metadata.tsv.gz"))
  write_tsv(smoke$coverage, file.path(smoke_dir, "azimuth_l2_estimability.tsv"))
  write_tsv(smoke$results, file.path(smoke_dir, "scdist_results.tsv"))
  writeLines(mapped$azimuth_warnings, file.path(smoke_dir, "azimuth_warnings.log"), useBytes = TRUE)
  writeLines(mapped$sct_warnings, file.path(smoke_dir, "sct_warnings.log"), useBytes = TRUE)
  writeLines(smoke$warnings, file.path(smoke_dir, "scdist_warnings.log"), useBytes = TRUE)
  saveRDS(smoke$fit, file.path(smoke_dir, "scdist_fit.rds"), compress = TRUE)
  if (nrow(smoke$results) != 1L || any(!is.finite(smoke$results$distance_posterior_median))) stop("P12 real-data smoke output failed")
  yaml::write_yaml(
    list(
      phase_id = "P12", stage = "real_data_smoke", status = "PASS",
      cells = nrow(mapped$metadata), azimuth_l2_lineages = length(unique(mapped$metadata$azimuth_celltype_l2)),
      tested_lineage = smoke$results$cell_type_l2, pc_count = 20L,
      fixed_effect = "High vs Low", random_effect = "Cohort:Patient_ID combined nested key",
      figures_written = 0L
    ),
    file.path(smoke_dir, "smoke_status.yaml")
  )
  message("P12 GSE200996 real-data smoke PASS")
  quit(save = "no", status = 0)
}

if (mode == "prepare") {
  dir.create(normalized_dir, recursive = TRUE, showWarnings = FALSE)
  included <- author_meta[author_meta$response_inference_included, , drop = FALSE]
  included <- included[order(included$cell_id), , drop = FALSE]
  excluded <- author_meta[!author_meta$response_inference_included, , drop = FALSE]
  loaded <- load_counts_for_metadata(included)
  raw_feature_count <- nrow(loaded$counts)
  mapped <- run_mapping_and_sct(loaded$counts, included, verbose = TRUE)
  loaded$counts <- NULL
  invisible(gc())
  saveRDS(mapped$residuals, file.path(normalized_dir, "sct_pearson_residuals.rds"), compress = TRUE)
  saveRDS(mapped$metadata, file.path(normalized_dir, "cell_metadata.rds"), compress = TRUE)
  write_tsv(mapped$metadata, file.path(scrna_dir, "mapped_cell_metadata.tsv.gz"))
  write_tsv(loaded$mapping, file.path(scrna_dir, "barcode_mapping.tsv"))
  label_counts <- stats::aggregate(
    cell_id ~ Stage + Path_response + azimuth_celltype_l1 + azimuth_celltype_l2,
    mapped$metadata, length
  )
  names(label_counts)[names(label_counts) == "cell_id"] <- "cells"
  write_tsv(label_counts, file.path(scrna_dir, "azimuth_label_counts.tsv"))
  write_tsv(
    data.frame(
      exclusion = c("Medium pathologic response excluded from forced binary response inference", "High/Low retained for pre-Tx and post-Tx separate models"),
      cells = c(nrow(excluded), nrow(included)),
      patients = c(length(unique(excluded$Patient_ID)), length(unique(included$Patient_ID))),
      disposition = c("excluded", "included"), stringsAsFactors = FALSE
    ),
    file.path(scrna_dir, "response_inclusion_ledger.tsv")
  )
  write_tsv(
    data.frame(
      source_cells = nrow(author_meta), included_cells = nrow(included), excluded_medium_cells = nrow(excluded),
      included_patients = length(unique(included$Patient_ID)), pre_cells = sum(included$Stage == "Pre-Tx"),
      post_cells = sum(included$Stage == "Post-Tx"), raw_features = raw_feature_count,
      residual_features = nrow(mapped$residuals), residual_cells = ncol(mapped$residuals),
      all_residuals_finite = all(is.finite(mapped$residuals)),
      azimuth_seed = seed_azimuth, sct_seed = seed_sct, stringsAsFactors = FALSE
    ),
    file.path(normalized_dir, "normalization_contract.tsv")
  )
  write_tsv(
    data.frame(feature_rank = seq_len(nrow(mapped$residuals)), feature = rownames(mapped$residuals)),
    file.path(normalized_dir, "sct_residual_features.tsv")
  )
  writeLines(mapped$azimuth_warnings, file.path(scrna_dir, "azimuth_warnings.log"), useBytes = TRUE)
  writeLines(mapped$azimuth_messages, file.path(scrna_dir, "azimuth_messages.log"), useBytes = TRUE)
  writeLines(mapped$sct_warnings, file.path(scrna_dir, "sct_warnings.log"), useBytes = TRUE)
  writeLines(mapped$sct_messages, file.path(scrna_dir, "sct_messages.log"), useBytes = TRUE)
  yaml::write_yaml(
    list(
      phase_id = "P12", stage = "GSE200996_prepare", status = "PASS",
      input_cd45_cells = nrow(author_meta), included_high_low_cells = nrow(included),
      excluded_medium_cells = nrow(excluded), residual_genes = nrow(mapped$residuals),
      residual_cells = ncol(mapped$residuals), annotation = "Azimuth PBMC v1 celltype.l2",
      normalization = "Seurat::SCTransform vst.flavor=v1 Pearson residuals; other arguments package defaults",
      figures_written = 0L
    ),
    file.path(scrna_dir, "prepare_status.yaml")
  )
  message("P12 GSE200996 prepare PASS")
  quit(save = "no", status = 0)
}

prepare_status <- yaml::read_yaml(file.path(scrna_dir, "prepare_status.yaml"))
if (prepare_status$status != "PASS") stop("P12 GSE200996 prepare stage is not ready")
residuals <- readRDS(file.path(normalized_dir, "sct_pearson_residuals.rds"))
mapped_meta <- readRDS(file.path(normalized_dir, "cell_metadata.rds"))
if (!identical(colnames(residuals), rownames(mapped_meta))) stop("Stored residual/metadata order mismatch")

all_results <- list()
all_coverage <- list()
all_directions <- list()
all_signatures <- list()
selection_rows <- list()
warning_rows <- list()

for (stage in c("Pre-Tx", "Post-Tx")) {
  message("Running formal GSE200996 scDist for ", stage)
  run <- run_stage_scdist(residuals, mapped_meta, stage, smoke = FALSE)
  stage_slug <- gsub("-", "_", stage)
  out <- file.path(model_dir, stage_slug)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  saveRDS(run$fit, file.path(out, "scdist_fit.rds"), compress = TRUE)
  write_tsv(run$results, file.path(out, "scdist_results.tsv"))
  write_tsv(run$coverage, file.path(out, "azimuth_l2_estimability.tsv"))
  writeLines(run$warnings, file.path(out, "scdist_warnings.log"), useBytes = TRUE)
  writeLines(run$messages, file.path(out, "scdist_messages.log"), useBytes = TRUE)
  all_results[[stage]] <- run$results
  all_coverage[[stage]] <- run$coverage
  direction_rows <- lapply(names(run$fit$vals), function(cluster) {
    data.frame(
      dataset_id = "GSE200996", stage = stage, cell_type_l2 = cluster,
      gene = run$fit$gene.names,
      high_minus_low_beta_hat = as.numeric(run$fit$vals[[cluster]]$beta.hat),
      abs_high_minus_low_beta_hat = abs(as.numeric(run$fit$vals[[cluster]]$beta.hat)),
      stringsAsFactors = FALSE
    )
  })
  all_directions[[stage]] <- do.call(rbind, direction_rows)
  ordering <- order(run$results$monte_carlo_p, -run$results$distance_posterior_median, run$results$cell_type_l2)
  selected <- run$results$cell_type_l2[ordering[1]]
  component <- which.max(abs(run$fit$vals[[selected]]$beta))
  feature_console <- utils::capture.output(
    fi <- scDist::featureImportance(
      expr = run$expr_fit,
      meta.data = transform(run$meta_fit, cell_type = as.character(azimuth_celltype_l2)),
      scd = run$fit,
      cluster = selected,
      component = component
    )
  )
  writeLines(feature_console, file.path(out, "featureImportance_console.log"), useBytes = TRUE)
  sig <- data.frame(
    dataset_id = "GSE200996", stage = stage, comparison = "High_minus_Low_pathologic_response",
    selected_cell_type_l2 = selected, component = component,
    gene = names(fi$FI), signed_importance = as.numeric(fi$FI),
    abs_importance = abs(as.numeric(fi$FI)), gene_p_value = as.numeric(fi$pval),
    gene_BH_FDR_diagnostic = stats::p.adjust(as.numeric(fi$pval), method = "fdr"),
    biology_importance_rank = rank(-abs(as.numeric(fi$FI)), ties.method = "min"),
    stringsAsFactors = FALSE
  )
  write_tsv(sig, file.path(out, "differential_signature.tsv.gz"))
  all_signatures[[stage]] <- sig
  selection_rows[[stage]] <- data.frame(
    dataset_id = "GSE200996", stage = stage, selected_cell_type_l2 = selected,
    selection_raw_p = run$results$monte_carlo_p[ordering[1]],
    selection_distance = run$results$distance_posterior_median[ordering[1]],
    selection_BH_FDR_diagnostic = run$results$BH_FDR_diagnostic[ordering[1]],
    selected_component = component,
    component_condition_beta = run$fit$vals[[selected]]$beta[component],
    signature_genes = nrow(sig), classifier_trained = FALSE, figure_written = FALSE,
    stringsAsFactors = FALSE
  )
  if (length(run$warnings)) {
    warning_rows[[stage]] <- data.frame(stage = stage, warning = run$warnings, stringsAsFactors = FALSE)
  }
  yaml::write_yaml(
    list(
      dataset_id = "GSE200996", stage = stage, status = "PASS_PENDING_INDEPENDENT_VERIFICATION",
      comparison = "High minus Low pathologic response", pc_count = 20L, weights = NULL,
      fixed_effect = "condition", random_effect = "cohort_sample = Cohort:Patient_ID",
      monte_carlo_reps = 100000L, eligible_l2_lineages = nrow(run$results),
      skipped_l2_lineages = sum(!run$coverage$eligible_for_scdist),
      selected_signature_lineage = selected, feature_importance_genes = nrow(sig), figures_written = 0L
    ),
    file.path(out, "run_metadata.yaml")
  )
  rm(run, fi, sig)
  invisible(gc())
}

results_all <- do.call(rbind, all_results)
row.names(results_all) <- NULL
coverage_all <- do.call(rbind, all_coverage)
row.names(coverage_all) <- NULL
directions_all <- do.call(rbind, all_directions)
row.names(directions_all) <- NULL
signatures_all <- do.call(rbind, all_signatures)
row.names(signatures_all) <- NULL
selection_all <- do.call(rbind, selection_rows)
row.names(selection_all) <- NULL
warnings_all <- if (length(warning_rows)) do.call(rbind, warning_rows) else data.frame(stage = character(), warning = character())

write_tsv(results_all, file.path(scrna_dir, "scdist_results_all.tsv"))
write_tsv(coverage_all, file.path(scrna_dir, "azimuth_l2_estimability_all.tsv"))
write_tsv(directions_all, file.path(scrna_dir, "gene_direction_beta_hat.tsv.gz"))
write_tsv(signatures_all, file.path(scrna_dir, "differential_signatures_selected_lineages.tsv.gz"))
write_tsv(selection_all, file.path(scrna_dir, "feature_importance_selection.tsv"))
write_tsv(warnings_all, file.path(scrna_dir, "formal_warnings.tsv"))

packages <- c("R", "Azimuth", "Seurat", "SeuratObject", "sctransform", "glmGamPoi", "scDist", "lme4", "lmerTest", "ashr", "irlba")
versions <- c(
  paste(R.version$major, R.version$minor, sep = "."),
  vapply(packages[-1], function(x) as.character(utils::packageVersion(x)), character(1))
)
write_tsv(data.frame(package = packages, version = versions), file.path(scrna_dir, "package_versions.tsv"))
writeLines(capture.output(sessionInfo()), file.path(scrna_dir, "sessionInfo.txt"), useBytes = TRUE)

yaml::write_yaml(
  list(
    phase_id = "P12", stage = "GSE200996_formal", status = "PASS_PENDING_INDEPENDENT_VERIFICATION",
    stages = c("Pre-Tx", "Post-Tx"), scdist_result_rows = nrow(results_all),
    estimability_rows = nrow(coverage_all), feature_importance_calls = nrow(selection_all),
    differential_signature_rows = nrow(signatures_all), classifier_trained = FALSE,
    medium_response_forced_binary = FALSE, figures_written = 0L
  ),
  file.path(scrna_dir, "formal_status.yaml")
)
message("P12 GSE200996 formal PASS_PENDING_INDEPENDENT_VERIFICATION")
