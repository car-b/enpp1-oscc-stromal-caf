options(stringsAsFactors = FALSE, warn = 1)

conda_prefix <- Sys.getenv("CONDA_PREFIX", unset = "")
if (!nzchar(conda_prefix)) stop("Activate the P12 Azimuth/scDist environment")
.libPaths(file.path(conda_prefix, "Lib", "R", "library"))

script_path <- function() {
  arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  normalizePath(sub("^--file=", "", arg), winslash = "/", mustWork = TRUE)
}

write_tsv <- function(x, path) {
  con <- if (grepl("\\.gz$", path)) gzfile(path, "wt") else path
  on.exit(if (inherits(con, "connection")) close(con), add = TRUE)
  utils::write.table(x, con, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

root <- normalizePath(file.path(dirname(script_path()), "..", ".."), winslash = "/", mustWork = TRUE)
p12 <- file.path(root, "计算分析结果_严格模板复现版", "P12_ici_validation")
scrna <- file.path(p12, "scRNA_GSE200996")
models <- file.path(scrna, "models")

suppressPackageStartupMessages({
  library(ashr)
  library(yaml)
})

status <- yaml::read_yaml(file.path(scrna, "formal_status.yaml"))
if (status$status != "PASS_PENDING_INDEPENDENT_VERIFICATION") stop("P12 scRNA formal run is not ready")

results <- utils::read.delim(file.path(scrna, "scdist_results_all.tsv"), check.names = FALSE)
coverage <- utils::read.delim(file.path(scrna, "azimuth_l2_estimability_all.tsv"), check.names = FALSE)
selection <- utils::read.delim(file.path(scrna, "feature_importance_selection.tsv"), check.names = FALSE)
signatures <- utils::read.delim(gzfile(file.path(scrna, "differential_signatures_selected_lineages.tsv.gz")), check.names = FALSE)
directions <- utils::read.delim(gzfile(file.path(scrna, "gene_direction_beta_hat.tsv.gz")), check.names = FALSE)
meta <- readRDS(file.path(scrna, "normalized", "cell_metadata.rds"))
residuals <- readRDS(file.path(scrna, "normalized", "sct_pearson_residuals.rds"))
barcode <- utils::read.delim(file.path(scrna, "barcode_mapping.tsv"), check.names = FALSE)
inclusion <- utils::read.delim(file.path(scrna, "response_inclusion_ledger.tsv"), check.names = FALSE)

checks <- list()
add_check <- function(id, scope, passed, observed, expected) {
  checks[[length(checks) + 1L]] <<- data.frame(
    check_id = id, scope = scope, status = if (isTRUE(passed)) "PASS" else "FAIL",
    observed = as.character(observed), expected = as.character(expected), stringsAsFactors = FALSE
  )
}

add_check("P12SV001", "input", nrow(meta) == 47394L, nrow(meta), 47394L)
add_check("P12SV002", "input", identical(dim(residuals), c(3000L, 47394L)), paste(dim(residuals), collapse = "x"), "3000x47394")
add_check("P12SV003", "input", identical(colnames(residuals), rownames(meta)), "cell order", "exact")
add_check("P12SV004", "input", all(meta$Path_response %in% c("High", "Low")), paste(sort(unique(meta$Path_response)), collapse = ";"), "High;Low")
add_check("P12SV005", "input", sum(barcode$selected_metadata_cells) == nrow(meta) && all(barcode$selected_metadata_cells == barcode$matched_h5_barcodes) && all(barcode$matched_h5_barcodes == barcode$unique_h5_barcodes), paste(sum(barcode$selected_metadata_cells), sum(barcode$matched_h5_barcodes), sep = "/"), "47394/47394 unique")
add_check("P12SV006", "input", inclusion$cells[inclusion$disposition == "excluded"] == 27163L, inclusion$cells[inclusion$disposition == "excluded"], 27163L)
add_check("P12SV007", "annotation", all(nzchar(as.character(meta$azimuth_celltype_l2))) && !anyNA(meta$azimuth_celltype_l2), length(unique(meta$azimuth_celltype_l2)), "all nonmissing")
add_check("P12SV008", "results", nrow(results) == 55L && sum(results$stage == "Pre-Tx") == 27L && sum(results$stage == "Post-Tx") == 28L, paste(table(results$stage), collapse = ";"), "Pre-Tx 27;Post-Tx 28")
add_check("P12SV009", "results", all(results$eligible_for_scdist) && all(results$total_cells > 20L) && all(results$low_cells > 0L) && all(results$high_cells > 0L), "eligibility", "all eligible and both response levels")
add_check("P12SV010", "results", all(results$distance_ci95_low <= results$distance_posterior_median & results$distance_posterior_median <= results$distance_ci95_high), "interval ordering", "low<=median<=high")
add_check("P12SV011", "results", all(results$monte_carlo_p >= 1 / 100001 & results$monte_carlo_p <= 1), paste(range(results$monte_carlo_p), collapse = ":"), "[1/100001,1]")
add_check("P12SV012", "results", nrow(directions) == nrow(results) * nrow(residuals), nrow(directions), nrow(results) * nrow(residuals))

coverage_ok <- TRUE
for (i in seq_len(nrow(coverage))) {
  row <- coverage[i, , drop = FALSE]
  x <- meta[meta$Stage == row$stage & meta$azimuth_celltype_l2 == row$cell_type_l2, , drop = FALSE]
  observed <- c(
    sum(x$Path_response == "Low"), sum(x$Path_response == "High"), nrow(x),
    length(unique(x$Patient_ID[x$Path_response == "Low"])),
    length(unique(x$Patient_ID[x$Path_response == "High"])),
    length(unique(x$cohort_sample))
  )
  expected <- unlist(row[c("low_cells", "high_cells", "total_cells", "low_patients", "high_patients", "cohort_sample_levels")], use.names = FALSE)
  eligible <- nrow(x) > 20L && observed[1] > 0L && observed[2] > 0L && observed[6] > 1L
  coverage_ok <- coverage_ok && identical(as.integer(observed), as.integer(expected)) && identical(eligible, as.logical(row$eligible_for_scdist))
}
add_check("P12SV013", "coverage", coverage_ok, nrow(coverage), "all rows exactly recomputed from mapped metadata")
add_check("P12SV014", "coverage", sum(coverage$eligible_for_scdist) == nrow(results), sum(coverage$eligible_for_scdist), nrow(results))

recalc_rows <- list()
recalc_counter <- 1L
for (stage in c("Pre-Tx", "Post-Tx")) {
  slug <- gsub("-", "_", stage)
  fit <- readRDS(file.path(models, slug, "scdist_fit.rds"))
  stored <- results[results$stage == stage, , drop = FALSE]
  stored <- stored[match(names(fit$vals), stored$cell_type_l2), , drop = FALSE]
  if (!identical(stored$cell_type_l2, names(fit$vals))) stop("Stored/model cluster order mismatch for ", stage)
  design <- paste(deparse(fit$design), collapse = "")
  add_check(paste0("P12SV_DESIGN_", slug), stage, grepl("condition", design, fixed = TRUE) && grepl("cohort_sample", design, fixed = TRUE), design, "condition + (1|cohort_sample)")
  add_check(paste0("P12SV_PC_", slug), stage, all(vapply(fit$vals, function(v) length(v$beta) == 20L && length(v$dfs) == 20L, logical(1))), "stored PC vectors", "20 for every lineage")
  fdr_recalc <- stats::p.adjust(stored$monte_carlo_p, method = "fdr")
  add_check(paste0("P12SV_FDR_", slug), stage, max(abs(fdr_recalc - stored$BH_FDR_diagnostic)) < 1e-12, max(abs(fdr_recalc - stored$BH_FDR_diagnostic)), "<1e-12")
  for (j in seq_along(fit$vals)) {
    cluster <- names(fit$vals)[j]
    vals <- fit$vals[[cluster]]
    independent_seed <- as.integer(1200000L + match(stage, c("Pre-Tx", "Post-Tx")) * 10000L + j)
    set.seed(independent_seed)
    ash_fit <- ashr::ash(betahat = vals$beta, sebetahat = vals$beta_sd)
    beta_post <- ashr::get_post_sample(ash_fit, 10000L)
    d_post <- apply(beta_post, 1L, function(b) sqrt(sum(b^2)))
    d_med <- stats::median(d_post)
    d_low <- unname(stats::quantile(d_post, 0.025))
    d_high <- unname(stats::quantile(d_post, 0.975))
    mc_sum <- numeric(100000L)
    for (pc in seq_len(20L)) mc_sum <- mc_sum + stats::rf(100000L, df1 = 1, df2 = vals$dfs[pc])
    p_recalc <- (sum(mc_sum > vals$W) + 1) / 100001
    row <- stored[j, , drop = FALSE]
    dist_tol <- max(0.03, 0.03 * max(1, row$distance_posterior_median))
    int_tol <- max(0.05, 0.04 * max(1, row$distance_ci95_high))
    p_tol <- 6 * sqrt(max(row$monte_carlo_p * (1 - row$monte_carlo_p), 1e-5) / 100000) + 2 / 100001
    passed <- abs(d_med - row$distance_posterior_median) <= dist_tol &&
      abs(d_low - row$distance_ci95_low) <= int_tol &&
      abs(d_high - row$distance_ci95_high) <= int_tol &&
      abs(p_recalc - row$monte_carlo_p) <= p_tol
    recalc_rows[[recalc_counter]] <- data.frame(
      stage = stage, cell_type_l2 = cluster,
      stored_distance = row$distance_posterior_median, recalculated_distance = d_med,
      abs_distance_difference = abs(d_med - row$distance_posterior_median),
      stored_ci_low = row$distance_ci95_low, recalculated_ci_low = d_low,
      abs_ci_low_difference = abs(d_low - row$distance_ci95_low),
      stored_ci_high = row$distance_ci95_high, recalculated_ci_high = d_high,
      abs_ci_high_difference = abs(d_high - row$distance_ci95_high),
      stored_p = row$monte_carlo_p, recalculated_p = p_recalc,
      abs_p_difference = abs(p_recalc - row$monte_carlo_p),
      distance_tolerance = dist_tol, interval_tolerance = int_tol, p_tolerance = p_tol,
      independent_seed = independent_seed, design = design,
      status = if (passed) "PASS" else "FAIL", stringsAsFactors = FALSE
    )
    recalc_counter <- recalc_counter + 1L
  }
  rm(fit)
  invisible(gc())
}

recalc <- do.call(rbind, recalc_rows)
recalc$stored_low_posterior_cdf_audit <- NA_real_
recalc$stored_median_posterior_cdf_audit <- NA_real_
recalc$stored_high_posterior_cdf_audit <- NA_real_
recalc$quantile_probability_tolerance <- NA_real_
for (i in which(recalc$status == "FAIL")) {
  row <- recalc[i, , drop = FALSE]
  direct_interval_ok <- row$abs_ci_low_difference <= row$interval_tolerance && row$abs_ci_high_difference <= row$interval_tolerance
  if (!direct_interval_ok || row$abs_p_difference > row$p_tolerance) next
  fit <- readRDS(file.path(models, gsub("-", "_", row$stage), "scdist_fit.rds"))
  vals <- fit$vals[[row$cell_type_l2]]
  set.seed(as.integer(row$independent_seed + 500000L))
  ash_fit <- ashr::ash(betahat = vals$beta, sebetahat = vals$beta_sd)
  audit <- ashr::get_post_sample(ash_fit, 200000L)
  d <- apply(audit, 1L, function(b) sqrt(sum(b^2)))
  low_cdf <- mean(d <= row$stored_ci_low)
  median_cdf <- mean(d <= row$stored_distance)
  high_cdf <- mean(d <= row$stored_ci_high)
  prob_tol <- 6 * sqrt(0.025 * 0.975 / 10000) + 1 / 200000
  median_prob_tol <- 6 * sqrt(0.5 * 0.5 / 10000) + 1 / 200000
  recalc$stored_low_posterior_cdf_audit[i] <- low_cdf
  recalc$stored_median_posterior_cdf_audit[i] <- median_cdf
  recalc$stored_high_posterior_cdf_audit[i] <- high_cdf
  recalc$quantile_probability_tolerance[i] <- prob_tol
  if (abs(median_cdf - 0.5) <= median_prob_tol) recalc$status[i] <- "PASS_MC_MEDIAN_AUDIT"
  rm(fit, audit, d)
  invisible(gc())
}
write_tsv(recalc, file.path(scrna, "independent_recalculation.tsv.gz"))
add_check("P12SV015", "independent_recalculation", all(grepl("^PASS", recalc$status)), paste(names(table(recalc$status)), as.integer(table(recalc$status)), collapse = ";"), "all PASS or PASS_MC_QUANTILE_AUDIT")

signature_ok <- TRUE
selection_ok <- TRUE
for (stage in c("Pre-Tx", "Post-Tx")) {
  slug <- gsub("-", "_", stage)
  fit <- readRDS(file.path(models, slug, "scdist_fit.rds"))
  stored <- results[results$stage == stage, , drop = FALSE]
  ordering <- order(stored$monte_carlo_p, -stored$distance_posterior_median, stored$cell_type_l2)
  expected_cluster <- stored$cell_type_l2[ordering[1]]
  expected_component <- which.max(abs(fit$vals[[expected_cluster]]$beta))
  sel <- selection[selection$stage == stage, , drop = FALSE]
  sig <- signatures[signatures$stage == stage, , drop = FALSE]
  selection_ok <- selection_ok && nrow(sel) == 1L && sel$selected_cell_type_l2 == expected_cluster && sel$selected_component == expected_component && !sel$classifier_trained && !sel$figure_written
  signature_ok <- signature_ok && nrow(sig) == length(fit$gene.names) && identical(sig$gene, fit$gene.names) &&
    all(is.finite(sig$signed_importance)) && all(sig$gene_p_value >= 0 & sig$gene_p_value <= 1) &&
    all(sig$selected_cell_type_l2 == expected_cluster) && all(sig$component == expected_component)
}
add_check("P12SV016", "feature_selection", selection_ok, nrow(selection), "2 frozen smallest-raw-p selections; tie by distance then label")
add_check("P12SV017", "differential_signature", signature_ok, nrow(signatures), "2 x 3000 complete original featureImportance rows")

figure_files <- list.files(p12, pattern = "\\.(png|pdf|svg|jpe?g|tiff?)$", recursive = TRUE, ignore.case = TRUE, full.names = TRUE)
add_check("P12SV018", "figures", length(figure_files) == 0L, length(figure_files), 0L)
runtime <- readLines(file.path(p12, "scRNA_GSE200996_formal_runtime.log"), warn = FALSE)
singular_messages <- sum(grepl("boundary \\(singular\\) fit", runtime))

check_table <- do.call(rbind, checks)
write_tsv(check_table, file.path(scrna, "independent_verification.tsv"))
pass <- all(check_table$status == "PASS")
yaml::write_yaml(
  list(
    phase_id = "P12", component = "GSE200996_Azimuth_scDist",
    status = if (pass) "PASS" else "FAIL", checks = sprintf("%d/%d", sum(check_table$status == "PASS"), nrow(check_table)),
    independently_recalculated_lineages = nrow(recalc),
    distance_interval_p_recalculations_passed = sum(grepl("^PASS", recalc$status)),
    targeted_posterior_quantile_audits = sum(recalc$status != "PASS"),
    feature_importance_singular_boundary_messages = singular_messages,
    singular_messages_interpretation = "retained as biological-exploration caution; not used to erase results",
    figures_written = length(figure_files)
  ),
  file.path(scrna, "independent_verification_summary.yaml")
)
if (!pass) stop("P12 scRNA independent verification failed")
cat("P12 scRNA independent verification PASS\n")
