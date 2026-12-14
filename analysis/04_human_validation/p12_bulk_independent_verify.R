options(stringsAsFactors = FALSE, warn = 1)

script_path <- function() {
  arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  normalizePath(sub("^--file=", "", arg), winslash = "/", mustWork = TRUE)
}

write_tsv <- function(x, path) {
  data.table::fwrite(x, path, sep = "\t", quote = FALSE, na = "NA")
}

same_numeric <- function(x, y, tol = 1e-10) {
  same_na <- is.na(x) == is.na(y)
  all(same_na) && all(abs(x[!is.na(x)] - y[!is.na(y)]) <= tol)
}

root <- normalizePath(file.path(dirname(script_path()), "..", ".."), winslash = "/", mustWork = TRUE)
p12 <- file.path(root, "计算分析结果_严格模板复现版", "P12_ici_validation")
bulk <- file.path(p12, "bulk")

suppressPackageStartupMessages({
  library(data.table)
  library(survival)
  library(meta)
  library(yaml)
})

status <- yaml::read_yaml(file.path(bulk, "bulk_model_status.yaml"))
if (status$status != "PASS_PENDING_INDEPENDENT_VERIFICATION") stop("P12 bulk models are not ready")

scores <- as.data.table(utils::read.delim(gzfile(file.path(bulk, "ssgsea_scores_all.tsv.gz")), check.names = FALSE))
dat <- as.data.table(utils::read.delim(gzfile(file.path(bulk, "patient_signature_endpoint_long.tsv.gz")), check.names = FALSE))
glm_stored <- fread(file.path(bulk, "response_glm_by_cohort.tsv"), sep = "\t")
surv_stored <- fread(file.path(bulk, "GSE159067", "survival_median_split_logrank.tsv"), sep = "\t")
meta_stored <- fread(file.path(bulk, "stratified_meta_results.tsv"), sep = "\t")
manifest <- fread(file.path(bulk, "frozen_signature_manifest.tsv"), sep = "\t")
coverage <- fread(file.path(bulk, "coverage_P08_reconciliation.tsv"), sep = "\t")

checks <- list()
add_check <- function(id, scope, passed, observed, expected) {
  checks[[length(checks) + 1L]] <<- data.frame(
    check_id = id, scope = scope, status = if (isTRUE(passed)) "PASS" else "FAIL",
    observed = as.character(observed), expected = as.character(expected), stringsAsFactors = FALSE
  )
}

add_check("P12BV001", "signature_freeze", nrow(manifest) == 71L && !anyDuplicated(manifest$signature_id), nrow(manifest), "71 unique frozen signatures")
add_check("P12BV002", "coverage", nrow(coverage) == 142L && all(coverage$`_merge` == "both") && all(coverage$frozen_count_match) && all(coverage$count_match) && all(coverage$coverage_match) && all(coverage$gate_match), nrow(coverage), "142 exact P08 reconciliations")
add_check("P12BV003", "scores", nrow(scores) == 32447L && uniqueN(scores, by = c("dataset_id", "sample_id", "signature_id")) == nrow(scores), nrow(scores), "(102+355)*71 unique")
add_check("P12BV004", "endpoints", uniqueN(dat, by = c("dataset_id", "sample_id", "signature_id")) == nrow(dat), nrow(dat), "one patient per signature endpoint")
add_check("P12BV005", "endpoints", uniqueN(dat[dataset_id == "GSE159067"], by = "sample_id") == 102L && uniqueN(dat[dataset_id == "GSE218989"], by = "sample_id") == 355L, paste(uniqueN(dat[dataset_id == "GSE159067"]$sample_id), uniqueN(dat[dataset_id == "GSE218989"]$sample_id), sep = "/"), "102/355")
add_check("P12BV006", "endpoints", all(dat[dataset_id == "GSE159067"]$response_definition == "template03_DCB_CR_PR_or_SD_with_PFS_gt6m_or_OS_gt12m") && all(dat[dataset_id == "GSE218989"]$response_definition == "author_binary_Responder_vs_Non-responder"), "definitions", "dataset-specific frozen definitions")
add_check("P12BV007", "survival_contract", all(!is.na(dat[dataset_id == "GSE159067"]$os_month)) && all(!is.na(dat[dataset_id == "GSE159067"]$os_event)) && all(!is.na(dat[dataset_id == "GSE159067"]$pfs_month)) && all(!is.na(dat[dataset_id == "GSE159067"]$pfs_event)) && all(is.na(dat[dataset_id == "GSE218989"]$os_month)) && all(is.na(dat[dataset_id == "GSE218989"]$pfs_month)), "endpoint completeness", "survival only in GSE159067")

ssgsea_recalc <- list()
for (ds in c("GSE159067", "GSE218989")) {
  path <- file.path(bulk, ds, "gseapy_ssgsea", "gseapy.samples.normalized.es.txt")
  wide <- fread(path, sep = "\t", skip = 2L, check.names = FALSE)
  term_col <- names(wide)[1]
  long <- melt(wide, id.vars = term_col, variable.name = "sample_id", value.name = "NES")
  setnames(long, term_col, "signature_id")
  long[, dataset_id := ds]
  long <- long[, .(dataset_id, sample_id, signature_id, NES)]
  ssgsea_recalc[[ds]] <- long
}
ssgsea_direct <- rbindlist(ssgsea_recalc)
score_compare <- merge(
  scores[, .(dataset_id, sample_id, signature_id, stored_NES = NES)],
  ssgsea_direct[, .(dataset_id, sample_id, signature_id, direct_NES = NES)],
  by = c("dataset_id", "sample_id", "signature_id"), all = TRUE
)
score_compare[, abs_difference := abs(stored_NES - direct_NES)]
write_tsv(score_compare, file.path(bulk, "independent_ssgsea_reconciliation.tsv"))
add_check("P12BV008", "ssgsea", nrow(score_compare) == nrow(scores) && !anyNA(score_compare$stored_NES) && !anyNA(score_compare$direct_NES) && max(score_compare$abs_difference) < 1e-14, max(score_compare$abs_difference), "<1e-14 against original gseapy normalized files")

glm_recalc <- list()
counter <- 1L
for (i in seq_len(nrow(glm_stored))) {
  row <- glm_stored[i]
  x <- copy(dat[dataset_id == row$dataset_id & signature_id == row$signature_id])
  if (nrow(x) != uniqueN(x$sample_id)) stop("Duplicate patient in independent GLM")
  x[, scaled_score := as.numeric(scale(NES))]
  fit <- stats::glm(response_binary ~ scaled_score, family = stats::binomial(), data = x)
  sm <- summary(fit)$coefficients
  glm_recalc[[counter]] <- data.frame(
    dataset_id = row$dataset_id, signature_id = row$signature_id,
    patients = nrow(x), responders = sum(x$response_binary == 1),
    beta_recalculated = unname(sm["scaled_score", "Estimate"]),
    se_recalculated = unname(sm["scaled_score", "Std. Error"]),
    p_recalculated = unname(sm["scaled_score", "Pr(>|z|)"]),
    converged_recalculated = isTRUE(fit$converged), stringsAsFactors = FALSE
  )
  counter <- counter + 1L
}
glm_recalc <- rbindlist(glm_recalc)
glm_compare <- merge(glm_stored, glm_recalc, by = c("dataset_id", "signature_id"), all = TRUE)
glm_compare[, `:=`(
  abs_beta_difference = abs(log_OR_per_1SD_NES - beta_recalculated),
  abs_se_difference = abs(SE - se_recalculated),
  abs_p_difference = abs(raw_p - p_recalculated)
)]
write_tsv(glm_compare, file.path(bulk, "independent_response_glm_recalculation.tsv"))
add_check("P12BV009", "response_glm", nrow(glm_compare) == 142L && max(glm_compare$abs_beta_difference) < 1e-12 && max(glm_compare$abs_se_difference) < 1e-12 && max(glm_compare$abs_p_difference) < 1e-12 && all(glm_compare$model_converged == glm_compare$converged_recalculated), paste(max(glm_compare$abs_beta_difference), max(glm_compare$abs_se_difference), max(glm_compare$abs_p_difference), sep = "/"), "142 exact independent GLM fits within 1e-12")
fdr_ok <- TRUE
for (ds in c("GSE159067", "GSE218989")) {
  x <- glm_stored[dataset_id == ds]
  fdr_ok <- fdr_ok && max(abs(x$BH_FDR_diagnostic - stats::p.adjust(x$raw_p, method = "fdr"))) < 1e-12
}
add_check("P12BV010", "response_glm", fdr_ok, "dataset-wise BH", "exact diagnostic recalculation")

surv_recalc <- list()
counter <- 1L
for (i in seq_len(nrow(surv_stored))) {
  row <- surv_stored[i]
  endpoint <- tolower(row$endpoint)
  time_col <- paste0(endpoint, "_month")
  event_col <- paste0(endpoint, "_event")
  x <- copy(dat[dataset_id == "GSE159067" & signature_id == row$signature_id])
  med <- stats::median(x$NES)
  x[, score_group := factor(ifelse(NES > med, "high", "low"), levels = c("low", "high"))]
  surv_obj <- survival::Surv(time = x[[time_col]], event = x[[event_col]])
  fit <- survival::survfit(surv_obj ~ score_group, data = x)
  diff <- survival::survdiff(surv_obj ~ score_group, data = x)
  p <- stats::pchisq(diff$chisq, df = length(diff$n) - 1L, lower.tail = FALSE)
  tab <- as.data.frame(summary(fit)$table)
  tab$group <- rownames(tab)
  surv_recalc[[counter]] <- data.frame(
    endpoint = row$endpoint, signature_id = row$signature_id,
    patients_recalculated = nrow(x), events_recalculated = sum(x[[event_col]] == 1),
    median_split_recalculated = med, n_low_recalculated = sum(x$score_group == "low"),
    n_high_recalculated = sum(x$score_group == "high"),
    median_low_recalculated = tab$median[match("score_group=low", tab$group)],
    median_high_recalculated = tab$median[match("score_group=high", tab$group)],
    chisq_recalculated = unname(diff$chisq), p_recalculated = p,
    stringsAsFactors = FALSE
  )
  counter <- counter + 1L
}
surv_recalc <- rbindlist(surv_recalc)
surv_compare <- merge(surv_stored, surv_recalc, by = c("endpoint", "signature_id"), all = TRUE)
surv_compare[, `:=`(
  abs_split_difference = abs(median_split_value - median_split_recalculated),
  abs_chisq_difference = abs(logrank_chisq - chisq_recalculated),
  abs_p_difference = abs(raw_logrank_p - p_recalculated)
)]
write_tsv(surv_compare, file.path(bulk, "independent_survival_recalculation.tsv"))
survival_ok <- nrow(surv_compare) == 142L &&
  all(surv_compare$patients == surv_compare$patients_recalculated) &&
  all(surv_compare$events == surv_compare$events_recalculated) &&
  all(surv_compare$n_low == surv_compare$n_low_recalculated) &&
  all(surv_compare$n_high == surv_compare$n_high_recalculated) &&
  max(surv_compare$abs_split_difference) < 1e-12 && max(surv_compare$abs_chisq_difference) < 1e-12 &&
  max(surv_compare$abs_p_difference) < 1e-12 &&
  same_numeric(surv_compare$median_survival_low_month, surv_compare$median_low_recalculated) &&
  same_numeric(surv_compare$median_survival_high_month, surv_compare$median_high_recalculated)
add_check("P12BV011", "survival", survival_ok, nrow(surv_compare), "142 independent OS/PFS median-split log-rank fits")
surv_fdr_ok <- TRUE
for (ep in c("OS", "PFS")) {
  x <- surv_stored[endpoint == ep]
  surv_fdr_ok <- surv_fdr_ok && max(abs(x$BH_FDR_diagnostic - stats::p.adjust(x$raw_logrank_p, method = "fdr"))) < 1e-12
}
add_check("P12BV012", "survival", surv_fdr_ok, "endpoint-wise BH", "exact diagnostic recalculation")

meta_ok <- nrow(meta_stored) == 142L && all(meta_stored$cohorts == 1L) &&
  all(meta_stored$status == "not_estimable_k_lt_2_no_cross_cancer_or_definition_pooling") &&
  all(is.na(meta_stored$pooled_log_OR)) && all(is.na(meta_stored$pooled_OR)) &&
  all(meta_stored$cancer %in% c("HNSCC", "NSCLC")) &&
  all(meta_stored$response_definition %in% c("template03_DCB_CR_PR_or_SD_with_PFS_gt6m_or_OS_gt12m", "author_binary_Responder_vs_Non-responder"))
add_check("P12BV013", "stratified_meta", meta_ok, paste(nrow(meta_stored), sum(meta_stored$cohorts >= 2L), sep = "/"), "142 strata; 0 estimable without invalid cross-pooling")

figure_files <- list.files(p12, pattern = "\\.(png|pdf|svg|jpe?g|tiff?)$", recursive = TRUE, ignore.case = TRUE, full.names = TRUE)
add_check("P12BV014", "figures", length(figure_files) == 0L, length(figure_files), 0L)

check_table <- rbindlist(checks)
write_tsv(check_table, file.path(bulk, "independent_verification.tsv"))
pass <- all(check_table$status == "PASS")
yaml::write_yaml(
  list(
    phase_id = "P12", component = "bulk_ICI_response_survival",
    status = if (pass) "PASS" else "FAIL", checks = sprintf("%d/%d", sum(check_table$status == "PASS"), nrow(check_table)),
    ssgsea_scores_reconciled = nrow(score_compare), response_glms_recalculated = nrow(glm_compare),
    survival_models_recalculated = nrow(surv_compare), estimable_stratified_meta = sum(meta_stored$status == "estimated_random_effects"),
    invalid_cross_cancer_or_definition_pooling = FALSE, figures_written = length(figure_files)
  ),
  file.path(bulk, "independent_verification_summary.yaml")
)
if (!pass) stop("P12 bulk independent verification failed")
cat("P12 bulk independent verification PASS\n")
