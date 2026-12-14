options(stringsAsFactors = FALSE, warn = 1)

script_path <- function() {
  arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  normalizePath(sub("^--file=", "", arg), winslash = "/", mustWork = TRUE)
}

write_tsv <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  if (grepl("\\.gz$", path)) {
    con <- gzfile(path, open = "wt")
    on.exit(close(con), add = TRUE)
    utils::write.table(x, con, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
  } else {
    data.table::fwrite(x, path, sep = "\t", quote = FALSE, na = "NA")
  }
}

root <- normalizePath(file.path(dirname(script_path()), "..", ".."), winslash = "/", mustWork = TRUE)
out <- file.path(root, "计算分析结果_严格模板复现版", "P12_ici_validation")
bulk <- file.path(out, "bulk")

suppressPackageStartupMessages({
  library(meta)
  library(survival)
  library(survminer)
  library(data.table)
  library(yaml)
})

scores <- data.table::as.data.table(utils::read.delim(gzfile(file.path(bulk, "ssgsea_scores_all.tsv.gz")), check.names = FALSE))
manifest <- data.table::fread(file.path(bulk, "frozen_signature_manifest.tsv"), sep = "\t")
metadata <- data.table::rbindlist(lapply(c("GSE159067", "GSE218989"), function(ds) {
  data.table::fread(file.path(bulk, ds, "endpoint_metadata.tsv"), sep = "\t")
}), fill = TRUE)

if (nrow(scores) != (102L + 355L) * 71L) stop("ssGSEA score row count drifted")
if (data.table::uniqueN(scores, by = c("dataset_id", "sample_id", "signature_id")) != nrow(scores)) stop("Duplicate patient-signature score")
if (data.table::uniqueN(metadata, by = c("dataset_id", "sample_id")) != nrow(metadata)) stop("Duplicate patient endpoint row")
if (anyDuplicated(manifest$signature_id)) stop("Signature manifest is not unique")

dat <- merge(scores, metadata, by = c("dataset_id", "sample_id"), all.x = TRUE, sort = FALSE)
manifest_for_merge <- data.table::copy(manifest)
manifest_for_merge[, frozen_human_gene_count := NULL]
dat <- merge(dat, manifest_for_merge, by = "signature_id", all.x = TRUE, sort = FALSE)
if (any(is.na(dat$response_binary)) || any(is.na(dat$signature_family))) stop("Score/endpoint/signature merge lost rows")
dat[, mechanism_focus := fifelse(grepl("CAF|fibroblast", signature_id, ignore.case = TRUE), "CAF",
  fifelse(grepl("CD8", signature_id, ignore.case = TRUE), "CD8_T",
  fifelse(grepl("Dendritic", signature_id, ignore.case = TRUE), "Dendritic",
  fifelse(grepl("Macrophage|Neutrophil|Osteoclast", signature_id, ignore.case = TRUE), "Myeloid",
  fifelse(grepl("NK", signature_id, ignore.case = TRUE), "NK", "other_frozen_axis")))))]
write_tsv(dat, file.path(bulk, "patient_signature_endpoint_long.tsv.gz"))

glm_rows <- list()
counter <- 1L
for (ds in c("GSE159067", "GSE218989")) {
  for (sid in manifest$signature_id) {
    x <- dat[dataset_id == ds & signature_id == sid]
    if (nrow(x) != data.table::uniqueN(x$sample_id)) stop("A patient appears twice in one response endpoint")
    score_sd <- stats::sd(x$NES)
    warning_text <- character()
    if (!is.finite(score_sd) || score_sd == 0) {
      row <- data.frame(dataset_id = ds, signature_id = sid, status = "not_estimable_zero_variance")
    } else {
      x[, scaled_score := as.numeric(scale(NES))]
      fit <- withCallingHandlers(
        stats::glm(response_binary ~ scaled_score, family = stats::binomial(), data = x),
        warning = function(w) {
          warning_text <<- unique(c(warning_text, conditionMessage(w)))
          invokeRestart("muffleWarning")
        }
      )
      sm <- summary(fit)$coefficients
      beta <- unname(sm["scaled_score", "Estimate"])
      se <- unname(sm["scaled_score", "Std. Error"])
      p <- unname(sm["scaled_score", "Pr(>|z|)"])
      row <- data.frame(
        dataset_id = ds, signature_id = sid, status = if (isTRUE(fit$converged) && is.finite(beta) && is.finite(se)) "estimated" else "unstable",
        patients = nrow(x), responders = sum(x$response_binary == 1), nonresponders = sum(x$response_binary == 0),
        cancer = unique(x$cancer), response_definition = unique(x$response_definition),
        frozen_human_gene_count = unique(x$frozen_human_gene_count), measured_gene_count = unique(x$measured_gene_count),
        coverage_fraction = unique(x$coverage_fraction), signature_family = unique(x$signature_family),
        source_lineage = unique(x$source_lineage), mechanism_focus = unique(x$mechanism_focus),
        log_OR_per_1SD_NES = beta, SE = se, OR_per_1SD_NES = exp(beta),
        OR_CI95_low = exp(beta - 1.96 * se), OR_CI95_high = exp(beta + 1.96 * se), raw_p = p,
        model_converged = isTRUE(fit$converged), warnings = paste(warning_text, collapse = " | "),
        stringsAsFactors = FALSE
      )
    }
    glm_rows[[counter]] <- row
    counter <- counter + 1L
  }
}
glm_results <- data.table::rbindlist(glm_rows, fill = TRUE)
glm_results[, BH_FDR_diagnostic := stats::p.adjust(raw_p, method = "fdr"), by = dataset_id]
glm_results[, biology_effect_rank := frank(-abs(log_OR_per_1SD_NES), ties.method = "min"), by = dataset_id]
write_tsv(glm_results, file.path(bulk, "response_glm_by_cohort.tsv"))

meta_rows <- list()
counter <- 1L
for (sid in manifest$signature_id) {
  for (stratum in unique(glm_results[, paste(cancer, response_definition, sep = "__")])) {
    x <- glm_results[paste(cancer, response_definition, sep = "__") == stratum & signature_id == sid & status == "estimated"]
    k <- nrow(x)
    if (k >= 2L) {
      fit <- meta::metagen(
        TE = x$log_OR_per_1SD_NES, seTE = x$SE, studlab = x$dataset_id,
        sm = "OR", common = FALSE, random = TRUE, method.tau = "REML"
      )
      row <- data.frame(
        signature_id = sid, cancer = x$cancer[1], response_definition = x$response_definition[1], cohorts = k,
        status = "estimated_random_effects", pooled_log_OR = fit$TE.random, pooled_SE = fit$seTE.random,
        pooled_OR = exp(fit$TE.random), pooled_OR_CI95_low = exp(fit$lower.random), pooled_OR_CI95_high = exp(fit$upper.random),
        heterogeneity_I2 = fit$I2, cohort_ids = paste(x$dataset_id, collapse = ";"), stringsAsFactors = FALSE
      )
    } else {
      pieces <- strsplit(stratum, "__", fixed = TRUE)[[1]]
      row <- data.frame(
        signature_id = sid, cancer = pieces[1], response_definition = paste(pieces[-1], collapse = "__"), cohorts = k,
        status = "not_estimable_k_lt_2_no_cross_cancer_or_definition_pooling",
        pooled_log_OR = NA_real_, pooled_SE = NA_real_, pooled_OR = NA_real_, pooled_OR_CI95_low = NA_real_,
        pooled_OR_CI95_high = NA_real_, heterogeneity_I2 = NA_real_, cohort_ids = if (k == 1L) x$dataset_id else "",
        stringsAsFactors = FALSE
      )
    }
    meta_rows[[counter]] <- row
    counter <- counter + 1L
  }
}
meta_results <- data.table::rbindlist(meta_rows, fill = TRUE)
write_tsv(meta_results, file.path(bulk, "stratified_meta_results.tsv"))

survival_rows <- list()
counter <- 1L
for (endpoint in c("os", "pfs")) {
  time_col <- paste0(endpoint, "_month")
  event_col <- paste0(endpoint, "_event")
  for (sid in manifest$signature_id) {
    x <- dat[dataset_id == "GSE159067" & signature_id == sid]
    if (nrow(x) != data.table::uniqueN(x$sample_id)) stop("A patient appears twice in one survival endpoint")
    if (any(is.na(x[[time_col]])) || any(is.na(x[[event_col]]))) stop("GSE159067 survival endpoint is incomplete")
    med <- stats::median(x$NES)
    x[, score_group := factor(ifelse(NES > med, "high", "low"), levels = c("low", "high"))]
    surv_obj <- survival::Surv(time = x[[time_col]], event = x[[event_col]])
    fit <- survival::survfit(surv_obj ~ score_group, data = x)
    diff <- survival::survdiff(surv_obj ~ score_group, data = x)
    p <- stats::pchisq(diff$chisq, df = length(diff$n) - 1L, lower.tail = FALSE)
    table_fit <- as.data.frame(summary(fit)$table)
    table_fit$group <- rownames(table_fit)
    median_low <- table_fit$median[match("score_group=low", table_fit$group)]
    median_high <- table_fit$median[match("score_group=high", table_fit$group)]
    survival_rows[[counter]] <- data.frame(
      dataset_id = "GSE159067", endpoint = toupper(endpoint), signature_id = sid,
      patients = nrow(x), events = sum(x[[event_col]] == 1), median_split_value = med,
      n_low = sum(x$score_group == "low"), n_high = sum(x$score_group == "high"),
      events_low = sum(x[[event_col]][x$score_group == "low"] == 1), events_high = sum(x[[event_col]][x$score_group == "high"] == 1),
      median_survival_low_month = median_low, median_survival_high_month = median_high,
      logrank_chisq = unname(diff$chisq), raw_logrank_p = p,
      frozen_human_gene_count = unique(x$frozen_human_gene_count), measured_gene_count = unique(x$measured_gene_count),
      coverage_fraction = unique(x$coverage_fraction), mechanism_focus = unique(x$mechanism_focus),
      stringsAsFactors = FALSE
    )
    counter <- counter + 1L
  }
}
survival_results <- data.table::rbindlist(survival_rows)
survival_results[, BH_FDR_diagnostic := stats::p.adjust(raw_logrank_p, method = "fdr"), by = endpoint]
survival_results[, biology_separation_rank := frank(-logrank_chisq, ties.method = "min"), by = endpoint]
write_tsv(survival_results, file.path(bulk, "GSE159067", "survival_median_split_logrank.tsv"))

versions <- data.frame(
  package = c("R", "meta", "survival", "survminer", "data.table", "yaml"),
  version = c(
    paste(R.version$major, R.version$minor, sep = "."),
    vapply(c("meta", "survival", "survminer", "data.table", "yaml"), function(p) as.character(packageVersion(p)), character(1))
  )
)
write_tsv(versions, file.path(out, "package_versions_R.tsv"))
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo_R.txt"), useBytes = TRUE)
yaml::write_yaml(
  list(
    phase_id = "P12", stage = "bulk_models", status = "PASS_PENDING_INDEPENDENT_VERIFICATION",
    response_models = nrow(glm_results), stratified_meta_rows = nrow(meta_results),
    estimable_meta_rows = sum(meta_results$status == "estimated_random_effects"), survival_models = nrow(survival_results),
    patient_once_per_endpoint = TRUE, figures_written = 0L
  ),
  file.path(bulk, "bulk_model_status.yaml")
)
message("P12 bulk models PASS_PENDING_INDEPENDENT_VERIFICATION")
