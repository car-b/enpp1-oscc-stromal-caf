suppressPackageStartupMessages({
  .libPaths(R.home("library"))
  library(data.table)
  library(corto)
  library(survival)
  library(survminer)
  library(yaml)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3L) {
  stop("Usage: P10_tcga_projection.R <project_root> <output_dir> <smoke|full>")
}

project_root <- normalizePath(args[[1L]], winslash = "/", mustWork = TRUE)
output_dir <- args[[2L]]
mode <- match.arg(args[[3L]], c("smoke", "full"))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

for (subdir in c("provenance", "qc", "scores", "correlation", "survival", "objects")) {
  dir.create(file.path(output_dir, subdir), recursive = TRUE, showWarnings = FALSE)
}

write_tsv <- function(x, path) {
  fwrite(as.data.table(x), path, sep = "\t", quote = FALSE, na = "NA")
}

safe_col <- function(dt, name, default = NA_character_) {
  if (name %chin% names(dt)) dt[[name]] else rep(default, nrow(dt))
}

cor_one <- function(x, y, method) {
  keep <- is.finite(x) & is.finite(y)
  if (sum(keep) < 3L || sd(x[keep]) == 0 || sd(y[keep]) == 0) {
    return(list(estimate = NA_real_, p_value = NA_real_, n = sum(keep)))
  }
  fit <- suppressWarnings(cor.test(x[keep], y[keep], method = method, exact = FALSE))
  list(estimate = unname(fit$estimate), p_value = fit$p.value, n = sum(keep))
}

expr_path <- file.path(project_root, "公共数据", "03_TCGA_HNSC", "TCGA-HNSC.star_fpkm-uq.tsv.gz")
clinical_path <- file.path(project_root, "公共数据", "03_TCGA_HNSC", "TCGA-HNSC.clinical.tsv.gz")
survival_path <- file.path(project_root, "公共数据", "03_TCGA_HNSC", "TCGA-HNSC.survival.tsv.gz")
probemap_path <- file.path(project_root, "公共数据", "03_TCGA_HNSC", "gencode.v36.annotation.gtf.gene.probemap")
signature_path <- file.path(project_root, "计算分析结果_严格模板复现版", "P08_ortholog_signature_freeze", "human_signatures", "one_to_one_human_signatures.tsv.gz")
signature_manifest_path <- file.path(project_root, "计算分析结果_严格模板复现版", "P08_ortholog_signature_freeze", "signature_version_manifest.tsv")
freeze_certificate_path <- file.path(project_root, "计算分析结果_严格模板复现版", "P08_ortholog_signature_freeze", "signature_freeze_certificate.yaml")

required_inputs <- c(expr_path, clinical_path, survival_path, probemap_path,
                     signature_path, signature_manifest_path, freeze_certificate_path)
stopifnot(all(file.exists(required_inputs)))
stopifnot(packageVersion("corto") == package_version("1.1.10"))

freeze_certificate <- read_yaml(freeze_certificate_path)
stopifnot(isTRUE(freeze_certificate$mouse_signature_frozen_before_human_outcome_testing))
stopifnot(identical(freeze_certificate$signature_version,
                    "P08_ENPP1_OSCC_MOUSE2HUMAN_v1.0.0_c65870a164e1"))

signature_rows <- fread(signature_path)
signature_manifest <- fread(signature_manifest_path)
signature_order <- unique(signature_rows$signature_id)
stopifnot(length(signature_order) == 71L)
stopifnot(uniqueN(signature_rows$human_signature_row_id) == nrow(signature_rows))

signature_sets <- lapply(signature_order, function(id) {
  unique(signature_rows[signature_id == id, human_hgnc])
})
names(signature_sets) <- signature_order

focus_ids <- c(
  "P06__CAF_S03__positive_markers",
  "P06__CAF_S01__positive_markers",
  "P05__Macrophage_myeloid__BA_S03__orthogonal_top50",
  "P05__Dendritic__BA_S02__orthogonal_top50",
  "P05__Dendritic__BA_S03__orthogonal_top50",
  "P05__NK__BA_S03__orthogonal_top50",
  "P05__T_cell_CD4_CD8__BA_S01__orthogonal_top50",
  paste0("P03__CD8_T__C", 1:5, "__positive_top20")
)
focus_roles <- c(
  "ENPP1-high contractile ECM-remodeling CAF anchor",
  "IFN-active adventitial-like CAF comparator",
  "interferon-responsive monocyte program",
  "MHC-II antigen-presenting dendritic program",
  "migratory mature dendritic program",
  "effector NK program",
  "memory-like T-cell program",
  rep("CD8 positive treatment-response signature", 5L)
)
focus <- data.table(signature_id = focus_ids, biological_role = focus_roles)
focus <- focus[signature_id %chin% signature_order]

if (mode == "smoke") {
  smoke_ids <- unique(c(focus$signature_id[1:min(6L, nrow(focus))], signature_order[[1L]]))
  signature_order <- smoke_ids
  signature_sets <- signature_sets[signature_order]
}

expr_header <- names(fread(expr_path, nrows = 0L, check.names = FALSE))
all_samples <- setdiff(expr_header, "Ensembl_ID")
sample_ledger <- data.table(
  sample_id = all_samples,
  original_column_index = seq_along(all_samples)
)
sample_ledger[, patient_id := substr(sample_id, 1L, 12L)]
sample_ledger[, sample_type_code := substr(sample_id, 14L, 15L)]
sample_ledger[, is_primary_tumor := sample_type_code == "01"]
sample_ledger[, patient_duplicate_among_primary :=
                is_primary_tumor & duplicated(patient_id) |
                is_primary_tumor & duplicated(patient_id, fromLast = TRUE)]

primary_ledger <- sample_ledger[is_primary_tumor == TRUE]
setorder(primary_ledger, original_column_index)
primary_ledger[, patient_rank := seq_len(.N), by = patient_id]
primary_selected <- primary_ledger[patient_rank == 1L]
primary_ledger[, selection_status := fifelse(patient_rank == 1L,
                                             "selected_primary_patient_unique",
                                             "excluded_duplicate_primary_patient")]
sample_ledger <- merge(sample_ledger,
                       primary_ledger[, .(sample_id, patient_rank, selection_status)],
                       by = "sample_id", all.x = TRUE, sort = FALSE)
sample_ledger[is.na(selection_status) & !is_primary_tumor,
              selection_status := "excluded_non_primary"]
setorder(sample_ledger, original_column_index)

if (mode == "smoke") {
  primary_selected <- primary_selected[seq_len(min(24L, .N))]
}
selected_samples <- primary_selected$sample_id
stopifnot(!anyDuplicated(primary_selected$patient_id))
if (mode == "full") stopifnot(length(selected_samples) == 520L)

clinical <- fread(clinical_path, check.names = FALSE)
survival_dt <- fread(survival_path, check.names = FALSE)
clinical <- clinical[!duplicated(sample)]
survival_dt <- survival_dt[!duplicated(sample)]

patient_map <- data.table(
  sample_id = selected_samples,
  patient_id = substr(selected_samples, 1L, 12L),
  sample_type_code = substr(selected_samples, 14L, 15L)
)
patient_map[, clinical_exact_sample_match := sample_id %chin% clinical$sample]
patient_map[, survival_exact_sample_match := sample_id %chin% survival_dt$sample]
patient_map[, survival_patient_match := patient_id %chin% survival_dt$`_PATIENT`]
patient_map[, survival_match_source := fifelse(
  survival_exact_sample_match, "exact_sample",
  fifelse(survival_patient_match, "patient_fallback", "unmapped")
)]

clinical_selected <- clinical[match(selected_samples, sample)]
survival_index <- match(selected_samples, survival_dt$sample)
patient_fallback_index <- match(patient_map$patient_id, survival_dt$`_PATIENT`)
survival_index[is.na(survival_index)] <- patient_fallback_index[is.na(survival_index)]
survival_selected <- survival_dt[survival_index]
patient_map[, `:=`(
  primary_site = as.character(safe_col(clinical_selected, "primary_site")),
  gender = as.character(safe_col(clinical_selected, "gender.demographic")),
  age_at_index = as.numeric(safe_col(clinical_selected, "age_at_index.demographic", NA_real_)),
  ajcc_pathologic_stage = as.character(safe_col(clinical_selected, "ajcc_pathologic_stage.diagnoses")),
  alcohol_history = as.character(safe_col(clinical_selected, "alcohol_history.exposures")),
  vital_status = as.character(safe_col(clinical_selected, "vital_status.demographic")),
  OS_time_days = as.numeric(safe_col(survival_selected, "OS.time", NA_real_)),
  OS_event = as.integer(safe_col(survival_selected, "OS", NA_integer_)),
  survival_patient_id = as.character(safe_col(survival_selected, "_PATIENT"))
)]
stopifnot(all(patient_map$clinical_exact_sample_match))
stopifnot(all(is.na(patient_map$survival_patient_id) |
              patient_map$patient_id == patient_map$survival_patient_id))
stopifnot(!anyDuplicated(patient_map$patient_id))
if (mode == "full") stopifnot(sum(patient_map$survival_match_source != "unmapped") == 519L)

expr <- fread(expr_path,
              select = c("Ensembl_ID", selected_samples),
              check.names = FALSE, showProgress = TRUE)
probemap <- fread(probemap_path, select = c("id", "gene"))
expr[, gene_symbol := probemap$gene[match(Ensembl_ID, probemap$id)]]

gene_mapping_ledger <- expr[, .(
  Ensembl_ID,
  gene_symbol,
  mapped_to_symbol = !is.na(gene_symbol) & nzchar(gene_symbol),
  duplicated_symbol = !is.na(gene_symbol) & nzchar(gene_symbol) &
    (duplicated(gene_symbol) | duplicated(gene_symbol, fromLast = TRUE))
)]
gene_mapping_ledger[, retained_first_symbol_occurrence :=
                      mapped_to_symbol & !duplicated(gene_symbol)]

expr_mapped <- expr[!is.na(gene_symbol) & nzchar(gene_symbol)]
expr_unique <- expr_mapped[!duplicated(gene_symbol)]
gene_symbols <- expr_unique$gene_symbol
expr_unique[, c("Ensembl_ID", "gene_symbol") := NULL]
log2_matrix <- as.matrix(expr_unique)
storage.mode(log2_matrix) <- "double"
rownames(log2_matrix) <- gene_symbols
stopifnot(all(is.finite(log2_matrix)))
stopifnot(min(log2_matrix) >= 0)

fpkm_uq_matrix <- 2^log2_matrix - 1
inverse_max_abs_error <- max(abs(log2(fpkm_uq_matrix + 1) - log2_matrix))
stopifnot(is.finite(inverse_max_abs_error), inverse_max_abs_error < 1e-10)
stopifnot(all(is.finite(fpkm_uq_matrix)), min(fpkm_uq_matrix) >= 0)

coverage <- rbindlist(lapply(signature_order, function(id) {
  genes <- signature_sets[[id]]
  observed <- intersect(genes, rownames(fpkm_uq_matrix))
  data.table(
    signature_id = id,
    frozen_human_genes = length(genes),
    observed_genes = length(observed),
    coverage_fraction = length(observed) / length(genes),
    corto_minsize = 2L,
    coverage_status = ifelse(length(observed) >= 2L, "PASS", "FAIL")
  )
}))
stopifnot(all(coverage$coverage_status == "PASS"))

nes_raw <- corto::ssgsea(
  inmat = fpkm_uq_matrix,
  groups = signature_sets,
  scale = TRUE,
  minsize = 2
)
nes_raw <- as.matrix(nes_raw)
if (nrow(nes_raw) == length(signature_order) && ncol(nes_raw) == length(selected_samples)) {
  nes <- nes_raw
} else if (ncol(nes_raw) == length(signature_order) && nrow(nes_raw) == length(selected_samples)) {
  nes <- t(nes_raw)
} else {
  stop("Unexpected corto::ssgsea output dimensions")
}
rownames(nes) <- signature_order
colnames(nes) <- selected_samples
stopifnot(all(is.finite(nes)))

score_wide <- as.data.table(t(nes), keep.rownames = "sample_id")
score_wide[, patient_id := substr(sample_id, 1L, 12L)]
setcolorder(score_wide, c("patient_id", "sample_id", signature_order))

score_long <- melt(score_wide,
                   id.vars = c("patient_id", "sample_id"),
                   variable.name = "signature_id",
                   value.name = "corto_ssgsea_nes")
score_long[, signature_id := as.character(signature_id)]
score_long <- merge(score_long,
                    signature_manifest[, .(signature_id, signature_family)],
                    by = "signature_id", all.x = TRUE, sort = FALSE)

enpp1_log2 <- log2_matrix["ENPP1", ]
enpp1_fpkm <- fpkm_uq_matrix["ENPP1", ]
enpp1_expression <- data.table(
  patient_id = substr(selected_samples, 1L, 12L),
  sample_id = selected_samples,
  ENPP1_log2_FPKM_UQ_plus_1 = as.numeric(enpp1_log2),
  ENPP1_FPKM_UQ = as.numeric(enpp1_fpkm)
)

enpp1_correlations <- rbindlist(lapply(signature_order, function(id) {
  y <- as.numeric(nes[id, ])
  pe <- cor_one(as.numeric(enpp1_log2), y, "pearson")
  sp <- cor_one(as.numeric(enpp1_log2), y, "spearman")
  data.table(
    anchor = "ENPP1_log2_FPKM_UQ_plus_1",
    signature_id = id,
    n_patients = pe$n,
    pearson_r = pe$estimate,
    pearson_p = pe$p_value,
    spearman_rho = sp$estimate,
    spearman_p = sp$p_value
  )
}))
enpp1_correlations[, pearson_BH := p.adjust(pearson_p, method = "BH")]
enpp1_correlations[, spearman_BH := p.adjust(spearman_p, method = "BH")]
enpp1_correlations <- merge(enpp1_correlations,
                            signature_manifest[, .(signature_id, signature_family)],
                            by = "signature_id", all.x = TRUE, sort = FALSE)

pair_index <- if (length(signature_order) >= 2L) {
  t(combn(signature_order, 2L))
} else {
  matrix(character(), ncol = 2L)
}
signature_pair_correlations <- if (nrow(pair_index) > 0L) {
  rbindlist(lapply(seq_len(nrow(pair_index)), function(i) {
    id1 <- pair_index[i, 1L]
    id2 <- pair_index[i, 2L]
    x <- as.numeric(nes[id1, ])
    y <- as.numeric(nes[id2, ])
    pe <- cor_one(x, y, "pearson")
    sp <- cor_one(x, y, "spearman")
    data.table(signature_1 = id1, signature_2 = id2,
               n_patients = pe$n,
               pearson_r = pe$estimate, pearson_p = pe$p_value,
               spearman_rho = sp$estimate, spearman_p = sp$p_value)
  }))
} else {
  data.table()
}
if (nrow(signature_pair_correlations) > 0L) {
  signature_pair_correlations[, pearson_BH := p.adjust(pearson_p, method = "BH")]
  signature_pair_correlations[, spearman_BH := p.adjust(spearman_p, method = "BH")]
}

focus <- focus[signature_id %chin% signature_order]
focus_correlations <- data.table()
if (nrow(focus) >= 2L) {
  anchor_id <- "P06__CAF_S03__positive_markers"
  partners <- setdiff(focus$signature_id, anchor_id)
  if (anchor_id %chin% signature_order && length(partners) > 0L) {
    focus_correlations <- rbindlist(lapply(partners, function(id) {
      x <- as.numeric(nes[anchor_id, ])
      y <- as.numeric(nes[id, ])
      pe <- cor_one(x, y, "pearson")
      sp <- cor_one(x, y, "spearman")
      data.table(anchor_signature = anchor_id, partner_signature = id,
                 partner_biological_role = focus[signature_id == id, biological_role][1L],
                 n_patients = pe$n,
                 pearson_r = pe$estimate, pearson_p = pe$p_value,
                 spearman_rho = sp$estimate, spearman_p = sp$p_value)
    }))
  }
}

survival_results <- rbindlist(lapply(signature_order, function(id) {
  dat <- copy(patient_map[, .(patient_id, sample_id, OS_time_days, OS_event)])
  dat[, score := as.numeric(nes[id, sample_id])]
  dat <- dat[is.finite(OS_time_days) & OS_time_days > 0 & OS_event %in% c(0L, 1L) & is.finite(score)]
  cutoff <- median(dat$score)
  dat[, group := fifelse(score < cutoff, "Depleted",
                         fifelse(score > cutoff, "Enriched", "Median_tie"))]
  tied_n <- dat[group == "Median_tie", .N]
  dat_model <- dat[group != "Median_tie"]
  dat_model[, group := factor(group, levels = c("Depleted", "Enriched"))]
  stopifnot(uniqueN(dat_model$group) == 2L)

  fit <- survfit(Surv(OS_time_days, OS_event) ~ group, data = dat_model)
  logrank_p <- survminer::surv_pvalue(fit, data = dat_model)$pval[[1L]]
  med <- survminer::surv_median(fit)
  setDT(med)
  depleted_median <- med[grepl("Depleted", strata), median][1L]
  enriched_median <- med[grepl("Enriched", strata), median][1L]

  cox <- coxph(Surv(OS_time_days, OS_event) ~ group, data = dat_model,
               ties = "efron")
  cox_summary <- summary(cox)
  hr <- unname(cox_summary$conf.int[1L, "exp(coef)"])
  hr_low <- unname(cox_summary$conf.int[1L, "lower .95"])
  hr_high <- unname(cox_summary$conf.int[1L, "upper .95"])
  cox_p <- unname(cox_summary$coefficients[1L, "Pr(>|z|)"])

  direction <- if (is.na(depleted_median) && is.na(enriched_median)) {
    "median_survival_not_reached_in_both"
  } else if (is.na(depleted_median)) {
    "depleted_group_better_survival"
  } else if (is.na(enriched_median)) {
    "enriched_group_better_survival"
  } else if (depleted_median > enriched_median) {
    "depleted_group_better_survival"
  } else if (enriched_median > depleted_median) {
    "enriched_group_better_survival"
  } else {
    "equal_median_survival"
  }

  data.table(
    signature_id = id,
    median_cutoff = cutoff,
    n_survival_complete = nrow(dat),
    n_depleted = dat_model[group == "Depleted", .N],
    n_enriched = dat_model[group == "Enriched", .N],
    n_median_tie_excluded = tied_n,
    events_depleted = dat_model[group == "Depleted", sum(OS_event)],
    events_enriched = dat_model[group == "Enriched", sum(OS_event)],
    median_OS_days_depleted = depleted_median,
    median_OS_days_enriched = enriched_median,
    survival_direction = direction,
    logrank_p = logrank_p,
    cox_HR_enriched_vs_depleted = hr,
    cox_HR_95CI_low = hr_low,
    cox_HR_95CI_high = hr_high,
    cox_p = cox_p
  )
}))
survival_results[, logrank_BH := p.adjust(logrank_p, method = "BH")]
survival_results[, cox_BH := p.adjust(cox_p, method = "BH")]
survival_results <- merge(survival_results,
                          signature_manifest[, .(signature_id, signature_family)],
                          by = "signature_id", all.x = TRUE, sort = FALSE)

transform_audit <- data.table(
  item = c("source_unit", "inverse_formula", "downstream_unit", "input_rows",
           "mapped_symbol_rows", "unique_symbol_rows", "selected_samples",
           "minimum_log2_value", "maximum_log2_value", "minimum_FPKM_UQ",
           "maximum_FPKM_UQ", "roundtrip_max_abs_error"),
  value = c("log2(FPKM-UQ+1)_Xena", "2^x-1", "FPKM-UQ",
            nrow(expr), sum(gene_mapping_ledger$mapped_to_symbol), nrow(expr_unique),
            length(selected_samples), min(log2_matrix), max(log2_matrix),
            min(fpkm_uq_matrix), max(fpkm_uq_matrix), inverse_max_abs_error)
)

clinical_summary <- data.table(
  metric = c("selected_primary_tumor_samples", "unique_patients",
             "clinical_exact_matches", "survival_exact_matches",
             "survival_patient_fallback_matches", "survival_unmapped_patients",
             "survival_complete_positive_time", "OS_events",
             "median_age_at_index", "female", "male"),
  value = c(nrow(patient_map), uniqueN(patient_map$patient_id),
            sum(patient_map$clinical_exact_sample_match),
            sum(patient_map$survival_exact_sample_match),
            sum(patient_map$survival_match_source == "patient_fallback"),
            sum(patient_map$survival_match_source == "unmapped"),
            sum(is.finite(patient_map$OS_time_days) & patient_map$OS_time_days > 0 &
                  patient_map$OS_event %in% c(0L, 1L)),
            sum(patient_map$OS_event == 1L, na.rm = TRUE),
            median(patient_map$age_at_index, na.rm = TRUE),
            sum(tolower(patient_map$gender) == "female", na.rm = TRUE),
            sum(tolower(patient_map$gender) == "male", na.rm = TRUE))
)

runtime_versions <- data.table(
  component = c("R", "corto", "survival", "survminer", "data.table", "yaml"),
  version = c(as.character(getRversion()),
              as.character(packageVersion("corto")),
              as.character(packageVersion("survival")),
              as.character(packageVersion("survminer")),
              as.character(packageVersion("data.table")),
              as.character(packageVersion("yaml")))
)

method_ledger <- data.table(
  analysis_component = c("input", "gene_identifier", "sample_filter", "patient_deduplication",
                         "unit_transform", "signature_projection", "signature_minimum_size",
                         "correlation", "survival_split", "survival_model",
                         "multiple_testing", "plotting"),
  frozen_method = c("TCGA-HNSC Xena star_fpkm-uq",
                    "GENCODE v36 exact Ensembl-version to symbol; first duplicate retained",
                    "TCGA sample type code 01 only",
                    "first primary sample in expression column order; observed duplicates=0 in full data",
                    "2^x-1 from log2(FPKM-UQ+1) to FPKM-UQ",
                    "corto::ssgsea scale=TRUE",
                    "minsize=2 from template 03 author code FigureS16-S17.TCGA_survival.R",
                    "Pearson and Spearman, patient unit",
                    "strict below/above median; exact median ties excluded",
                    "survfit + survminer log-rank; coxph group HR, Efron ties",
                    "BH recorded across frozen signatures; not used to select biology",
                    "none"),
  template_or_project_source = c(rep("template 03 / P10 spec", 7L),
                                 "P10 spec", "template 03 author code",
                                 "template 03 / P10 spec", "template 03", "P10 no-plot boundary")
)

write_tsv(sample_ledger, file.path(output_dir, "qc", "sample_filter_ledger.tsv"))
write_tsv(patient_map, file.path(output_dir, "qc", "patient_mapping.tsv"))
write_tsv(gene_mapping_ledger, file.path(output_dir, "qc", "gene_mapping_ledger.tsv.gz"))
write_tsv(coverage, file.path(output_dir, "qc", "signature_coverage.tsv"))
write_tsv(transform_audit, file.path(output_dir, "qc", "expression_transform_audit.tsv"))
write_tsv(clinical_summary, file.path(output_dir, "qc", "clinical_summary.tsv"))
write_tsv(score_wide, file.path(output_dir, "scores", "tcga_hnsc_corto_ssgsea_scores.tsv.gz"))
write_tsv(score_long, file.path(output_dir, "scores", "tcga_hnsc_corto_ssgsea_scores_long.tsv.gz"))
write_tsv(enpp1_expression, file.path(output_dir, "scores", "tcga_hnsc_enpp1_expression.tsv"))
write_tsv(enpp1_correlations, file.path(output_dir, "correlation", "enpp1_signature_correlations.tsv"))
write_tsv(signature_pair_correlations, file.path(output_dir, "correlation", "signature_pair_correlations.tsv.gz"))
write_tsv(focus, file.path(output_dir, "correlation", "mechanism_focus_signatures.tsv"))
write_tsv(focus_correlations, file.path(output_dir, "correlation", "mechanism_focused_correlations.tsv"))
write_tsv(survival_results, file.path(output_dir, "survival", "os_survival_results.tsv"))
write_tsv(runtime_versions, file.path(output_dir, "provenance", "runtime_versions.tsv"))
write_tsv(method_ledger, file.path(output_dir, "provenance", "method_ledger.tsv"))

saveRDS(
  list(
    mode = mode,
    signature_version = freeze_certificate$signature_version,
    selected_samples = selected_samples,
    score_matrix = nes,
    enpp1_log2 = enpp1_log2,
    survival_results = survival_results,
    transform_roundtrip_max_abs_error = inverse_max_abs_error
  ),
  file.path(output_dir, "objects", "P10_projection_core.rds"),
  compress = "xz"
)

writeLines(capture.output(sessionInfo()),
           file.path(output_dir, "provenance", "sessionInfo.txt"))

run_summary <- list(
  phase_id = "P10",
  mode = mode,
  status = "COMPLETED_PENDING_INDEPENDENT_VERIFICATION",
  selected_primary_tumor_samples = nrow(patient_map),
  unique_patients = uniqueN(patient_map$patient_id),
  signatures_scored = length(signature_order),
  expression_roundtrip_max_abs_error = inverse_max_abs_error,
  clinical_exact_matches = sum(patient_map$clinical_exact_sample_match),
  survival_exact_matches = sum(patient_map$survival_exact_sample_match),
  survival_patient_fallback_matches = sum(patient_map$survival_match_source == "patient_fallback"),
  survival_unmapped_patients = sum(patient_map$survival_match_source == "unmapped"),
  plots_created = 0L
)
write_yaml(run_summary, file.path(output_dir, "run_summary.yaml"))

cat(sprintf(
  "P10 %s completed: patients=%d signatures=%d roundtrip_error=%.3g\n",
  mode, nrow(patient_map), length(signature_order), inverse_max_abs_error
))
