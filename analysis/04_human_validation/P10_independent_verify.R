suppressPackageStartupMessages({
  .libPaths(R.home("library"))
  library(data.table)
  library(corto)
  library(survival)
  library(survminer)
  library(yaml)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) {
  stop("Usage: P10_independent_verify.R <project_root> <output_dir>")
}

project_root <- normalizePath(args[[1L]], winslash = "/", mustWork = TRUE)
output_dir <- normalizePath(args[[2L]], winslash = "/", mustWork = TRUE)
verification_dir <- file.path(output_dir, "verification")
dir.create(verification_dir, recursive = TRUE, showWarnings = FALSE)

checks <- data.table(check_id = character(), check = character(),
                     observed = character(), expected = character(),
                     status = character())

add_check <- function(id, label, observed, expected, pass) {
  checks <<- rbind(
    checks,
    data.table(check_id = id, check = label,
               observed = as.character(observed), expected = as.character(expected),
               status = ifelse(isTRUE(pass), "PASS", "FAIL"))
  )
}

expr_path <- file.path(project_root, "公共数据", "03_TCGA_HNSC", "TCGA-HNSC.star_fpkm-uq.tsv.gz")
probemap_path <- file.path(project_root, "公共数据", "03_TCGA_HNSC", "gencode.v36.annotation.gtf.gene.probemap")
signature_path <- file.path(project_root, "计算分析结果_严格模板复现版", "P08_ortholog_signature_freeze", "human_signatures", "one_to_one_human_signatures.tsv.gz")

patient_map <- fread(file.path(output_dir, "qc", "patient_mapping.tsv"))
coverage <- fread(file.path(output_dir, "qc", "signature_coverage.tsv"))
transform_audit <- fread(file.path(output_dir, "qc", "expression_transform_audit.tsv"))
scores <- fread(file.path(output_dir, "scores", "tcga_hnsc_corto_ssgsea_scores.tsv.gz"), check.names = FALSE)
scores_long <- fread(file.path(output_dir, "scores", "tcga_hnsc_corto_ssgsea_scores_long.tsv.gz"))
enpp1_expression <- fread(file.path(output_dir, "scores", "tcga_hnsc_enpp1_expression.tsv"))
enpp1_cor <- fread(file.path(output_dir, "correlation", "enpp1_signature_correlations.tsv"))
pair_cor <- fread(file.path(output_dir, "correlation", "signature_pair_correlations.tsv.gz"))
survival_results <- fread(file.path(output_dir, "survival", "os_survival_results.tsv"))
runtime <- fread(file.path(output_dir, "provenance", "runtime_versions.tsv"))
run_summary <- read_yaml(file.path(output_dir, "run_summary.yaml"))

signature_rows <- fread(signature_path)
signature_order <- unique(signature_rows$signature_id)
signature_sets <- lapply(signature_order, function(id) {
  unique(signature_rows[signature_id == id, human_hgnc])
})
names(signature_sets) <- signature_order

expr_header <- names(fread(expr_path, nrows = 0L, check.names = FALSE))
all_samples <- setdiff(expr_header, "Ensembl_ID")
primary_samples <- all_samples[substr(all_samples, 14L, 15L) == "01"]
primary_patients <- substr(primary_samples, 1L, 12L)

add_check("V01", "Corto exact version", runtime[component == "corto", version],
          "1.1.10", runtime[component == "corto", version] == "1.1.10")
add_check("V02", "TCGA-HNSC primary sample count independently parsed",
          length(primary_samples), 520L, length(primary_samples) == 520L)
add_check("V03", "Primary patients unique in source",
          uniqueN(primary_patients), 520L,
          uniqueN(primary_patients) == 520L && !anyDuplicated(primary_patients))
add_check("V04", "Output patient count and uniqueness",
          sprintf("%d/%d", nrow(patient_map), uniqueN(patient_map$patient_id)),
          "520/520", nrow(patient_map) == 520L && uniqueN(patient_map$patient_id) == 520L)
add_check("V05", "Only primary-tumor sample type code 01 retained",
          paste(sort(unique(patient_map$sample_type_code)), collapse = ","),
          "1", all(patient_map$sample_type_code == 1L | patient_map$sample_type_code == "01"))
add_check("V06", "Clinical exact mapping and declared survival availability",
          sprintf("clinical=%d survival_mapped=%d unmapped=%s",
                  sum(patient_map$clinical_exact_sample_match),
                  sum(patient_map$survival_match_source != "unmapped"),
                  paste(patient_map[survival_match_source == "unmapped", patient_id],
                        collapse = ",")),
          "clinical=520 survival_mapped=519 unmapped=TCGA-CQ-A4CA",
          all(patient_map$clinical_exact_sample_match) &&
            sum(patient_map$survival_match_source != "unmapped") == 519L &&
            identical(patient_map[survival_match_source == "unmapped", patient_id],
                      "TCGA-CQ-A4CA"))
add_check("V07", "Frozen signature count", length(signature_order), 71L,
          length(signature_order) == 71L)
add_check("V08", "All signatures pass template minsize=2 coverage",
          sprintf("%d/%d", sum(coverage$coverage_status == "PASS"), nrow(coverage)),
          "71/71", nrow(coverage) == 71L && all(coverage$coverage_status == "PASS") &&
            all(coverage$observed_genes >= 2L))
add_check("V09", "Wide score table dimensions",
          sprintf("%d patients x %d signatures", nrow(scores), ncol(scores) - 2L),
          "520 patients x 71 signatures",
          nrow(scores) == 520L && ncol(scores) - 2L == 71L)
add_check("V10", "Long score table complete",
          nrow(scores_long), 520L * 71L,
          nrow(scores_long) == 520L * 71L)

expr <- fread(expr_path, select = c("Ensembl_ID", patient_map$sample_id),
              check.names = FALSE, showProgress = TRUE)
probemap <- fread(probemap_path, select = c("id", "gene"))
expr[, gene_symbol := probemap$gene[match(Ensembl_ID, probemap$id)]]
expr <- expr[!is.na(gene_symbol) & nzchar(gene_symbol)]
expr <- expr[!duplicated(gene_symbol)]
symbols <- expr$gene_symbol
expr[, c("Ensembl_ID", "gene_symbol") := NULL]
log2_matrix <- as.matrix(expr)
storage.mode(log2_matrix) <- "double"
rownames(log2_matrix) <- symbols
fpkm_matrix <- 2^log2_matrix - 1
roundtrip_error <- max(abs(log2(fpkm_matrix + 1) - log2_matrix))
recorded_error <- as.numeric(transform_audit[item == "roundtrip_max_abs_error", value])
add_check("V11", "FPKM-UQ inverse-transform round trip independently recomputed",
          format(roundtrip_error, digits = 8), "<1e-10 and recorded value",
          roundtrip_error < 1e-10 && abs(roundtrip_error - recorded_error) < 1e-14)

recalc_ids <- c(
  "P06__CAF_S03__positive_markers",
  "P06__CAF_S01__positive_markers",
  "P05__Macrophage_myeloid__BA_S03__orthogonal_top50",
  "P05__Dendritic__BA_S02__orthogonal_top50",
  "P05__NK__BA_S03__orthogonal_top50"
)
recalc_nes <- corto::ssgsea(fpkm_matrix, signature_sets[recalc_ids],
                            scale = TRUE, minsize = 2)
recalc_nes <- as.matrix(recalc_nes)
if (nrow(recalc_nes) != length(recalc_ids)) recalc_nes <- t(recalc_nes)
rownames(recalc_nes) <- recalc_ids
colnames(recalc_nes) <- patient_map$sample_id
stored_nes <- t(as.matrix(scores[, ..recalc_ids]))
colnames(stored_nes) <- scores$sample_id
rownames(stored_nes) <- recalc_ids
score_max_diff <- max(abs(recalc_nes[, patient_map$sample_id, drop = FALSE] -
                            stored_nes[, patient_map$sample_id, drop = FALSE]))
add_check("V12", "Corto scores independently recalculated on 5 frozen signatures",
          format(score_max_diff, digits = 8), "<1e-12", score_max_diff < 1e-12)

score_matrix <- t(as.matrix(scores[, ..signature_order]))
rownames(score_matrix) <- signature_order
colnames(score_matrix) <- scores$sample_id
enpp1_vector <- setNames(enpp1_expression$ENPP1_log2_FPKM_UQ_plus_1,
                         enpp1_expression$sample_id)[scores$sample_id]
recalc_enpp1 <- rbindlist(lapply(signature_order, function(id) {
  x <- as.numeric(enpp1_vector)
  y <- as.numeric(score_matrix[id, ])
  pe <- suppressWarnings(cor.test(x, y, method = "pearson", exact = FALSE))
  sp <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))
  data.table(signature_id = id, pearson_r = unname(pe$estimate),
             pearson_p = pe$p.value, spearman_rho = unname(sp$estimate),
             spearman_p = sp$p.value)
}))
joined_enpp1 <- merge(enpp1_cor, recalc_enpp1, by = "signature_id",
                      suffixes = c("_stored", "_recalc"), sort = FALSE)
enpp1_max_diff <- max(abs(c(
  joined_enpp1$pearson_r_stored - joined_enpp1$pearson_r_recalc,
  joined_enpp1$pearson_p_stored - joined_enpp1$pearson_p_recalc,
  joined_enpp1$spearman_rho_stored - joined_enpp1$spearman_rho_recalc,
  joined_enpp1$spearman_p_stored - joined_enpp1$spearman_p_recalc
)))
add_check("V13", "ENPP1-signature Pearson/Spearman table independently recalculated",
          format(enpp1_max_diff, digits = 8), "<1e-12", enpp1_max_diff < 1e-12)

expected_pairs <- choose(length(signature_order), 2L)
add_check("V14", "All signature pairs enumerated once",
          nrow(pair_cor), expected_pairs,
          nrow(pair_cor) == expected_pairs &&
            uniqueN(pair_cor[, paste(signature_1, signature_2, sep = "||")]) == expected_pairs)

pair_subset <- pair_cor[seq_len(min(10L, .N))]
pair_diffs <- vapply(seq_len(nrow(pair_subset)), function(i) {
  x <- as.numeric(score_matrix[pair_subset$signature_1[[i]], ])
  y <- as.numeric(score_matrix[pair_subset$signature_2[[i]], ])
  pe <- suppressWarnings(cor.test(x, y, method = "pearson", exact = FALSE))
  sp <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))
  max(abs(c(unname(pe$estimate) - pair_subset$pearson_r[[i]],
            pe$p.value - pair_subset$pearson_p[[i]],
            unname(sp$estimate) - pair_subset$spearman_rho[[i]],
            sp$p.value - pair_subset$spearman_p[[i]])))
}, numeric(1L))
pair_max_diff <- max(pair_diffs)
add_check("V15", "Deterministic signature-pair correlations independently recalculated",
          format(pair_max_diff, digits = 8), "<1e-12", pair_max_diff < 1e-12)

survival_recalc <- rbindlist(lapply(recalc_ids, function(id) {
  dat <- patient_map[, .(sample_id, OS_time_days, OS_event)]
  dat[, score := as.numeric(score_matrix[id, sample_id])]
  dat <- dat[is.finite(OS_time_days) & OS_time_days > 0 &
               OS_event %in% c(0L, 1L) & is.finite(score)]
  cutoff <- median(dat$score)
  dat[, group := fifelse(score < cutoff, "Depleted",
                         fifelse(score > cutoff, "Enriched", "Median_tie"))]
  dat <- dat[group != "Median_tie"]
  dat[, group := factor(group, levels = c("Depleted", "Enriched"))]
  fit <- survfit(Surv(OS_time_days, OS_event) ~ group, data = dat)
  p <- survminer::surv_pvalue(fit, data = dat)$pval[[1L]]
  cox <- summary(coxph(Surv(OS_time_days, OS_event) ~ group,
                       data = dat, ties = "efron"))
  data.table(signature_id = id, median_cutoff = cutoff, logrank_p = p,
             cox_HR_enriched_vs_depleted = unname(cox$conf.int[1L, "exp(coef)"]))
}))
surv_join <- merge(survival_results, survival_recalc, by = "signature_id",
                   suffixes = c("_stored", "_recalc"), sort = FALSE)
survival_max_diff <- max(abs(c(
  surv_join$median_cutoff_stored - surv_join$median_cutoff_recalc,
  surv_join$logrank_p_stored - surv_join$logrank_p_recalc,
  surv_join$cox_HR_enriched_vs_depleted_stored -
    surv_join$cox_HR_enriched_vs_depleted_recalc
)))
add_check("V16", "Median split/log-rank/Cox independently recalculated on 5 signatures",
          format(survival_max_diff, digits = 8), "<1e-12", survival_max_diff < 1e-12)

bh_diff <- max(abs(c(
  p.adjust(survival_results$logrank_p, method = "BH") - survival_results$logrank_BH,
  p.adjust(survival_results$cox_p, method = "BH") - survival_results$cox_BH,
  p.adjust(enpp1_cor$pearson_p, method = "BH") - enpp1_cor$pearson_BH,
  p.adjust(enpp1_cor$spearman_p, method = "BH") - enpp1_cor$spearman_BH
)))
add_check("V17", "BH columns exactly recomputed", format(bh_diff, digits = 8),
          "<1e-14", bh_diff < 1e-14)

plot_files <- list.files(output_dir, recursive = TRUE, full.names = TRUE,
                         pattern = "\\.(png|pdf|svg|jpg|jpeg|tif|tiff)$",
                         ignore.case = TRUE)
add_check("V18", "No plot files created", length(plot_files), 0L,
          length(plot_files) == 0L)

required_outputs <- c(
  "qc/patient_mapping.tsv",
  "qc/expression_transform_audit.tsv",
  "qc/signature_coverage.tsv",
  "scores/tcga_hnsc_corto_ssgsea_scores.tsv.gz",
  "scores/tcga_hnsc_enpp1_expression.tsv",
  "correlation/enpp1_signature_correlations.tsv",
  "correlation/signature_pair_correlations.tsv.gz",
  "survival/os_survival_results.tsv",
  "objects/P10_projection_core.rds",
  "provenance/runtime_versions.tsv",
  "provenance/method_ledger.tsv"
)
output_exists <- file.exists(file.path(output_dir, required_outputs))
add_check("V19", "Declared numerical/object outputs present",
          sprintf("%d/%d", sum(output_exists), length(output_exists)),
          sprintf("%d/%d", length(output_exists), length(output_exists)), all(output_exists))

add_check("V20", "Run summary reports full mode and zero plots",
          sprintf("mode=%s plots=%s", run_summary$mode, run_summary$plots_created),
          "mode=full plots=0", identical(run_summary$mode, "full") &&
            identical(as.integer(run_summary$plots_created), 0L))

fwrite(checks, file.path(verification_dir, "independent_verification.tsv"),
       sep = "\t", quote = FALSE, na = "NA")
verification_summary <- list(
  phase_id = "P10",
  verification_status = if (all(checks$status == "PASS")) "PASS" else "FAIL",
  checks = nrow(checks),
  passed = sum(checks$status == "PASS"),
  failed = sum(checks$status == "FAIL"),
  exact_corto_version = as.character(packageVersion("corto")),
  full_score_recalculation_signatures = length(recalc_ids),
  score_max_abs_difference = score_max_diff,
  survival_max_abs_difference = survival_max_diff,
  plots_created = length(plot_files)
)
write_yaml(verification_summary,
           file.path(verification_dir, "independent_verification_summary.yaml"))

if (!all(checks$status == "PASS")) {
  print(checks[status == "FAIL"])
  stop("P10 independent verification failed")
}

cat(sprintf("P10 independent verification PASS: %d/%d\n",
            sum(checks$status == "PASS"), nrow(checks)))
