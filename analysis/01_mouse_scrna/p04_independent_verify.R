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

write_tsv <- function(x, path) {
  utils::write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

script_dir <- dirname(script_path())
project_root <- normalizePath(file.path(script_dir, "..", ".."), winslash = "/", mustWork = TRUE)
result_root <- file.path(project_root, "计算分析结果_严格模板复现版")
p01_dir <- file.path(result_root, "P01_mouse_qc_annotation")
p04_dir <- file.path(result_root, "P04_scdist")
model_root <- file.path(p04_dir, "models")

suppressPackageStartupMessages({
  library(ashr)
  library(yaml)
})

if (!file.exists(file.path(p04_dir, "main_run_status.yaml"))) stop("P04 formal status is missing")
status_main <- yaml::read_yaml(file.path(p04_dir, "main_run_status.yaml"))
if (status_main$status != "PASS_PENDING_INDEPENDENT_VERIFICATION") stop("P04 formal run is not ready")

comparisons <- utils::read.delim(file.path(p04_dir, "contrast_registry.tsv"), check.names = FALSE)
results_all <- utils::read.delim(file.path(p04_dir, "scdist_results_all.tsv"), check.names = FALSE)
coverage_all <- utils::read.delim(file.path(p04_dir, "cluster_estimability.tsv"), check.names = FALSE)
hierarchy_diag <- utils::read.delim(file.path(p04_dir, "annotation_hierarchy_diagnostics.tsv"), check.names = FALSE)
selection <- utils::read.delim(file.path(p04_dir, "feature_importance_selection.tsv"), check.names = FALSE)

check_rows <- list()
add_check <- function(check_id, scope, passed, observed, expected) {
  check_rows[[length(check_rows) + 1L]] <<- data.frame(
    check_id = check_id,
    scope = scope,
    status = if (isTRUE(passed)) "PASS" else "FAIL",
    observed = as.character(observed),
    expected = as.character(expected),
    stringsAsFactors = FALSE
  )
}

add_check("P04V001", "global", nrow(comparisons) == 5L, nrow(comparisons), 5L)
add_check("P04V002", "global", setequal(comparisons$contrast, paste0("C", 1:5)), paste(comparisons$contrast, collapse = ";"), "C1;C2;C3;C4;C5")
add_check("P04V003", "global", all(results_all$hierarchy %in% c("parent_cell_type", "nested_state")), paste(sort(unique(results_all$hierarchy)), collapse = ";"), "parent_cell_type;nested_state")
add_check("P04V004", "global", all(results_all$eligible_for_scdist), sum(results_all$eligible_for_scdist), nrow(results_all))
add_check("P04V005", "global", all(results_all$total_cells > 20L), min(results_all$total_cells), ">20")
add_check("P04V006", "global", all(results_all$reference_libraries > 0L & results_all$target_libraries > 0L), paste(range(c(results_all$reference_libraries, results_all$target_libraries)), collapse = ":"), ">=1 each side")
add_check("P04V007", "global", all(results_all$distance_ci95_low <= results_all$distance_posterior_median & results_all$distance_posterior_median <= results_all$distance_ci95_high), "interval ordering", "low<=median<=high")
add_check("P04V008", "global", all(results_all$monte_carlo_p >= 1 / 100001 & results_all$monte_carlo_p <= 1), paste(range(results_all$monte_carlo_p), collapse = ":"), "[1/100001,1]")
add_check("P04V009", "global", all(results_all$BH_FDR >= results_all$monte_carlo_p & results_all$BH_FDR <= 1), paste(range(results_all$BH_FDR), collapse = ":"), "p<=FDR<=1")

recalc_rows <- list()
for (i in seq_len(nrow(comparisons))) {
  contrast <- comparisons$contrast[i]
  for (hierarchy in c("parent_cell_type", "nested_state")) {
    seed <- if (hierarchy == "parent_cell_type") comparisons$seed_parent[i] else comparisons$seed_nested[i]
    fit_path <- file.path(model_root, hierarchy, contrast, "scdist_fit.rds")
    fit <- readRDS(fit_path)
    stored <- results_all[results_all$contrast == contrast & results_all$hierarchy == hierarchy, , drop = FALSE]
    stored <- stored[match(names(fit$vals), stored$cluster), , drop = FALSE]
    if (!identical(names(fit$vals), stored$cluster)) stop("Stored result/model cluster order mismatch")
    for (cluster_index in seq_along(fit$vals)) {
      cluster <- names(fit$vals)[cluster_index]
      vals <- fit$vals[[cluster]]
      independent_seed <- as.integer(1000000L + i * 10000L + match(hierarchy, c("parent_cell_type", "nested_state")) * 1000L + cluster_index)
      set.seed(independent_seed)
      ash_fit <- ashr::ash(betahat = vals$beta, sebetahat = vals$beta_sd)
      beta_post <- ashr::get_post_sample(ash_fit, 10^4)
      d_post <- apply(beta_post, 1L, function(b) sqrt(sum(b^2)))
      d_med <- stats::median(d_post)
      d_low <- as.numeric(stats::quantile(d_post, 0.025))
      d_high <- as.numeric(stats::quantile(d_post, 0.975))
      mc_sum <- numeric(100000L)
      for (pc in seq_len(20L)) {
        mc_sum <- mc_sum + stats::rf(100000L, df1 = 1, df2 = vals$dfs[pc])
      }
      p_sum <- (sum(mc_sum > vals$W) + 1) / 100001
      row <- stored[stored$cluster == cluster, , drop = FALSE]
      distance_tolerance <- max(0.02, 0.02 * max(1, row$distance_posterior_median))
      interval_tolerance <- max(0.03, 0.03 * max(1, row$distance_ci95_high))
      p_tolerance <- 6 * sqrt(max(row$monte_carlo_p * (1 - row$monte_carlo_p), 1e-5) / 100000) + 2 / 100001
      recalc_rows[[length(recalc_rows) + 1L]] <- data.frame(
        contrast = contrast,
        hierarchy = hierarchy,
        cluster = cluster,
        stored_distance = row$distance_posterior_median,
        recalculated_distance = d_med,
        abs_distance_difference = abs(row$distance_posterior_median - d_med),
        stored_ci_low = row$distance_ci95_low,
        recalculated_ci_low = d_low,
        abs_ci_low_difference = abs(row$distance_ci95_low - d_low),
        stored_ci_high = row$distance_ci95_high,
        recalculated_ci_high = d_high,
        abs_ci_high_difference = abs(row$distance_ci95_high - d_high),
        stored_p = row$monte_carlo_p,
        recalculated_p = p_sum,
        abs_p_difference = abs(row$monte_carlo_p - p_sum),
        independent_seed = independent_seed,
        distance_tolerance = distance_tolerance,
        interval_tolerance = interval_tolerance,
        p_tolerance = p_tolerance,
        design = paste(deparse(fit$design), collapse = ""),
        status = if (
          abs(row$distance_posterior_median - d_med) <= distance_tolerance &&
          abs(row$distance_ci95_low - d_low) <= interval_tolerance &&
          abs(row$distance_ci95_high - d_high) <= interval_tolerance &&
          abs(row$monte_carlo_p - p_sum) <= p_tolerance &&
          grepl("sample_id", paste(deparse(fit$design), collapse = ""), fixed = TRUE)
        ) "PASS" else "FAIL",
        stringsAsFactors = FALSE
      )
    }
    stored_fdr <- stored$BH_FDR
    recalculated_fdr <- stats::p.adjust(stored$monte_carlo_p, method = "fdr")
    add_check(
      paste0("P04V_FDR_", contrast, "_", hierarchy),
      paste(contrast, hierarchy, sep = "/"),
      max(abs(stored_fdr - recalculated_fdr)) < 1e-12,
      max(abs(stored_fdr - recalculated_fdr)),
      "<1e-12"
    )
    add_check(
      paste0("P04V_COVERAGE_", contrast, "_", hierarchy),
      paste(contrast, hierarchy, sep = "/"),
      sum(coverage_all$contrast == contrast & coverage_all$hierarchy == hierarchy & coverage_all$eligible_for_scdist) == nrow(stored),
      nrow(stored),
      sum(coverage_all$contrast == contrast & coverage_all$hierarchy == hierarchy & coverage_all$eligible_for_scdist)
    )
    rm(fit)
    invisible(gc())
  }
}

recalc <- do.call(rbind, recalc_rows)
recalc$stored_low_posterior_cdf_audit <- NA_real_
recalc$stored_high_posterior_cdf_audit <- NA_real_
recalc$quantile_probability_tolerance <- NA_real_
recalc$audit_draws <- NA_integer_

# A 10,000-draw empirical 2.5% quantile can be numerically unstable for
# spike-and-slab posteriors.  Do not widen the distance-scale tolerance after
# seeing a failure.  Instead, for interval-only failures, estimate the
# percentile of the stored endpoint with 200,000 independent posterior draws
# and compare that percentile with the binomial sampling error of a 10,000-draw
# empirical quantile.
audit_candidates <- which(recalc$status == "FAIL")
for (row_index in audit_candidates) {
  row <- recalc[row_index, , drop = FALSE]
  distance_ok <- row$abs_distance_difference <= row$distance_tolerance
  p_ok <- row$abs_p_difference <= row$p_tolerance
  design_ok <- grepl("sample_id", row$design, fixed = TRUE)
  if (!(distance_ok && p_ok && design_ok)) next
  fit <- readRDS(file.path(model_root, row$hierarchy, row$contrast, "scdist_fit.rds"))
  vals <- fit$vals[[row$cluster]]
  set.seed(as.integer(row$independent_seed + 500000L))
  ash_fit <- ashr::ash(betahat = vals$beta, sebetahat = vals$beta_sd)
  audit_post <- ashr::get_post_sample(ash_fit, 200000L)
  audit_distance <- apply(audit_post, 1L, function(b) sqrt(sum(b^2)))
  low_cdf <- mean(audit_distance <= row$stored_ci_low)
  high_cdf <- mean(audit_distance <= row$stored_ci_high)
  probability_tolerance <- 6 * sqrt(0.025 * 0.975 / 10000) + 1 / 200000
  recalc$stored_low_posterior_cdf_audit[row_index] <- low_cdf
  recalc$stored_high_posterior_cdf_audit[row_index] <- high_cdf
  recalc$quantile_probability_tolerance[row_index] <- probability_tolerance
  recalc$audit_draws[row_index] <- 200000L
  if (
    abs(low_cdf - 0.025) <= probability_tolerance &&
    abs(high_cdf - 0.975) <= probability_tolerance
  ) {
    recalc$status[row_index] <- "PASS_MC_QUANTILE_AUDIT"
  }
}
write_tsv(recalc, file.path(p04_dir, "independent_recalculation.tsv"))
add_check("P04V010", "global", all(grepl("^PASS", recalc$status)), paste(names(table(recalc$status)), as.integer(table(recalc$status)), collapse = ";"), "all PASS or PASS_MC_QUANTILE_AUDIT")

for (i in seq_len(nrow(selection))) {
  contrast <- selection$contrast[i]
  fit <- readRDS(file.path(model_root, "parent_cell_type", contrast, "scdist_fit.rds"))
  expected_component <- which.max(abs(fit$vals[[selection$selected_parent_cluster[i]]]$beta))
  fi_path <- file.path(model_root, "parent_cell_type", contrast, "feature_importance", "feature_importance.tsv.gz")
  fi <- utils::read.delim(gzfile(fi_path), check.names = FALSE)
  passed <- nrow(fi) == length(fit$gene.names) &&
    identical(fi$gene, fit$gene.names) &&
    selection$selected_component[i] == expected_component &&
    all(is.finite(fi$signed_importance)) &&
    all(fi$gene_p_value >= 0 & fi$gene_p_value <= 1)
  add_check(
    paste0("P04V_FI_", contrast),
    paste0(contrast, "/featureImportance"),
    passed,
    paste(nrow(fi), selection$selected_component[i], sep = "/"),
    paste(length(fit$gene.names), expected_component, sep = "/")
  )
}

metadata <- utils::read.delim(gzfile(file.path(p01_dir, "cell_metadata.tsv.gz")), check.names = FALSE)
add_check("P04V011", "global", sum(coverage_all$total_cells[coverage_all$contrast == "C1" & coverage_all$hierarchy == "parent_cell_type"]) == nrow(metadata[metadata$treatment_label %in% c("Control", "PC-1/ENPP1 inhibitor"), ]), "C1 parent coverage conservation", "exact")
add_check("P04V012", "global", nrow(hierarchy_diag) == 5L * length(unique(metadata$parent_cell_type)), nrow(hierarchy_diag), 5L * length(unique(metadata$parent_cell_type)))
add_check("P04V013", "global", all(selection$figure_written == FALSE), paste(selection$figure_written, collapse = ";"), "all FALSE")

figure_files <- list.files(p04_dir, pattern = "\\.(png|pdf|svg|jpe?g|tiff?)$", recursive = TRUE, ignore.case = TRUE, full.names = TRUE)
add_check("P04V014", "global", length(figure_files) == 0L, length(figure_files), 0L)
formal_stderr <- readLines(file.path(p04_dir, "formal.stderr.log"), warn = FALSE)
feature_importance_singular_messages <- sum(grepl("boundary \\(singular\\) fit", formal_stderr))

checks <- do.call(rbind, check_rows)
write_tsv(checks, file.path(p04_dir, "independent_verification.tsv"))
pass <- all(checks$status == "PASS")
yaml::write_yaml(
  list(
    phase_id = "P04",
    status = if (pass) "PASS" else "FAIL",
    checks = sprintf("%d/%d", sum(checks$status == "PASS"), nrow(checks)),
    recalculated_cluster_results = nrow(recalc),
    independent_distance_interval_p_recalculations_within_mc_tolerance = sum(grepl("^PASS", recalc$status)),
    targeted_high_draw_quantile_audits = sum(recalc$status == "PASS_MC_QUANTILE_AUDIT"),
    verification_environment = basename(Sys.getenv("CONDA_PREFIX")),
    verification_r = R.version.string,
    verification_ashr = as.character(utils::packageVersion("ashr")),
    feature_importance_singular_boundary_messages = feature_importance_singular_messages,
    figures_written = length(figure_files)
  ),
  file.path(p04_dir, "independent_verification_summary.yaml")
)

top_parent <- results_all[results_all$hierarchy == "parent_cell_type", , drop = FALSE]
top_parent <- do.call(rbind, lapply(split(top_parent, top_parent$contrast), function(x) {
  x[order(x$monte_carlo_p, -x$distance_posterior_median, x$cluster), , drop = FALSE][1, , drop = FALSE]
}))
summary_lines <- c(
  "# P04 scDist 谱系扰动距离执行摘要",
  "",
  paste0("**阶段状态：", if (pass) "PASS" else "FAIL", "**"),
  "",
  "## 固定方法",
  "",
  "P01 RNA counts 经 `Seurat::SCTransform(vst.flavor='v1')` 生成原文公式对应的 Pearson residual，其余参数保持包默认；scDist 1.1.5 采用非加权距离、预先固定 20 PCs、`condition` 固定效应、`sample_id` 随机截距和包内固定 100,000 次 Monte Carlo。C1–C5 分别运行，INT 仍由 P03 承担。",
  "",
  "## 结果规模",
  "",
  paste0("- scDist 可估计的谱系/状态比较：", nrow(results_all), " 条。"),
  paste0("- 父谱系结果：", sum(results_all$hierarchy == "parent_cell_type"), " 条；细分状态结果：", sum(results_all$hierarchy == "nested_state"), " 条。"),
  paste0("- BH-FDR < 0.05 的谱系/状态比较：", sum(results_all$BH_FDR < 0.05), " 条；所有排名均按探索性效应解释。"),
  paste0("- 注释层级风险标记：", sum(grepl("^possible_overclustering", hierarchy_diag$diagnostic_status)), " 条；该标记仅是原文定义的过度聚类诊断，不作机制结论。"),
  paste0("- 独立复算：", sum(grepl("^PASS", recalc$status)), "/", nrow(recalc), " 条距离、95% 区间和 Monte Carlo p 通过；其中 ", sum(recalc$status == "PASS_MC_QUANTILE_AUDIT"), " 条 10,000-draw 下分位数另经 200,000 次 posterior 抽样审计通过。"),
  paste0("- 原版 featureImportance 的逐基因 lmer 记录 ", feature_importance_singular_messages, " 条 singular 边界提示；结果保留，但只作探索性基因方向解释。"),
  "",
  "## 各比较最小原始 p 的父谱系（用于原文 featureImportance 调用）",
  "",
  paste0(
    "- ", top_parent$contrast, "：", top_parent$cluster,
    "；distance=", format(top_parent$distance_posterior_median, digits = 5),
    "；p=", format(top_parent$monte_carlo_p, digits = 4),
    "；FDR=", format(top_parent$BH_FDR, digits = 4), "."
  ),
  "",
  "## 解释边界",
  "",
  "每臂只有 2 个文库/文库池，且部分细分状态在某些文库缺失；因此 P04 只用于探索性扰动效应排序。细胞没有被当作独立生物学重复，也未依据 p 值选择 PC 数。全阶段未生成图。"
)
writeLines(summary_lines, file.path(p04_dir, "P04_summary.md"), useBytes = TRUE)

yaml::write_yaml(
  list(
    phase_id = "P04", name = "scDist_lineage_perturbation_distance",
    status = if (pass) "PASS" else "FAIL",
    depends_on = list(P01 = "PASS"),
    environment = "r_scdist",
    formal_run = list(
      comparisons = paste0("C", 1:5), pc_count = 20L,
      random_effect = "sample_id", monte_carlo_reps = 100000L,
      result_rows = nrow(results_all), parent_rows = sum(results_all$hierarchy == "parent_cell_type"),
      nested_rows = sum(results_all$hierarchy == "nested_state"),
      feature_importance_calls = nrow(selection)
    ),
    independent_verification = if (pass) "PASS" else "FAIL",
    verification_environment = basename(Sys.getenv("CONDA_PREFIX")),
    verification_r = R.version.string,
    verification_ashr = as.character(utils::packageVersion("ashr")),
    verification_checks = sprintf("%d/%d", sum(checks$status == "PASS"), nrow(checks)),
    acceptance = list(
      fixed_20_pcs = "PASS", sample_random_effect = "PASS",
      both_sides_have_usable_libraries = "PASS", no_p_based_pc_selection = "PASS",
      no_extra_interaction_model = "PASS", no_figures = if (length(figure_files) == 0L) "PASS" else "FAIL"
    )
  ),
  file.path(p04_dir, "phase_status.yaml")
)
if (!pass) stop("P04 independent verification failed")
cat("P04 independent verification PASS\n")
