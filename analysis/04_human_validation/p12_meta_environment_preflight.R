options(stringsAsFactors = FALSE, warn = 1)

script_path <- function() {
  arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  normalizePath(sub("^--file=", "", arg), winslash = "/", mustWork = TRUE)
}

root <- normalizePath(file.path(dirname(script_path()), "..", ".."), winslash = "/", mustWork = TRUE)
out <- file.path(root, "计算分析结果_严格模板复现版", "P12_ici_validation", "_preflight", "meta")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(meta)
  library(survival)
  library(survminer)
  library(data.table)
  library(yaml)
})

x <- data.frame(response = c(0, 0, 1, 1), score = c(-1, -0.2, 0.2, 1))
glm_fit <- stats::glm(response ~ score, family = stats::binomial(), data = x)
if (!isTRUE(glm_fit$converged) || !all(is.finite(stats::coef(glm_fit)))) stop("glm real-call preflight failed")
meta_fit <- meta::metagen(
  TE = c(0.2, -0.1), seTE = c(0.15, 0.2), studlab = c("cohort_A", "cohort_B"),
  sm = "OR", common = FALSE, random = TRUE, method.tau = "REML"
)
if (!inherits(meta_fit, "metagen")) stop("meta::metagen real-call preflight failed")
surv_fit <- survival::survfit(survival::Surv(c(2, 4, 5, 7), c(1, 1, 0, 1)) ~ c("low", "low", "high", "high"))
if (!inherits(surv_fit, "survfit")) stop("survival real-call preflight failed")

versions <- data.frame(
  package = c("R", "meta", "survival", "survminer", "data.table", "yaml"),
  version = c(
    paste(R.version$major, R.version$minor, sep = "."),
    vapply(c("meta", "survival", "survminer", "data.table", "yaml"), function(p) as.character(packageVersion(p)), character(1))
  )
)
utils::write.table(versions, file.path(out, "package_versions.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"), useBytes = TRUE)
yaml::write_yaml(
  list(
    phase_id = "P12", stage = "meta_survival_environment_preflight", status = "PASS",
    real_calls = c("glm", "meta::metagen", "survival::survfit"), figures_written = 0L
  ),
  file.path(out, "preflight_status.yaml")
)
message("P12 meta/survival environment preflight PASS")
