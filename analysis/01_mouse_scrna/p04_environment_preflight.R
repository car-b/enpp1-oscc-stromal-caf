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

script_dir <- dirname(script_path())
project_root <- normalizePath(file.path(script_dir, "..", ".."), winslash = "/", mustWork = TRUE)
plan_root <- file.path(project_root, "计算分析计划_严格模板复现版")
result_root <- file.path(project_root, "计算分析结果_严格模板复现版")
out_dir <- file.path(result_root, "P04_scdist", "_preflight")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

required_packages <- c(
  "scDist", "sctransform", "Seurat", "lme4", "lmerTest", "irlba",
  "ashr", "Matrix", "ggplot2", "ggpubr", "ggraph", "data.table",
  "ggrepel", "yaml", "digest"
)

load_rows <- lapply(required_packages, function(pkg) {
  ok <- requireNamespace(pkg, quietly = TRUE)
  data.frame(
    package = pkg,
    installed = ok,
    version = if (ok) as.character(utils::packageVersion(pkg)) else NA_character_,
    stringsAsFactors = FALSE
  )
})
load_table <- do.call(rbind, load_rows)
utils::write.table(
  load_table,
  file.path(out_dir, "package_load_validation.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
if (!all(load_table$installed)) {
  stop("Missing required packages: ", paste(load_table$package[!load_table$installed], collapse = ", "))
}
if (as.character(utils::packageVersion("scDist")) != "1.1.5") {
  stop("scDist version must be 1.1.5")
}

suppressPackageStartupMessages(library(scDist))
set.seed(2026080900)
tiny_counts <- matrix(
  stats::rpois(200L * 120L, lambda = 2),
  nrow = 200L,
  dimnames = list(paste0("tiny_gene_", seq_len(200L)), paste0("tiny_cell_", seq_len(120L)))
)
tiny_object <- Seurat::CreateSeuratObject(tiny_counts)
tiny_sct <- Seurat::SCTransform(tiny_object, vst.flavor = "v1", verbose = FALSE)
tiny_residuals <- SeuratObject::LayerData(tiny_sct, assay = "SCT", layer = "scale.data")
if (ncol(tiny_residuals) != 120L || nrow(tiny_residuals) < 20L || any(!is.finite(tiny_residuals))) {
  stop("scTransform v1 Pearson residual smoke test failed")
}
set.seed(1126490984)
sim <- scDist::simData(nct = 2, J = 25, N1 = 2, N2 = 2)
rownames(sim$Y) <- paste0("gene_", seq_len(nrow(sim$Y)))
sim$meta.data$response <- factor(sim$meta.data$response, levels = c(0, 1))
sim$meta.data$patient <- factor(sim$meta.data$patient)

set.seed(2026080901)
fit <- scDist::scDist(
  normalized_counts = sim$Y,
  meta.data = sim$meta.data,
  fixed.effects = "response",
  random.effects = "patient",
  clusters = "clusters",
  d = 20,
  truncate = FALSE,
  min.count.per.cell = 20,
  weights = NULL
)
if (nrow(fit$results) != 2L || !all(is.finite(as.matrix(fit$results)))) {
  stop("Official scDist simulation did not return two finite cluster results")
}

sim$meta.data$cell_type <- sim$meta.data$clusters
selected_cluster <- rownames(fit$results)[1]
feature_capture <- utils::capture.output(
  fi <- scDist::featureImportance(
    expr = sim$Y,
    meta.data = sim$meta.data,
    scd = fit,
    cluster = selected_cluster,
    component = 1
  )
)
writeLines(feature_capture, file.path(out_dir, "featureImportance_console.log"), useBytes = TRUE)
if (length(fi$FI) != nrow(sim$Y) || length(fi$pval) != nrow(sim$Y)) {
  stop("featureImportance output contract failed")
}
gene_plot <- scDist::distGenes(fit, cluster = selected_cluster, num_genes = 5)
if (!inherits(gene_plot, "ggplot")) stop("distGenes did not return a ggplot object")

formals_table <- data.frame(
  function_name = c("scDist", "featureImportance", "distGenes"),
  formal_arguments = c(
    paste(names(formals(scDist::scDist)), collapse = ";"),
    paste(names(formals(scDist::featureImportance)), collapse = ";"),
    paste(names(formals(scDist::distGenes)), collapse = ";")
  ),
  stringsAsFactors = FALSE
)
utils::write.table(
  formals_table,
  file.path(out_dir, "function_contracts.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

smoke_results <- data.frame(
  cluster = rownames(fit$results),
  fit$results,
  row.names = NULL,
  check.names = FALSE
)
utils::write.table(
  smoke_results,
  file.path(out_dir, "official_simulation_results.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

status <- list(
  phase_id = "P04",
  stage = "environment_preflight",
  status = "PASS",
  environment = "r_scdist",
  r_version = R.version.string,
  package_checks = sprintf("%d/%d", sum(load_table$installed), nrow(load_table)),
  scdist_version = as.character(utils::packageVersion("scDist")),
  scdist_official_simulation = "PASS",
  sctransform_v1_real_call = "PASS",
  featureImportance_real_call = "PASS",
  distGenes_real_call = "PASS",
  figures_written = 0L
)
yaml::write_yaml(status, file.path(out_dir, "preflight_status.yaml"))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"), useBytes = TRUE)
message("P04 environment preflight PASS")
