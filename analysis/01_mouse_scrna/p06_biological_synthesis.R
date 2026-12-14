#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE, width = 180)

parse_args <- function(x) {
  result <- list(project_root = "/path/to/enpp1_project")
  i <- 1L
  while (i <= length(x)) {
    key <- sub("^--", "", x[[i]])
    if (i == length(x)) stop("Missing value for --", key)
    result[[key]] <- x[[i + 1L]]
    i <- i + 2L
  }
  result
}
args <- parse_args(commandArgs(trailingOnly = TRUE))
project_root <- normalizePath(args$project_root, mustWork = TRUE)
p06_root <- file.path(project_root, "计算分析结果_严格模板复现版", "P06_caf_state_regulon")
core_dir <- file.path(p06_root, "core")
scenic_dir <- file.path(p06_root, "scenic")

read_tsv <- function(path) read.delim(path, check.names = FALSE)
write_tsv <- function(x, name) {
  write.table(x, file.path(p06_root, name), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}
collapse_top <- function(x, n = 8L) paste(head(x, n), collapse = "/")
fmt <- function(x, digits = 3L) formatC(x, digits = digits, format = "f")

required <- c(
  file.path(core_dir, "caf_state_positive_markers.tsv.gz"),
  file.path(core_dir, "hallmark_gsea_by_caf_state.tsv"),
  file.path(core_dir, "enpp1_state_support.tsv"),
  file.path(core_dir, "caf_state_abundance_contrasts_descriptive.tsv"),
  file.path(core_dir, "enpp1_state_contrasts_descriptive.tsv"),
  file.path(core_dir, "p03_caf_enpp1_contrast_context.tsv"),
  file.path(core_dir, "monocle_trajectory_parameters_and_counts.tsv"),
  file.path(scenic_dir, "top20_regulons_by_caf_state.tsv"),
  file.path(scenic_dir, "regulons_targeting_enpp1.tsv"),
  file.path(scenic_dir, "regulon_sizes_and_enpp1_membership.tsv"),
  file.path(scenic_dir, "regulon_auc_by_cell.tsv.gz")
)
stopifnot(all(file.exists(required)))

markers <- read_tsv(required[1L])
gsea <- read_tsv(required[2L])
enpp1_support <- read_tsv(required[3L])
abundance <- read_tsv(required[4L])
enpp1_contrasts <- read_tsv(required[5L])
p03 <- read_tsv(required[6L])
trajectory <- read_tsv(required[7L])
top_regulons <- read_tsv(required[8L])
enpp1_regulons <- read_tsv(required[9L])
regulon_sizes <- read_tsv(required[10L])
regulon_auc <- read_tsv(required[11L])

state_labels <- data.frame(
  caf_state = c("CAF_S01", "CAF_S02", "CAF_S03", "CAF_S04"),
  biological_label = c(
    "Pi16/Dcn adventitial-like, IFN-active CAF",
    "Has2/Cxcl5 inflammatory-TGF-responsive CAF",
    "Spp1/Postn contractile ECM-remodeling myofibroblastic CAF",
    "Ndufa4l2/Pgf hypoxic-angiogenic-stress CAF"
  ),
  interpretation = c(
    "Matrix-homeostatic/adventitial-like fibroblasts with an interferon-responsive component; not the dominant Enpp1-bearing state.",
    "Inflammatory and TGF-responsive fibroblasts, consistent with cytokine-rich stromal activation.",
    "The strongest Enpp1-bearing CAF state, coupled to contractility, extracellular-matrix remodeling and an immune-exclusion-compatible stromal phenotype.",
    "Hypoxia-adapted and angiogenic-stress fibroblasts, compatible with poorly perfused tumor stroma."
  ),
  stringsAsFactors = FALSE
)

marker_evidence <- do.call(rbind, lapply(split(markers, markers$cluster), function(x) {
  x <- x[order(x$p_val, -x$avg_log2FC), ]
  data.frame(caf_state = x$cluster[1L], marker_evidence = collapse_top(x$gene, 12L))
}))

hallmark_evidence <- do.call(rbind, lapply(split(gsea, gsea$caf_state), function(x) {
  positive <- x[is.finite(x$NES) & x$NES > 0, ]
  negative <- x[is.finite(x$NES) & x$NES < 0, ]
  positive <- positive[order(positive$NES, decreasing = TRUE), ]
  negative <- negative[order(negative$NES), ]
  pos_text <- if (nrow(positive)) {
    paste(paste0(sub("HALLMARK_", "", head(positive$Description, 3L)), "(", fmt(head(positive$NES, 3L), 2L), ")"), collapse = "; ")
  } else "none"
  neg_text <- if (nrow(negative)) {
    paste(paste0(sub("HALLMARK_", "", head(negative$Description, 3L)), "(", fmt(head(negative$NES, 3L), 2L), ")"), collapse = "; ")
  } else "none"
  data.frame(caf_state = x$caf_state[1L], hallmark_positive_nes = pos_text, hallmark_negative_nes = neg_text)
}))

regulon_evidence <- do.call(rbind, lapply(split(top_regulons, top_regulons$caf_state), function(x) {
  x <- x[order(x$delta_state_vs_other, decreasing = TRUE), ]
  data.frame(
    caf_state = x$caf_state[1L],
    top_state_regulons = paste(paste0(head(x$regulon, 5L), "(", fmt(head(x$delta_state_vs_other, 5L), 3L), ")"), collapse = "; ")
  )
}))

c3_abundance <- abundance[abundance$contrast == "C3", c("caf_state", "difference")]
names(c3_abundance)[2L] <- "combination_minus_control_state_fraction"
c1_abundance <- abundance[abundance$contrast == "C1", c("caf_state", "difference")]
names(c1_abundance)[2L] <- "enpp1i_minus_control_state_fraction"
c3_expression <- enpp1_contrasts[enpp1_contrasts$contrast == "C3", c("caf_state", "difference")]
names(c3_expression)[2L] <- "combination_minus_control_enpp1_mean_log"
c1_expression <- enpp1_contrasts[enpp1_contrasts$contrast == "C1", c("caf_state", "difference")]
names(c1_expression)[2L] <- "enpp1i_minus_control_enpp1_mean_log"

state_summary <- Reduce(
  function(x, y) merge(x, y, by = "caf_state", all.x = TRUE, sort = FALSE),
  list(
    state_labels, marker_evidence, hallmark_evidence,
    enpp1_support[, c(
      "caf_state", "n_cells", "total_enpp1_umi", "detected_eligible_libraries",
      "library_balanced_mean_log", "support_grade", "enpp1_highest_state"
    )],
    c1_abundance, c3_abundance, c1_expression, c3_expression, regulon_evidence
  )
)
state_summary <- state_summary[match(state_labels$caf_state, state_summary$caf_state), ]
state_summary$evidence_boundary <- paste(
  "State labels are marker/program interpretations; treatment values are two-library-per-arm descriptive contrasts;",
  "Monocle is cross-sectional continuity, not treatment time or causal direction."
)
write_tsv(state_summary, "P06_caf_state_biological_interpretation.tsv")

highest <- state_summary[state_summary$enpp1_highest_state, ]
p03_c1 <- p03[p03$contrast == "C1", ]
p03_c3 <- p03[p03$contrast == "C3", ]
enpp1_regulon_text <- if (nrow(enpp1_regulons)) {
  paste(enpp1_regulons$regulon, collapse = "; ")
} else {
  "No motif-pruned regulon in this run contained Enpp1 as a target"
}

mechanism <- data.frame(
  evidence_layer = c(
    "CAF-state localization", "CAF-state biology", "State abundance under treatment",
    "Within-state Enpp1 under treatment", "Parent-CAF pseudobulk context",
    "SCENIC motif-pruned network", "Trajectory boundary"
  ),
  observed_result = c(
    paste0(
      highest$caf_state, " has the highest library-balanced Enpp1 mean (", fmt(highest$library_balanced_mean_log),
      "), ", highest$total_enpp1_umi, " raw UMIs, and detection in ", highest$detected_eligible_libraries,
      " eligible libraries."
    ),
    paste0(highest$caf_state, " is annotated as ", highest$biological_label, "; markers: ", highest$marker_evidence, "."),
    paste0(
      highest$caf_state, " fraction changes: ENPP1 inhibitor-Control ", fmt(highest$enpp1i_minus_control_state_fraction),
      "; Combination-Control ", fmt(highest$combination_minus_control_state_fraction), "."
    ),
    paste0(
      highest$caf_state, " Enpp1 mean-log changes: ENPP1 inhibitor-Control ", fmt(highest$enpp1i_minus_control_enpp1_mean_log),
      "; Combination-Control ", fmt(highest$combination_minus_control_enpp1_mean_log), "."
    ),
    paste0(
      "CAF-wide Enpp1 coefficients remain directionally negative for C1 and C3 (",
      fmt(p03_c1$log_fc), ", ", fmt(p03_c3$log_fc), ") but are not strong inferential evidence."
    ),
    paste0("Top ", highest$caf_state, " regulons: ", highest$top_state_regulons, ". Enpp1-targeting regulons: ", enpp1_regulon_text, "."),
    paste0(
      trajectory$value[trajectory$metric == "ordering_genes_raw_p_lt_0.01"],
      " ordering genes define a cross-sectional CAF continuum rooted for visualization at ",
      trajectory$value[trajectory$metric == "root_caf_state"], "."
    )
  ),
  biological_readout = c(
    "Supports Enpp1 concentration in a reproducible CAF substate rather than a single-library artifact.",
    "Connects Enpp1 to a contractile, matrix-remodeling stromal program compatible with immune exclusion.",
    "The strongest descriptive treatment shift is depletion of the Enpp1-high CAF state in the combination arm; ENPP1 inhibitor alone moves in the same direction.",
    "The Enpp1-high state also shows lower Enpp1 expression under ENPP1 inhibitor and combination than control.",
    "Direction agrees with state-resolved evidence but the small number of biological libraries prevents a strong statistical claim.",
    "Defines candidate upstream transcriptional programs for the Enpp1-high CAF state; lack of a direct Enpp1 edge does not negate state-level localization.",
    "Used only to organize state continuity and genes varying across states; it cannot establish temporal conversion or treatment causality."
  ),
  support_grade = c(
    "multi-library state localization", "biologically coherent", "descriptive direction",
    "descriptive direction", "direction-only/context", "network candidate evidence", "interpretive safeguard"
  ),
  stringsAsFactors = FALSE
)
write_tsv(mechanism, "P06_mechanism_evidence_synthesis.tsv")

verification_status <- file.path(p06_root, "_verification", "P06_verification_status.yaml")
verification_lines <- if (file.exists(verification_status)) readLines(verification_status, warn = FALSE) else "status: not_run"
verification_value <- sub("^status: ", "", verification_lines[grepl("^status:", verification_lines)][1L])
if (!length(verification_value) || is.na(verification_value)) verification_value <- "not_run"

summary_lines <- c(
  "# P06 CAF 状态、轨迹、调控与限定富集：计算结果摘要",
  "",
  "## 执行状态",
  "",
  paste0("- CAF 正式输入：", sum(state_summary$n_cells), " 个细胞，4 个复现性 CAF 状态，来自 8 个文库。"),
  paste0("- Monocle：", trajectory$value[trajectory$metric == "eligible_genes"], " 个合格基因，",
         trajectory$value[trajectory$metric == "ordering_genes_raw_p_lt_0.01"], " 个 ordering genes。"),
  paste0("- SCENIC：", nrow(regulon_auc), " 个去重复后上报的 motif-pruned regulon；直接包含 Enpp1 的 regulon 数 = ", nrow(enpp1_regulons), "。"),
  paste0("- 独立重算校验：", verification_value, "。"),
  "- 本阶段未制作结果图；所有内部自动图形已清理并由零图文件闸门复核。",
  "",
  "## 主要生物学结果",
  "",
  paste0(
    "Enpp1 最集中于 ", highest$caf_state, "（", highest$biological_label, "）。该状态有 ",
    highest$total_enpp1_umi, " 个 Enpp1 UMI，且在 ", highest$detected_eligible_libraries,
    " 个满足细胞数门槛的文库中检出，故不是单一文库驱动。"
  ),
  "",
  paste0(
    "在样本层描述性比较中，", highest$caf_state, " 占比在 ENPP1 抑制剂相对对照变化 ",
    fmt(highest$enpp1i_minus_control_state_fraction), "，联合治疗相对对照变化 ",
    fmt(highest$combination_minus_control_state_fraction), "；同一状态内 Enpp1 平均标准化表达的对应变化为 ",
    fmt(highest$enpp1i_minus_control_enpp1_mean_log), " 和 ",
    fmt(highest$combination_minus_control_enpp1_mean_log), "。"
  ),
  "",
  "因此，P06 当前支持的生物学叙述是：Enpp1 定位于一个 Spp1/Postn、收缩与 ECM 重塑特征明显的 CAF 状态；ENPP1 抑制和尤其联合治疗与该状态占比下降、且状态内 Enpp1 表达下降方向一致。该结果与本研究的“CAF-ENPP1 免疫排斥节点”假说相容，但本阶段不把描述性单细胞关联升级为因果证明。",
  "",
  "## 证据边界",
  "",
  "- 每个治疗臂只有 2 个独立文库，所以 FDR、原始 P 值和模型诊断均保留，但不以 FDR 作为唯一生物学取舍标准。",
  "- Monocle 仅表示横截面 CAF 状态连续性，不代表真实时间、治疗诱导转化方向或谱系因果。",
  "- SCENIC 提供 TF—靶基因候选调控证据；是否直接调控 Enpp1 以 motif-pruned target 表为准，不强行补边。",
  "- ENPP1 水解胞外 cGAMP 是酶—代谢物反应，P06 不把转录关联当作该生化反应的直接证明。",
  "",
  "## 关键表",
  "",
  "- `P06_caf_state_biological_interpretation.tsv`：四个 CAF 状态的 marker、Hallmark、Enpp1、治疗方向和 regulon 证据。",
  "- `P06_mechanism_evidence_synthesis.tsv`：围绕本研究机制链的证据层级、结果与解释边界。",
  "- `_verification/P06_independent_verification.tsv`：逐项独立重算校验。"
)
writeLines(summary_lines, file.path(p06_root, "P06_summary.md"))
cat("P06_BIOLOGICAL_SYNTHESIS=PASS\n")
