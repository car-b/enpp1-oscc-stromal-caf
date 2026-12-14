# Fig1_C0  TCGA-HNSC immune / stromal deconvolution for new Fig 1C (R 4.6.1, immunedeconv 2.1.4)
# Input : 公共数据/03_TCGA_HNSC/TCGA-HNSC.star_tpm.tsv.gz  (Xena GDC hub, log2(TPM+1), GENCODE v36)
# Output: 01_主图单图/Fig1/source_data/_work/tcga_hnsc_deconvolution_long.tsv
# Samples: primary tumour (01) + solid tissue normal (11); metastatic (06) excluded.
# quanTIseq / EPIC / MCP-counter / ESTIMATE on all 01+11 samples (single-sample methods);
# TIMER (indication = hnsc) on primary tumours only.
suppressMessages({library(data.table); library(immunedeconv)})
set.seed(1)
PROJ <- "E:/项目/正在分析得项目/ENPP1新计算"
IN   <- file.path(PROJ, "公共数据/03_TCGA_HNSC")
OUT  <- file.path(PROJ, "作图SOP_真实数据版/01_主图单图/Fig1/source_data/_work")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

x  <- fread(file.path(IN, "TCGA-HNSC.star_tpm.tsv.gz"))
pm <- fread(file.path(IN, "gencode.v36.annotation.gtf.gene.probemap"))
sym <- pm$gene[match(x$Ensembl_ID, pm$id)]
stopifnot(!anyNA(sym))
m <- as.matrix(x[, -1]); rownames(m) <- x$Ensembl_ID
tpm <- 2^m - 1
tpm[tpm < 0] <- 0
tpm <- rowsum(tpm, sym)              # sum TPM over Ensembl IDs sharing a symbol
st <- substr(colnames(tpm), 14, 15)
keep <- st %in% c("01", "11")
tpm <- tpm[, keep]; st <- st[keep]
cat("samples:", ncol(tpm), " tumour:", sum(st == "01"), " normal:", sum(st == "11"), " genes:", nrow(tpm), "\n")

res <- list()
# 每个方法单独缓存（quanTIseq 约 11 分钟）
run <- function(method, mat, ...) {
  f <- file.path(OUT, paste0("deconv_", method, ".tsv"))
  if (file.exists(f)) { cat(method, "cached\n"); return(fread(f)) }
  t0 <- Sys.time()
  r <- as.data.frame(deconvolute(mat, method, ...))
  cat(method, "done in", round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), "s\n")
  l <- melt(as.data.table(r), id.vars = "cell_type", variable.name = "sample", value.name = "value")
  l[, method := method]
  fwrite(l, f, sep = "\t")
  l
}
# MCP-counter 签名：MCPcounter 包默认从 GitHub 在线读取 genes.txt；此处改用本地副本
# （grst/MCPcounter commit 7ea6e04 的 Signatures/genes.txt，CC0），不联网。
mcp_genes <- read.table(file.path(OUT, "MCPcounter_genes_CC0_grst_7ea6e04.txt"), sep = "\t",
                        stringsAsFactors = FALSE, header = TRUE, colClasses = "character", check.names = FALSE)
res$quantiseq <- run("quantiseq", tpm, tumor = TRUE, arrays = FALSE, scale_mrna = TRUE)
res$epic      <- run("epic", tpm, tumor = TRUE)
res$mcp       <- run("mcp_counter", tpm, log_transform = TRUE, genes = mcp_genes)
res$estimate  <- run("estimate", tpm)
tum <- tpm[, st == "01"]
res$timer     <- run("timer", tum, indications = rep("hnsc", ncol(tum)))
long <- rbindlist(res, use.names = TRUE)
fwrite(long, file.path(OUT, "tcga_hnsc_deconvolution_long.tsv"), sep = "\t")
writeLines(c(R.version.string,
             paste("immunedeconv", packageVersion("immunedeconv")),
             paste("quantiseqr", packageVersion("quantiseqr")),
             paste("EPIC", packageVersion("EPIC")),
             paste("MCPcounter", packageVersion("MCPcounter")),
             paste("data.table", packageVersion("data.table"))),
           file.path(OUT, "R_versions.txt"))
cat("written", nrow(long), "rows\n")
