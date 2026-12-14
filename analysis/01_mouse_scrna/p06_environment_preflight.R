#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  .libPaths(R.home("library"))
})

required_packages <- c(
  "Seurat", "SeuratWrappers", "batchelor", "monocle", "SCENIC",
  "GENIE3", "RcisTarget", "AUCell", "clusterProfiler", "GSVA",
  "org.Mm.eg.db", "NMF", "dynamicTreeCut", "Matrix", "data.table",
  "doRNG", "rngtools", "foreach", "iterators"
)

status <- do.call(rbind, lapply(required_packages, function(pkg) {
  load_error <- NA_character_
  ok <- tryCatch({
    loadNamespace(pkg)
    TRUE
  }, error = function(e) {
    load_error <<- conditionMessage(e)
    FALSE
  })
  data.frame(
    package = pkg,
    available = ok,
    version = if (ok) as.character(utils::packageVersion(pkg)) else NA_character_,
    load_error = load_error,
    stringsAsFactors = FALSE
  )
}))

write.table(status, row.names = FALSE, quote = FALSE, sep = "\t")

if (!all(status$available)) {
  stop("Missing packages: ", paste(status$package[!status$available], collapse = ", "))
}

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratWrappers)
  library(monocle)
})

required_functions <- list(
  SeuratWrappers = "RunFastMNN",
  monocle = c(
    "newCellDataSet", "differentialGeneTest", "reduceDimension", "orderCells"
  ),
  BiocGenerics = c("estimateSizeFactors", "estimateDispersions"),
  SCENIC = c(
    "geneFiltering", "initializeScenic", "runCorrelation", "runGenie3",
    "runSCENIC_1_coexNetwork2modules", "runSCENIC_2_createRegulons",
    "runSCENIC_3_scoreCells"
  ),
  GENIE3 = "GENIE3",
  RcisTarget = "importRankings",
  AUCell = c("AUCell_buildRankings", "AUCell_calcAUC"),
  clusterProfiler = c("enrichGO", "enrichKEGG"),
  GSVA = "gsva"
)

function_status <- do.call(rbind, lapply(names(required_functions), function(pkg) {
  do.call(rbind, lapply(required_functions[[pkg]], function(fun) {
    data.frame(
      package = pkg,
      function_name = fun,
      exported = fun %in% getNamespaceExports(pkg),
      stringsAsFactors = FALSE
    )
  }))
}))

write.table(function_status, row.names = FALSE, quote = FALSE, sep = "\t")
if (!all(function_status$exported)) {
  stop("Required function export gate failed")
}

set.seed(20260809)
toy_counts <- matrix(
  stats::rpois(30L * 24L, lambda = 2),
  nrow = 30L,
  dimnames = list(paste0("Gene", seq_len(30L)), paste0("Cell", seq_len(24L)))
)
toy_counts[seq_len(5L), seq_len(12L)] <- toy_counts[seq_len(5L), seq_len(12L)] + 5L
toy_seurat <- Seurat::CreateSeuratObject(toy_counts)
toy_seurat$sample_id <- rep(c("A", "B"), each = 12L)
toy_list <- Seurat::SplitObject(toy_seurat, split.by = "sample_id")
toy_list <- lapply(toy_list, function(x) {
  x <- Seurat::NormalizeData(x, verbose = FALSE)
  x <- Seurat::FindVariableFeatures(x, nfeatures = 20L, verbose = FALSE)
  x
})
toy_mnn <- SeuratWrappers::RunFastMNN(object.list = toy_list, features = 20L)
stopifnot("mnn" %in% names(toy_mnn@reductions), ncol(toy_mnn) == 24L)

toy_pd <- data.frame(
  sample_id = rep(c("A", "B"), each = 12L),
  row.names = colnames(toy_counts),
  stringsAsFactors = FALSE
)
toy_fd <- data.frame(
  gene_short_name = rownames(toy_counts),
  row.names = rownames(toy_counts),
  stringsAsFactors = FALSE
)
toy_cds <- monocle::newCellDataSet(
  methods::as(toy_counts, "sparseMatrix"),
  phenoData = Biobase::AnnotatedDataFrame(toy_pd),
  featureData = Biobase::AnnotatedDataFrame(toy_fd),
  expressionFamily = VGAM::negbinomial.size()
)
toy_cds <- BiocGenerics::estimateSizeFactors(toy_cds)
toy_cds <- BiocGenerics::estimateDispersions(toy_cds)
toy_cds <- monocle::setOrderingFilter(toy_cds, rownames(toy_counts)[seq_len(10L)])
toy_cds <- monocle::reduceDimension(toy_cds, max_components = 2L, method = "DDRTree")
toy_cds <- monocle::orderCells(toy_cds)
stopifnot(ncol(toy_cds) == 24L, all(is.finite(Biobase::pData(toy_cds)$Pseudotime)))

toy_weight <- GENIE3::GENIE3(log2(toy_counts + 1), nCores = 1L, nTrees = 20L)
stopifnot(all(dim(toy_weight) == c(30L, 30L)))

toy_rankings <- AUCell::AUCell_buildRankings(toy_counts, nCores = 1L, plotStats = FALSE)
toy_auc <- AUCell::AUCell_calcAUC(
  list(program_A = rownames(toy_counts)[seq_len(5L)]),
  toy_rankings,
  aucMaxRank = 10L
)
stopifnot(ncol(SummarizedExperiment::assay(toy_auc)) == 24L)

toy_gsva <- GSVA::gsva(
  log2(toy_counts + 1),
  list(program_A = rownames(toy_counts)[seq_len(5L)]),
  method = "gsva",
  kcdf = "Gaussian",
  verbose = FALSE
)
stopifnot(all(dim(toy_gsva) == c(1L, 24L)))

toy_enrichment <- clusterProfiler::enricher(
  gene = c("g1", "g2"),
  TERM2GENE = data.frame(term = c("set1", "set1", "set2"), gene = c("g1", "g2", "g3")),
  minGSSize = 1L,
  maxGSSize = 500L
)
stopifnot(inherits(toy_enrichment, "enrichResult"))

cat("P06_ENVIRONMENT_PREFLIGHT=PASS\n")
