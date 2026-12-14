#!/usr/bin/env Rscript

.libPaths(R.home("library"))
suppressPackageStartupMessages({
  library(RcisTarget)
  library(SCENIC)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) {
  stop("Usage: p06_motif_database_preflight.R <cisTarget_db_dir>")
}

db_dir <- normalizePath(args[[1]], mustWork = TRUE)
db_names <- c(
  "mm10__refseq-r80__10kb_up_and_down_tss.mc9nr.feather",
  "mm10__refseq-r80__500bp_up_and_100bp_down_tss.mc9nr.feather"
)
db_paths <- file.path(db_dir, db_names)
stopifnot(all(file.exists(db_paths)))

cat("importRankings signature:\n")
print(args(RcisTarget::importRankings))
rankings <- lapply(db_paths, RcisTarget::importRankings)
for (i in seq_along(rankings)) {
  object <- rankings[[i]]
  ranking <- RcisTarget::getRanking(object)
  cat(sprintf(
    "DB_READ_OK\t%s\tranking_rows=%d\tranking_columns=%d\n",
    db_names[[i]], nrow(ranking), ncol(ranking)
  ))
}

scenic_options <- SCENIC::initializeScenic(
  org = "mgi",
  dbDir = db_dir,
  dbs = db_names,
  datasetTitle = "ENPP1 mouse CAF P06 motif preflight",
  nCores = 1L
)
stopifnot(
  identical(scenic_options@inputDatasetInfo$org, "mgi"),
  length(scenic_options@settings$dbs) == 2L
)
cat("P06_MM10_MOTIF_DATABASE_PREFLIGHT=PASS\n")
