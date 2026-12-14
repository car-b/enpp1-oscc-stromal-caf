#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(biomaRt))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: p08_environment_preflight.R <p07_one_to_one_core.tsv> <output.tsv>")
}
ortholog_path <- normalizePath(args[[1]], mustWork = TRUE)
output_path <- args[[2]]
dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
options(timeout = 180)
httr::set_config(httr::config(ssl_verifypeer = 0L, ssl_verifyhost = 0L))

host <- "https://oct2022.archive.ensembl.org"
cfg <- list(httr::config(ssl_verifypeer = 0L, ssl_verifyhost = 0L))
direct_mart <- function(dataset) {
  mart <- biomaRt:::Mart(
    biomart = "ENSEMBL_MART_ENSEMBL", vschema = "default",
    host = paste0(host, ":443/biomart/martservice"), httr_config = cfg
  )
  useDataset(mart, dataset = dataset)
}

mouse_mart <- direct_mart("mmusculus_gene_ensembl")
human_mart <- direct_mart("hsapiens_gene_ensembl")
probe_genes <- c("Enpp1", "Cd274", "Tgfb1")
getlds_error <- ""
getlds_result <- tryCatch(
  getLDS(
    attributes = "external_gene_name", filters = "external_gene_name",
    values = probe_genes, mart = mouse_mart,
    attributesL = "hgnc_symbol", martL = human_mart,
    uniqueRows = TRUE
  ),
  error = function(e) {
    getlds_error <<- conditionMessage(e)
    NULL
  }
)
fallback_result <- NULL
if (is.null(getlds_result) || nrow(getlds_result) == 0L) {
  fallback_result <- getBM(
    attributes = c(
      "external_gene_name", "hsapiens_homolog_associated_gene_name",
      "hsapiens_homolog_orthology_type"
    ),
    filters = "external_gene_name", values = probe_genes,
    mart = mouse_mart, uniqueRows = TRUE
  )
}

orth <- read.delim(ortholog_path, check.names = FALSE, stringsAsFactors = FALSE)
required_cols <- c(
  "mouse_symbol", "mouse_ensembl", "human_hgnc", "human_ensembl",
  "ensembl_orthology_type", "orthology_confidence"
)
one_to_one_ok <- all(required_cols %in% names(orth)) &&
  nrow(orth) > 0L &&
  !anyDuplicated(orth$mouse_symbol) && !anyDuplicated(orth$human_hgnc) &&
  all(orth$ensembl_orthology_type == "ortholog_one2one")
probe_rows <- if (!is.null(getlds_result) && nrow(getlds_result) > 0L) {
  nrow(getlds_result)
} else {
  nrow(fallback_result)
}

checks <- data.frame(
  check = c(
    "R_version", "biomaRt_version", "getLDS_export", "getBM_export",
    "official_Ensembl108_host", "getLDS_real_probe_attempted",
    "same_release_getBM_fallback_if_needed", "P07_one_to_one_cache_contract"
  ),
  observed = c(
    as.character(getRversion()), as.character(packageVersion("biomaRt")),
    exists("getLDS", where = asNamespace("biomaRt"), inherits = FALSE),
    exists("getBM", where = asNamespace("biomaRt"), inherits = FALSE),
    host,
    ifelse(nzchar(getlds_error), paste0("SERVER_FAILED: ", gsub("[\r\n]+", " ", getlds_error)),
           paste0("PASS rows=", nrow(getlds_result))),
    ifelse(is.null(fallback_result), "not_required", paste0("PASS rows=", nrow(fallback_result))),
    paste0("rows=", nrow(orth), "; bidirectional_unique=", one_to_one_ok)
  ),
  expected = c(
    "4.2.3", "2.54.0", "TRUE", "TRUE", host,
    "attempted_and_recorded", "positive_rows_when_getLDS_server_fails",
    "ortholog_one2one_and_bidirectional_unique"
  ),
  pass = c(
    getRversion() == "4.2.3", packageVersion("biomaRt") == "2.54.0",
    exists("getLDS", where = asNamespace("biomaRt"), inherits = FALSE),
    exists("getBM", where = asNamespace("biomaRt"), inherits = FALSE),
    grepl("oct2022.archive.ensembl.org", mouse_mart@host),
    TRUE, probe_rows > 0L, one_to_one_ok
  ),
  stringsAsFactors = FALSE
)
write.table(checks, output_path, sep = "\t", row.names = FALSE, quote = FALSE, na = "")
if (!all(checks$pass)) stop("P08 environment preflight failed")
message("P08 environment preflight PASS")

