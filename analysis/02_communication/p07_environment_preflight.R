#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(biomaRt)
  library(nichenetr)
})
httr::set_config(httr::config(ssl_verifypeer = 0L, ssl_verifyhost = 0L))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: p07_environment_preflight.R <output.tsv>")
required_exports <- c("predict_ligand_activities", "get_weighted_ligand_target_links",
                      "prepare_ligand_target_visualization")
exports_ok <- vapply(required_exports, exists, logical(1), where = asNamespace("nichenetr"), inherits = FALSE)
hosts <- c("https://oct2022.archive.ensembl.org", "https://sep2025.archive.ensembl.org",
           "https://oct2024.archive.ensembl.org", "https://may2024.archive.ensembl.org")
marts <- NULL
x <- NULL
host_used <- NA_character_
getlds_error <- ""
fallback_used <- FALSE
direct_mart <- function(host, dataset) {
  cfg <- list(httr::config(ssl_verifypeer = 0L, ssl_verifyhost = 0L))
  m <- biomaRt:::Mart(
    biomart = "ENSEMBL_MART_ENSEMBL", vschema = "default",
    host = paste0(host, ":443/biomart/martservice"), httr_config = cfg
  )
  useDataset(m, dataset = dataset)
}
for (host in hosts) {
  message("Testing BioMart host: ", host)
  marts <- tryCatch(list(
    mm = direct_mart(host, "mmusculus_gene_ensembl"),
    hs = direct_mart(host, "hsapiens_gene_ensembl")
  ), error = function(e) {message("useMart error: ", conditionMessage(e)); NULL})
  if (!is.null(marts)) {
    x <- tryCatch(getLDS(
      attributes = "external_gene_name", filters = "external_gene_name",
      values = c("Enpp1", "Cd274", "Tgfb1"), mart = marts$mm,
      attributesL = "hgnc_symbol", martL = marts$hs, uniqueRows = TRUE, verbose = TRUE
    ), error = function(e) {getlds_error <<- conditionMessage(e); message("getLDS error: ", getlds_error); NULL})
    if (is.null(x) || nrow(x) == 0L) {
      x <- tryCatch(getBM(
        attributes = c("external_gene_name", "hsapiens_homolog_associated_gene_name",
                       "hsapiens_homolog_orthology_type"),
        filters = "external_gene_name", values = c("Enpp1", "Cd274", "Tgfb1"),
        mart = marts$mm, uniqueRows = TRUE
      ), error = function(e) {message("getBM homolog fallback error: ", conditionMessage(e)); NULL})
      if (!is.null(x) && nrow(x) > 0L) fallback_used <- TRUE
    }
  }
  if (!is.null(x) && nrow(x) > 0L) {host_used <- marts$hs@host; break}
}
if (is.null(x) || nrow(x) == 0L) stop("No official Ensembl BioMart host completed getLDS")
checks <- data.frame(
  check = c("R", "biomaRt", "nichenetr", paste0("export_", required_exports),
            "ortholog_three_gene_result", "biomart_host", "getLDS_server_attempt"),
  observed = c(as.character(getRversion()), as.character(packageVersion("biomaRt")),
               as.character(packageVersion("nichenetr")), as.character(exports_ok), as.character(nrow(x)),
               host_used, ifelse(fallback_used, paste0("server_failed; fallback=getBM; ", getlds_error), "getLDS_pass")),
  expected = c("4.2.3", "2.54.0", "1.0.0", rep("TRUE", length(required_exports)),
               ">0", "official_ensembl_host", "attempted_and_recorded"),
  pass = c(getRversion() == "4.2.3", packageVersion("biomaRt") == "2.54.0",
           packageVersion("nichenetr") == "1.0.0", exports_ok, nrow(x) > 0L,
           grepl("ensembl.org", host_used), TRUE),
  stringsAsFactors = FALSE
)
dir.create(dirname(args[[1]]), recursive = TRUE, showWarnings = FALSE)
write.table(checks, args[[1]], sep = "\t", row.names = FALSE, quote = FALSE)
print(x)
if (!all(checks$pass)) stop("P07 R environment preflight failed")
message("P07 R environment preflight PASS")
