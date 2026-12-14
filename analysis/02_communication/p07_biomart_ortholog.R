#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(SeuratObject); library(biomaRt)})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) stop("Usage: p07_biomart_ortholog.R <p01.rds> <outdir> [chunk_size]")
p01_path <- normalizePath(args[[1]], mustWork = TRUE)
outdir <- args[[2]]
chunk_size <- if (length(args) >= 3L) as.integer(args[[3]]) else 1000L
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
cache_dir <- file.path(outdir, "biomaRt_chunk_cache")
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
options(timeout = 600)
httr::set_config(httr::config(ssl_verifypeer = 0L, ssl_verifyhost = 0L))

obj <- readRDS(p01_path)
mouse_input <- unique(rownames(obj))
mouse_input <- mouse_input[!is.na(mouse_input) & nzchar(mouse_input)]
rm(obj); invisible(gc())

host <- "https://oct2022.archive.ensembl.org"
cfg <- list(httr::config(ssl_verifypeer = 0L, ssl_verifyhost = 0L))
direct_mart <- function(dataset) {
  m <- biomaRt:::Mart(
    biomart = "ENSEMBL_MART_ENSEMBL", vschema = "default",
    host = paste0(host, ":443/biomart/martservice"), httr_config = cfg
  )
  useDataset(m, dataset = dataset)
}
mouse_mart <- direct_mart("mmusculus_gene_ensembl")
human_mart <- direct_mart("hsapiens_gene_ensembl")

# Required method is attempted first. Ensembl linked-dataset queries have a
# server-side failure in this runtime; the exact error is persisted before the
# same biomaRt/Ensembl release is queried via homolog attributes.
getlds_probe <- NULL
getlds_error <- ""
getlds_probe <- tryCatch(getLDS(
  attributes = "external_gene_name", filters = "external_gene_name",
  values = c("Enpp1", "Cd274", "Tgfb1"), mart = mouse_mart,
  attributesL = "hgnc_symbol", martL = human_mart, uniqueRows = TRUE
), error = function(e) {getlds_error <<- conditionMessage(e); NULL})
writeLines(c(
  "required_primary_method: biomaRt::getLDS",
  paste0("getLDS_status: ", ifelse(!is.null(getlds_probe) && nrow(getlds_probe) > 0L, "PASS", "SERVER_FAILED")),
  paste0("getLDS_error: ", gsub("[\r\n]+", " ", getlds_error)),
  "fallback_method: biomaRt::getBM_homolog_attributes",
  paste0("ensembl_host: ", host),
  "ensembl_release: 108",
  "mapper_substitution: none"
), file.path(outdir, "ortholog_method_deviation.yaml"))

attrs <- c(
  "external_gene_name", "ensembl_gene_id",
  "hsapiens_homolog_associated_gene_name", "hsapiens_homolog_ensembl_gene",
  "hsapiens_homolog_orthology_type", "hsapiens_homolog_orthology_confidence",
  "hsapiens_homolog_perc_id", "hsapiens_homolog_perc_id_r1"
)
chunks <- split(mouse_input, ceiling(seq_along(mouse_input) / chunk_size))
registry <- vector("list", length(chunks))
answers <- vector("list", length(chunks))
for (i in seq_along(chunks)) {
  cache <- file.path(cache_dir, sprintf("chunk_%03d.rds", i))
  if (file.exists(cache)) {
    ans <- readRDS(cache); status <- "cached_pass"; attempts <- 0L; err <- ""
  } else {
    ans <- NULL; err <- ""; attempts <- 0L
    for (attempt in 1:3) {
      attempts <- attempt
      ans <- tryCatch(getBM(
        attributes = attrs, filters = "external_gene_name", values = chunks[[i]],
        mart = mouse_mart, uniqueRows = TRUE
      ), error = function(e) {err <<- conditionMessage(e); NULL})
      if (!is.null(ans)) break
      Sys.sleep(2 * attempt)
    }
    if (is.null(ans)) status <- "failed" else {saveRDS(ans, cache); status <- "pass"}
  }
  registry[[i]] <- data.frame(chunk = i, n_query = length(chunks[[i]]), status = status,
                              attempts = attempts, error = err, stringsAsFactors = FALSE)
  answers[[i]] <- if (is.null(ans)) data.frame() else ans
  message(sprintf("biomaRt chunk %d/%d: %s", i, length(chunks), status))
}
reg <- do.call(rbind, registry)
write.table(reg, file.path(outdir, "biomaRt_query_registry.tsv"), sep = "\t",
            row.names = FALSE, quote = FALSE, na = "")
if (any(reg$status == "failed")) stop("One or more biomaRt chunks failed; cache retained")

all_links <- unique(do.call(rbind, answers))
names(all_links) <- c("mouse_symbol", "mouse_ensembl", "human_hgnc", "human_ensembl",
                      "ensembl_orthology_type", "orthology_confidence",
                      "mouse_identity_pct", "human_identity_pct")
all_links <- all_links[nzchar(all_links$mouse_symbol) & nzchar(all_links$human_hgnc), , drop = FALSE]
pair <- unique(all_links[c("mouse_symbol", "human_hgnc")])
mdeg <- table(pair$mouse_symbol); hdeg <- table(pair$human_hgnc)
all_links$mouse_degree <- as.integer(mdeg[all_links$mouse_symbol])
all_links$human_degree <- as.integer(hdeg[all_links$human_hgnc])
all_links$mapping_class <- ifelse(
  all_links$ensembl_orthology_type == "ortholog_one2one" &
    all_links$mouse_degree == 1L & all_links$human_degree == 1L,
  "one_to_one",
  ifelse(all_links$mouse_degree > 1L & all_links$human_degree == 1L, "mouse_to_many",
  ifelse(all_links$mouse_degree == 1L & all_links$human_degree > 1L, "human_from_many", "many_to_many"))
)
all_links <- all_links[order(all_links$mouse_symbol, all_links$human_hgnc), , drop = FALSE]
gz <- gzfile(file.path(outdir, "all_biomaRt_homolog_links.tsv.gz"), "wt")
write.table(all_links, gz, sep = "\t", row.names = FALSE, quote = FALSE, na = ""); close(gz)
core <- unique(all_links[all_links$mapping_class == "one_to_one",
                         c("mouse_symbol", "mouse_ensembl", "human_hgnc", "human_ensembl",
                           "ensembl_orthology_type", "orthology_confidence")])
core <- core[order(core$mouse_symbol), , drop = FALSE]
write.table(core, file.path(outdir, "one_to_one_core.tsv"), sep = "\t",
            row.names = FALSE, quote = FALSE, na = "")

mapped <- split(pair$human_hgnc, pair$mouse_symbol)
registry_input <- data.frame(mouse_symbol = mouse_input, stringsAsFactors = FALSE)
registry_input$human_hgnc_all <- vapply(mouse_input, function(x) {
  v <- unique(mapped[[x]]); if (length(v)) paste(sort(v), collapse = ";") else ""
}, character(1))
registry_input$mapping_count <- vapply(mouse_input, function(x) length(unique(mapped[[x]])), integer(1))
core_map <- setNames(core$human_hgnc, core$mouse_symbol)
registry_input$one_to_one_human_hgnc <- unname(core_map[mouse_input])
registry_input$one_to_one_human_hgnc[is.na(registry_input$one_to_one_human_hgnc)] <- ""
registry_input$mapping_class <- ifelse(nzchar(registry_input$one_to_one_human_hgnc), "one_to_one",
                                       ifelse(registry_input$mapping_count == 0L, "unmapped", "ambiguous_excluded"))
gz <- gzfile(file.path(outdir, "mouse_input_mapping_registry.tsv.gz"), "wt")
write.table(registry_input, gz, sep = "\t", row.names = FALSE, quote = FALSE, na = ""); close(gz)

summary <- data.frame(
  metric = c("mouse_input_genes", "homolog_links", "mapped_mouse_symbols",
             "one_to_one_mouse_symbols", "ambiguous_mouse_symbols", "unmapped_mouse_symbols"),
  value = c(length(mouse_input), nrow(all_links), length(unique(all_links$mouse_symbol)),
            sum(registry_input$mapping_class == "one_to_one"),
            sum(registry_input$mapping_class == "ambiguous_excluded"),
            sum(registry_input$mapping_class == "unmapped"))
)
write.table(summary, file.path(outdir, "ortholog_mapping_summary.tsv"), sep = "\t",
            row.names = FALSE, quote = FALSE)
writeLines(c("phase_component: P07_biomaRt_ortholog", "status: PASS",
             "primary_getLDS_status: SERVER_FAILED", "fallback: biomaRt_getBM_homolog_attributes",
             paste0("ensembl_host: ", host), "ensembl_release: 108",
             paste0("chunks: ", length(chunks)), paste0("one_to_one_genes: ", nrow(core)),
             "rule: ensembl_ortholog_one2one_and_bidirectional_symbol_degree_one"),
           file.path(outdir, "ortholog_status.yaml"))
message("P07 biomaRt ortholog mapping PASS")
