options(stringsAsFactors = FALSE, warn = 1)

script_path <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  normalizePath(sub("^--file=", "", file_arg), winslash = "/", mustWork = TRUE)
}

script_dir <- dirname(script_path())
project_root <- normalizePath(file.path(script_dir, "..", ".."), winslash = "/", mustWork = TRUE)
runtime_dir <- file.path(project_root, "计算分析计划_严格模板复现版", "environment", "P12_runtime")
source_dir <- file.path(runtime_dir, "azimuth_pbmc_reference_zenodo_v1")
target_dir <- file.path(runtime_dir, "azimuth_pbmc_reference_zenodo_v1_seurat5_compat")
dir.create(target_dir, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(Seurat)
  library(Azimuth)
  library(yaml)
})

expected_md5 <- c(ref.Rds = "2027aced399227cf0154b92a1eaa9555", idx.annoy = "351a7aa13772e410e76d368a247f922d")
source_paths <- file.path(source_dir, names(expected_md5))
observed_md5 <- unname(tools::md5sum(source_paths))
if (!identical(tolower(observed_md5), unname(expected_md5))) stop("Zenodo PBMC v1 source MD5 mismatch")

map <- readRDS(file.path(source_dir, "ref.Rds"))
if (!all(c("refDR", "refUMAP") %in% SeuratObject::Reductions(map))) stop("Source is not an Azimuth mapping reference")
old_loadings <- Seurat::Loadings(map[["refDR"]], projected = FALSE)
old_names <- colnames(old_loadings)
new_names <- gsub("^[^_]*_", SeuratObject::Key(map[["refDR"]]), old_names)
if (identical(old_names, new_names)) stop("Compatibility correction is unexpectedly unnecessary")
colnames(old_loadings) <- new_names
Seurat::Loadings(map[["refDR"]], projected = FALSE) <- old_loadings
saveRDS(map, file.path(target_dir, "ref.Rds"), version = 3, compress = TRUE)
if (!file.copy(file.path(source_dir, "idx.annoy"), file.path(target_dir, "idx.annoy"), overwrite = TRUE)) stop("Annoy copy failed")

loaded <- Azimuth::LoadReference(target_dir)$map
if (!all(grepl(paste0("^", SeuratObject::Key(loaded[["refDR"]])), colnames(Seurat::Loadings(loaded[["refDR"]], projected = FALSE))))) {
  stop("Derived reference loading keys remain invalid")
}

contract <- data.frame(
  asset = c("source_ref.Rds", "source_idx.annoy", "derived_ref.Rds", "derived_idx.annoy"),
  md5 = c(observed_md5, unname(tools::md5sum(file.path(target_dir, c("ref.Rds", "idx.annoy"))))),
  modification = c(
    "none; immutable Zenodo DOI 10.5281/zenodo.4546839 source",
    "none; immutable Zenodo DOI 10.5281/zenodo.4546839 source",
    "only feature.loadings column prefix changed to refDR key using the correction in current official Azimuth::LoadReference",
    "byte-identical copy of source Annoy index"
  ),
  stringsAsFactors = FALSE
)
utils::write.table(contract, file.path(target_dir, "compatibility_contract.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
yaml::write_yaml(
  list(
    status = "PASS", source_doi = "10.5281/zenodo.4546839", source_md5_verified = TRUE,
    azimuth_version = as.character(utils::packageVersion("Azimuth")),
    seurat_version = as.character(utils::packageVersion("Seurat")),
    changed_object_component = "refDR feature.loadings column-name prefix only",
    expression_changed = FALSE, embeddings_changed = FALSE, metadata_changed = FALSE,
    annoy_index_changed = FALSE
  ),
  file.path(target_dir, "compatibility_status.yaml")
)
cat("P12 Azimuth reference compatibility copy PASS\n")
