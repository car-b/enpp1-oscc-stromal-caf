options(stringsAsFactors = FALSE)
.libPaths(R.home("library"))
suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(limma))

required_functions <- c(
  "NormalizeData", "ScaleData", "RunPCA", "FindNeighbors",
  "FindClusters", "RunUMAP", "FindAllMarkers"
)
function_status <- vapply(required_functions, exists, logical(1), mode = "function")
if (packageVersion("Seurat") != "3.1.5") stop("Seurat version is not 3.1.5")
if (packageVersion("Matrix") != "1.2.18") stop("Matrix version is not 1.2-18")
if (packageVersion("limma") != "3.42.2") stop("limma version is not 3.42.2")
if (!all(function_status)) stop("Missing declared Seurat functions")

set.seed(315)
counts <- matrix(rpois(600L * 120L, lambda = 1.5), nrow = 600L, ncol = 120L)
rownames(counts) <- paste0("Gene", seq_len(nrow(counts)))
colnames(counts) <- paste0("Cell", seq_len(ncol(counts)))
counts[1:30, 1:60] <- counts[1:30, 1:60] + 5L
counts[31:60, 61:120] <- counts[31:60, 61:120] + 5L

object <- CreateSeuratObject(counts = counts, min.cells = 3, min.features = 0)
object <- NormalizeData(object, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
object <- FindVariableFeatures(object, selection.method = "vst", nfeatures = 200, verbose = FALSE)
object <- ScaleData(object, verbose = FALSE)
object <- RunPCA(object, features = VariableFeatures(object), npcs = 20, verbose = FALSE)
object <- FindNeighbors(object, dims = 1:20, verbose = FALSE)
object <- FindClusters(object, resolution = 0.06, verbose = FALSE)
object <- RunUMAP(object, dims = 1:20, seed.use = 315, verbose = FALSE)

cat("R_VERSION\t", R.version.string, "\n", sep = "")
cat("SEURAT_VERSION\t", as.character(packageVersion("Seurat")), "\n", sep = "")
cat("MATRIX_VERSION\t", as.character(packageVersion("Matrix")), "\n", sep = "")
cat("LIMMA_VERSION\t", as.character(packageVersion("limma")), "\n", sep = "")
for (name in required_functions) cat("FUNCTION\t", name, "\t", function_status[[name]], "\n", sep = "")
cat("MICRO_OBJECT\t", nrow(object), "\t", ncol(object), "\n", sep = "")
cat("PCA_DIMS\t", paste(dim(Embeddings(object, "pca")), collapse = "x"), "\n", sep = "")
cat("UMAP_DIMS\t", paste(dim(Embeddings(object, "umap")), collapse = "x"), "\n", sep = "")
cat("CLUSTERS\t", length(unique(Idents(object))), "\n", sep = "")
cat("PREFLIGHT\tPASS\n", sep = "")
