options(repos = c(CRAN = "https://cloud.r-project.org"))
.libPaths(R.home("library"))

if (!requireNamespace("remotes", quietly = TRUE)) {
  stop("remotes is unavailable in the frozen runtime")
}

target_version <- package_version("1.1.10")
installed_ok <- requireNamespace("corto", quietly = TRUE) &&
  packageVersion("corto") == target_version

if (!installed_ok) {
  remotes::install_version(
    package = "corto",
    version = as.character(target_version),
    dependencies = NA,
    upgrade = "never",
    quiet = FALSE
  )
}

stopifnot(requireNamespace("corto", quietly = TRUE))
stopifnot(packageVersion("corto") == target_version)
cat("corto", as.character(packageVersion("corto")), "installed\n")
