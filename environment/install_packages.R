# R dependencies for the bovine oviduct scRNA-seq workflow
#
# The historical software environment used for the original analysis is
# documented in:
#   - installed_R_packages.csv
#   - sessionInfo.txt
#
# This script installs the direct dependencies required by the current
# analysis workflow.

options(repos = c(CRAN = "https://cloud.r-project.org"))

if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes")
}

install_version <- function(package, version) {
  if (
    !requireNamespace(package, quietly = TRUE) ||
    as.character(packageVersion(package)) != version
  ) {
    remotes::install_version(
      package,
      version = version,
      dependencies = TRUE,
      upgrade = "never"
    )
  }
}

install_version("Seurat",       "5.4.0")
install_version("harmony",      "1.2.4")
install_version("Matrix",       "1.7-4")
install_version("future",       "1.75.0")
install_version("future.apply", "1.20.2")
install_version("dplyr",        "1.2.1")
install_version("tidyr",        "1.3.2")
install_version("ggplot2",      "4.0.3")
install_version("ggrepel",      "0.9.8")
install_version("patchwork",    "1.3.2")
install_version("readxl",       "1.4.5")
install_version("writexl",      "1.5.4")

cat("\nEnvironment installation completed.\n")
cat("R:", R.version.string, "\n")
cat("Seurat:", as.character(packageVersion("Seurat")), "\n")
cat("Harmony:", as.character(packageVersion("harmony")), "\n")
