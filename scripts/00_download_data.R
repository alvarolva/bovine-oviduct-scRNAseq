#!/usr/bin/env Rscript

# ==============================================================================
# Download data required for the bovine oviduct single-cell RNA-seq workflow
#
# Zenodo records:
#   Canonical Seurat checkpoints:
#     https://doi.org/10.5281/zenodo.22303476
#
#   PIPseeker gene-by-cell count matrices:
#     https://doi.org/10.5281/zenodo.22304210
#
# All downloaded files are verified using MD5 checksums.
# ==============================================================================

canonical_record <- "22303476"
matrix_record <- "22304210"

# Detect repository root so the script works both from the repository root
# and from the scripts/ directory.
repo_root <- if (dir.exists("scripts")) {
  normalizePath(".")
} else if (basename(getwd()) == "scripts") {
  normalizePath("..")
} else {
  stop("Could not find the project root.")
}

canonical_dir <- file.path(repo_root, "processed_data", "manuscript_objects")
matrix_dir <- file.path(repo_root, "Matrix")
options(timeout = 3600)
dir.create(canonical_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# Canonical manuscript checkpoints
# ------------------------------------------------------------------------------

canonical_files <- c(
  ALL_AMP_SCT_clusters.rds = "7659ac1ae2d4f69ded7c3482425d2794",
  ALL_INF_SCT_clusters.rds = "3e76f88e541345fe8e8e85176ab93371",
  ALL_IST_SCT_clusters.rds = "5500f72f2addb45d56957b1480bc3c64",
  EPI_AMP_SCT_clusters.rds = "cfd83e03ebee9b8bb0eff11b68ff2e34",
  EPI_INF_SCT_clusters.rds = "e64f791ef8afd32da89f16eee3df5842",
  EPI_IST_SCT_clusters.rds = "d4165c0cacc337530f4d7366ce979a09"
)

download_and_verify <- function(record, filename, destination, expected_md5) {
  
  url <- sprintf(
    "https://zenodo.org/records/%s/files/%s?download=1",
    record,
    filename
  )
  
  if (file.exists(destination)) {
    
    current_md5 <- unname(tools::md5sum(destination))
    
    if (identical(current_md5, expected_md5)) {
      cat("[OK]   ", filename, " already present and verified\n", sep = "")
      return(invisible(destination))
    }
    
    cat(
      "[WARN] ", filename,
      " exists but checksum does not match. Re-downloading.\n",
      sep = ""
    )
  }
  
  cat("[GET]  ", filename, "\n", sep = "")
  
  download.file(
    url,
    destination,
    mode = "wb",
    quiet = FALSE
  )
  
  downloaded_md5 <- unname(tools::md5sum(destination))
  
  if (!identical(downloaded_md5, expected_md5)) {
    stop(
      "Checksum verification failed for ", filename,
      "\nExpected: ", expected_md5,
      "\nObserved: ", downloaded_md5
    )
  }
  
  cat("[OK]   ", filename, " downloaded and verified\n", sep = "")
  
  invisible(destination)
}


cat("\n============================================================\n")
cat("Bovine oviduct scRNA-seq data download\n")
cat("============================================================\n\n")


cat("Canonical manuscript checkpoints\n")
cat("Zenodo DOI: 10.5281/zenodo.22303476\n\n")

for (filename in names(canonical_files)) {
  
  download_and_verify(
    record = canonical_record,
    filename = filename,
    destination = file.path(canonical_dir, filename),
    expected_md5 = canonical_files[[filename]]
  )
}


# ------------------------------------------------------------------------------
# PIPseeker count matrices
# ------------------------------------------------------------------------------

matrix_archive <- "bovine_oviduct_raw_count_matrices.tar.gz"
matrix_md5 <- "953df253e5dc6f107e24bafd2dc59ff2"

cat("\nPIPseeker gene-by-cell count matrices\n")
cat("Zenodo DOI: 10.5281/zenodo.22304210\n\n")

expected_samples <- c(
  paste0("AMP", 1:5, "_raw_matrix"),
  paste0("INF", 1:5, "_raw_matrix"),
  paste0("IST", 1:5, "_raw_matrix")
)

expected_matrix_files <- c(
  "barcodes.tsv.gz",
  "features.tsv.gz",
  "matrix.mtx.gz"
)

matrix_complete <- all(
  vapply(
    expected_samples,
    function(sample) {
      all(
        file.exists(
          file.path(matrix_dir, sample, expected_matrix_files)
        )
      )
    },
    logical(1)
  )
)

if (matrix_complete) {
  
  cat("[OK]   Matrix/ already contains all 15 PIPseeker matrices\n")
  
} else {
  
  archive_destination <- file.path(repo_root, matrix_archive)
  
  download_and_verify(
    record = matrix_record,
    filename = matrix_archive,
    destination = archive_destination,
    expected_md5 = matrix_md5
  )
  
  cat("[EXTRACT] ", matrix_archive, "\n", sep = "")
  
  utils::untar(
    archive_destination,
    exdir = repo_root
  )
  
  matrix_complete <- all(
    vapply(
      expected_samples,
      function(sample) {
        all(
          file.exists(
            file.path(matrix_dir, sample, expected_matrix_files)
          )
        )
      },
      logical(1)
    )
  )
  
  if (!matrix_complete) {
    stop(
      "Matrix archive was extracted, but the expected ",
      "15-sample directory structure was not found."
    )
  }
  
  cat("[OK]   All 15 PIPseeker matrices extracted successfully\n")
  
  unlink(archive_destination)
  
  cat("[CLEAN] Downloaded archive removed after extraction\n")
}


cat("\n============================================================\n")
cat("Data preparation complete\n\n")
cat("Canonical checkpoints: ", canonical_dir, "\n", sep = "")
cat("Count matrices:        ", matrix_dir, "\n", sep = "")
cat("============================================================\n\n")