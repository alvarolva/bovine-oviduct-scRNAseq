library(Seurat)

input_dir <- "processed_data/manuscript_objects"

objects <- c(
  "ALL_INF_SCT_clusters.rds",
  "ALL_AMP_SCT_clusters.rds",
  "ALL_IST_SCT_clusters.rds",
  "EPI_INF_SCT_clusters.rds",
  "EPI_AMP_SCT_clusters.rds",
  "EPI_IST_SCT_clusters.rds"
)

reduce_object <- function(obj) {

  # Remove SCT scale.data.
  obj[["SCT"]]@scale.data <- matrix(
    numeric(0),
    nrow = 0,
    ncol = 0
  )

  # Keep only historical UMAP.
  for (red in setdiff(Reductions(obj), "umap")) {
    obj[[red]] <- NULL
  }

  # Remove clustering/reconstruction components no longer needed downstream.
  obj@graphs <- list()
  obj@neighbors <- list()
  obj@commands <- list()
  obj@tools <- list()
  obj@misc <- list()

  obj
}

for (filename in objects) {

  path <- file.path(input_dir, filename)

  cat("\n========================================\n")
  cat("Reducing:", filename, "\n")
  cat("========================================\n")

  obj <- readRDS(path)

  before <- object.size(obj)

  obj <- reduce_object(obj)

  after <- object.size(obj)

  # Overwrite ONLY the copy in manuscript_objects/.
  saveRDS(
    obj,
    path,
    compress = TRUE
  )

  cat("Memory before:")
  print(before, units = "MB")

  cat("Memory after:")
  print(after, units = "MB")

  rm(obj)
  gc()
}

cat("\nDONE: all six manuscript objects reduced.\n")
