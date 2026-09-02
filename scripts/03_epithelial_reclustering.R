# Reproducibility
set.seed(12345)
RNGkind("L'Ecuyer-CMRG")

repo_root <- if (dir.exists("processed_data")) {
  normalizePath(".")
} else if (dir.exists("../processed_data")) {
  normalizePath("..")
} else {
  stop("Could not find the project root.")
}
library(future)
library(future.apply)

plan("multisession", workers = 3)
options(future.globals.maxSize = 80 * 1024^3)
dir.create(file.path(repo_root, "processed_data", "epithelial", "clean"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(repo_root, "processed_data", "epithelial", "clustered"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(repo_root, "results", "epithelial"), recursive = TRUE, showWarnings = FALSE)

library(Seurat)
library(dplyr)
library(Matrix)
library(writexl)
library(harmony)

# Load epithelial subsets

EPI.INF <- readRDS(file.path(repo_root, "processed_data", "epithelial", "input", "EPI_INF.rds"))
EPI.AMP <- readRDS(file.path(repo_root, "processed_data", "epithelial", "input", "EPI_AMP.rds"))
EPI.IST <- readRDS(file.path(repo_root, "processed_data", "epithelial", "input", "EPI_IST.rds"))

# Reset epithelial objects to RNA counts

# Remove first-stage dimensional reductions and graphs before epithelial-specific analysis.

clean_epithelial_object <- function(object) {
  
  DefaultAssay(object) <- "RNA"
  
  # Ensure animal metadata is present.
  if (!"animal" %in% colnames(object@meta.data)) {
    object$animal <- factor(gsub("[A-Z]+", "", object$orig.ident))
  }
  
  # Remove inherited dimensional reductions.
  for (red_name in names(object@reductions)) {
    object@reductions[[red_name]] <- NULL
  }
  
  # Remove inherited graphs.
  for (graph_name in names(object@graphs)) {
    object@graphs[[graph_name]] <- NULL
  }
  
  # Keep only the RNA assay.
  assays_to_remove <- setdiff(names(object@assays), "RNA")
  for (assay_name in assays_to_remove) {
    object[[assay_name]] <- NULL
  }
  
  Idents(object) <- "orig.ident"
  
  cols_keep <- c(
    "orig.ident",
    "tissue",
    "animal",
    "nCount_RNA",
    "nFeature_RNA",
    "percent.mt",
    "percent.ribo"
  )
  
  object@meta.data <- object@meta.data[, cols_keep, drop = FALSE]
  
  object
}

EPI.INF <- clean_epithelial_object(EPI.INF)
EPI.AMP <- clean_epithelial_object(EPI.AMP)
EPI.IST <- clean_epithelial_object(EPI.IST)

saveRDS(
  EPI.INF,
  file.path(repo_root, "processed_data", "epithelial", "clean", "EPI_INF_CLEAN.rds")
)

saveRDS(
  EPI.AMP,
  file.path(repo_root, "processed_data", "epithelial", "clean", "EPI_AMP_CLEAN.rds")
)

saveRDS(
  EPI.IST,
  file.path(repo_root, "processed_data", "epithelial", "clean", "EPI_IST_CLEAN.rds")
)

# Merge epithelial cells and repeat SCTransform

EPI.combined <- merge(
  EPI.INF,
  y = list(EPI.AMP, EPI.IST),
  add.cell.ids = c("INF", "AMP", "IST"),
  project = "Epithelial_Combined"
)

EPI.combined <- SCTransform(
  EPI.combined,
  vars.to.regress = c("percent.mt", "percent.ribo"),
  verbose = FALSE
)

# Remove genes with zero expression in SCT data

expr_sct <- GetAssayData(
  EPI.combined,
  assay = "SCT",
  layer = "data"
)

zero_genes <- rownames(expr_sct)[
  Matrix::rowSums(expr_sct) == 0
]

cat("Genes with all-zero values in SCT@data:", length(zero_genes), "\n")

if (length(zero_genes) > 0) {
  EPI.combined <- subset(
    EPI.combined,
    features = setdiff(rownames(expr_sct), zero_genes)
  )
}

# PCA and Harmony integration

EPI.combined <- RunPCA(
  EPI.combined,
  assay = "SCT",
  npcs = 30,
  verbose = FALSE
)

EPI.combined <- RunHarmony(
  object = EPI.combined,
  group.by.vars = "orig.ident",
  reduction.use = "pca",
  dims.use = 1:30,
  verbose = FALSE
)

# Region-specific epithelial clustering

# Clustering uses the first 30 Harmony dimensions and resolution 0.9.

cluster_epithelial_region <- function(object, tissue_name, prefix) {
  
  region <- subset(
    object,
    tissue == tissue_name
  )
  
  region <- RunPCA(
    region,
    assay = "SCT",
    npcs = 30,
    verbose = FALSE
  )
  
  region <- FindNeighbors(
    region,
    reduction = "harmony",
    dims = 1:30,
    verbose = FALSE
  )
  
  region <- FindClusters(
    region,
    resolution = 0.9,
    verbose = FALSE
  )
  
  region <- RunUMAP(
    region,
    reduction = "harmony",
    dims = 1:30,
    verbose = FALSE,
    seed.use = 12345
  )
  
  region <- PrepSCTFindMarkers(
    region,
    assay = "SCT",
    verbose = TRUE
  )
  
  markers <- FindAllMarkers(
    region,
    assay = "SCT",
    verbose = TRUE
  )
  
  write_xlsx(
    markers,
    file.path(
      repo_root,
      "processed_data",
      "epithelial",
      "clustered",
      paste0(prefix, "_epithelial_cluster_markers.xlsx")
    )
  )
  
  region
}

EPI.INF <- cluster_epithelial_region(
  EPI.combined,
  "Infundibulum",
  "INF"
)

EPI.AMP <- cluster_epithelial_region(
  EPI.combined,
  "Ampulla",
  "AMP"
)

EPI.IST <- cluster_epithelial_region(
  EPI.combined,
  "Isthmus",
  "IST"
)

# Add region suffix to cluster identifiers

rename_and_order_clusters_safe <- function(object, suffix) {
  
  current <- as.character(object$seurat_clusters)
  cleaned <- gsub("(_AMP|_INF|_IST)+$", "", current)
  new_names <- paste0(cleaned, "_", suffix)
  
  unique_clusters <- unique(new_names)
  cluster_nums <- as.numeric(
    gsub(paste0("_", suffix), "", unique_clusters)
  )
  
  ordered_levels <- unique_clusters[
    order(cluster_nums)
  ]
  
  object$seurat_clusters <- factor(
    new_names,
    levels = ordered_levels,
    ordered = TRUE
  )
  
  Idents(object) <- object$seurat_clusters
  
  object
}

EPI.INF <- rename_and_order_clusters_safe(EPI.INF, "INF")
EPI.AMP <- rename_and_order_clusters_safe(EPI.AMP, "AMP")
EPI.IST <- rename_and_order_clusters_safe(EPI.IST, "IST")

# Save clustered epithelial objects

saveRDS(
  EPI.INF,
  file.path(repo_root, "processed_data", "epithelial", "clustered", "EPI_INF_SCT_clusters.rds")
)

saveRDS(
  EPI.AMP,
  file.path(repo_root, "processed_data", "epithelial", "clustered", "EPI_AMP_SCT_clusters.rds")
)

saveRDS(
  EPI.IST,
  file.path(repo_root, "processed_data", "epithelial", "clustered", "EPI_IST_SCT_clusters.rds")
)