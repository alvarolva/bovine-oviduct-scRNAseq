# Bovine oviduct single-cell RNA-seq
# QC, SCTransform normalization and first-round region-specific clustering
#
# Input: PIPseeker v3.3 raw gene-by-cell count matrices for 15 samples
# Output: clustered Seurat objects, marker tables and unannotated UMAPs

# Reproducibility
set.seed(12345)
RNGkind("L'Ecuyer-CMRG")

# Project root
# The script can be run from the repository root or from the scripts directory.
repo_root <- if (dir.exists("Matrix")) {
  normalizePath(".")
} else if (dir.exists("../Matrix")) {
  normalizePath("..")
} else {
  stop("Could not find the project root. Expected a 'Matrix' directory.")
}

# Parallel execution
library(future)
library(future.apply)

plan("multisession", workers = 3)
options(future.globals.maxSize = 80 * 1024^3)

# Output directories
dir.create(file.path(repo_root, "processed_data", "all_cells"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(repo_root, "results", "all_cells"), recursive = TRUE, showWarnings = FALSE)

library(Seurat)
library(dplyr)
library(Matrix)
library(writexl)
library(ggplot2)
library(patchwork)

# 1. Import raw count matrices

# The analysis starts from the raw gene-by-cell count matrices generated with PIPseeker v3.3.

sample_ids <- c(
  paste0("IST", 1:5),
  paste0("AMP", 1:5),
  paste0("INF", 1:5)
)

sample_dirs <- setNames(
  file.path(repo_root, "Matrix", paste0(sample_ids, "_raw_matrix")),
  sample_ids
)

missing_dirs <- sample_dirs[!dir.exists(sample_dirs)]
if (length(missing_dirs) > 0) {
  stop(
    "Missing matrix directories:\n",
    paste(missing_dirs, collapse = "\n")
  )
}

required_matrix_files <- c("barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz")
missing_files <- unlist(lapply(sample_dirs, function(sample_dir) {
  expected <- file.path(sample_dir, required_matrix_files)
  expected[!file.exists(expected)]
}), use.names = FALSE)

if (length(missing_files) > 0) {
  stop(
    "Missing matrix files:\n",
    paste(missing_files, collapse = "\n")
  )
}

seurat_list <- lapply(sample_ids, function(sample_id) {
  counts <- Read10X(data.dir = sample_dirs[[sample_id]])
  
  obj <- CreateSeuratObject(
    counts = counts,
    project = sample_id,
    min.cells = 3,
    min.features = 200
  )
  
  obj$tissue <- dplyr::case_when(
    grepl("^INF", sample_id) ~ "Infundibulum",
    grepl("^AMP", sample_id) ~ "Ampulla",
    grepl("^IST", sample_id) ~ "Isthmus"
  )
  
  # Animal identifier (1-5).
  obj$animal <- factor(gsub("[A-Z]+", "", sample_id))
  
  obj
})

names(seurat_list) <- sample_ids

# 2. Merge all samples

ALL.combined <- merge(
  x = seurat_list[[1]],
  y = seurat_list[-1],
  add.cell.ids = sample_ids,
  project = "ALL"
)

# 3. Quality control

gene_names <- rownames(ALL.combined)

# Mitochondrial genes.
# Mitochondrial feature prefix used for QC.
mito <- "KEH36"
mito_genes <- grep(paste0("^", mito), gene_names, value = TRUE)

ALL.combined <- PercentageFeatureSet(
  ALL.combined,
  features = mito_genes,
  col.name = "percent.mt"
)

# Ribosomal-associated feature pattern used for QC.
ribo <- "^MRPL|^MRPS|^RPL|^RPS|^PRPS|^RPS6|^DAP3|^HNRNPLL|^LOC515169|^TRPS1|^UBA52|^WIPF1"

ALL.combined <- PercentageFeatureSet(
  ALL.combined,
  pattern = ribo,
  col.name = "percent.ribo"
)

# Retain cells with:
# - 200-3000 detected genes
# - >= 200 RNA counts
# - <20% mitochondrial content
ALL.combined <- subset(
  ALL.combined,
  subset =
    nFeature_RNA >= 200 &
    nFeature_RNA <= 3000 &
    nCount_RNA >= 200 &
    percent.mt < 20
)

# Cell counts after QC
cell_counts <- as.data.frame(table(ALL.combined$orig.ident))
colnames(cell_counts) <- c("sample", "n_cells")
write.csv(
  cell_counts,
  file.path(repo_root, "results", "all_cells", "cell_counts_after_qc.csv"),
  row.names = FALSE
)

# 4. SCTransform normalization

ALL.combined <- SCTransform(
  ALL.combined,
  vars.to.regress = c("percent.mt", "percent.ribo"),
  verbose = FALSE
)

# 5. Remove genes with zero expression in the SCT data layer

# Remove genes with zero expression across all cells in the SCT data layer.

remove_zero_sct_genes <- function(object) {
  expr_sct <- GetAssayData(object, assay = "SCT", layer = "data")
  zero_genes <- rownames(expr_sct)[Matrix::rowSums(expr_sct) == 0]
  
  cat("Genes with all-zero values in SCT@data:", length(zero_genes), "\n")
  
  if (length(zero_genes) > 0) {
    object <- subset(
      object,
      features = setdiff(rownames(expr_sct), zero_genes)
    )
  }
  
  object
}

ALL.combined <- remove_zero_sct_genes(ALL.combined)

# 6. Region-specific clustering

# Each oviductal region is analysed independently after the common QC and SCTransform step.

cluster_region <- function(object, tissue_name, prefix) {
  
  region <- subset(object, tissue == tissue_name)
  DefaultAssay(region) <- "SCT"
  
  region <- RunPCA(
    region,
    assay = "SCT",
    verbose = FALSE
  )
  
  region <- FindNeighbors(
    region,
    dims = 1:50,
    verbose = FALSE
  )
  
  region <- FindClusters(
    region,
    resolution = 0.9,
    verbose = FALSE
  )
  
  # UMAP is computed from the first 50 principal components.
  region <- RunUMAP(
    region,
    dims = 1:50,
    verbose = FALSE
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
      "all_cells",
      paste0(prefix, "_cluster_markers.xlsx")
    )
  )
  
  saveRDS(
    region,
    file.path(
      repo_root,
      "processed_data",
      "all_cells",
      paste0("ALL_", prefix, "_SCT_clusters.rds")
    )
  )
  
  region
}

ALL.INF <- cluster_region(ALL.combined, "Infundibulum", "INF")
ALL.AMP <- cluster_region(ALL.combined, "Ampulla", "AMP")
ALL.IST <- cluster_region(ALL.combined, "Isthmus", "IST")

# 7. Unannotated UMAPs

p_INF <- DimPlot(ALL.INF, reduction = "umap", label = TRUE, pt.size = 0.1) +
  ggtitle("Infundibulum")

p_AMP <- DimPlot(ALL.AMP, reduction = "umap", label = TRUE, pt.size = 0.1) +
  ggtitle("Ampulla")

p_IST <- DimPlot(ALL.IST, reduction = "umap", label = TRUE, pt.size = 0.1) +
  ggtitle("Isthmus")

panel <- p_INF / p_AMP / p_IST

ggsave(
  file.path(repo_root, "results", "all_cells", "UMAP_unannotated.png"),
  plot = panel,
  width = 10,
  height = 24,
  dpi = 300
)