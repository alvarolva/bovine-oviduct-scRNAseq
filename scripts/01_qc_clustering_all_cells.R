# Bovine oviduct single-cell RNA-seq
# QC, SCTransform normalization and first-round region-specific clustering
#
# Input: PIPseeker v3.3 raw gene-by-cell count matrices for 15 samples
# Output: QC cell counts, re-analysis clustered Seurat objects, marker tables and unannotated UMAPs
#
# IMPORTANT REPRODUCIBILITY NOTE
# --------------------------------
# This script documents and reconstructs the upstream analysis from raw matrices.
# It is provided so the complete analysis can be rerun, but exact reproduction of
# the historical clustering/UMAP is not guaranteed across software versions.
#
# Exact manuscript reproduction does NOT use the objects generated here.
# Downstream manuscript reproduction starts in script 02 from the archived
# historical objects stored in:
#   processed_data/manuscript_objects/
#
# Outputs from this script are written to a separate reanalysis/ directory so
# they cannot overwrite the canonical historical manuscript objects.


# ==============================================================================
# Reproducibility
# ==============================================================================

RNGkind("L'Ecuyer-CMRG")
set.seed(12345)


# ==============================================================================
# Project root
# ==============================================================================

# The script can be run from the repository root or from the scripts directory.

repo_root <- if (dir.exists("Matrix")) {
  normalizePath(".")
} else if (dir.exists("../Matrix")) {
  normalizePath("..")
} else {
  stop("Could not find the project root. Expected a 'Matrix' directory.")
}


# ==============================================================================
# Parallel execution
# ==============================================================================

library(future)
library(future.apply)

plan("multisession", workers = 3)

options(
  future.globals.maxSize = 80 * 1024^3
)


# ==============================================================================
# Output directories
# ==============================================================================

dir.create(
  file.path(repo_root, "processed_data", "reanalysis", "all_cells"),
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  file.path(repo_root, "results", "reanalysis", "all_cells"),
  recursive = TRUE,
  showWarnings = FALSE
)
dir.create(
  file.path(repo_root, "results", "reanalysis", "all_cells", "cluster_markers"),
  recursive = TRUE,
  showWarnings = FALSE
)


# ==============================================================================
# Libraries
# ==============================================================================

library(Seurat)
library(dplyr)
library(Matrix)
library(writexl)
library(ggplot2)
library(patchwork)


# ==============================================================================
# 1. Import raw count matrices
# ==============================================================================

# The analysis starts from the raw gene-by-cell count matrices generated with
# PIPseeker v3.3.

sample_ids <- c(
  paste0("IST", 1:5),
  paste0("AMP", 1:5),
  paste0("INF", 1:5)
)

sample_dirs <- setNames(
  file.path(
    repo_root,
    "Matrix",
    paste0(sample_ids, "_raw_matrix")
  ),
  sample_ids
)

missing_dirs <- sample_dirs[!dir.exists(sample_dirs)]

if (length(missing_dirs) > 0) {
  stop(
    "Missing matrix directories:\n",
    paste(missing_dirs, collapse = "\n")
  )
}

required_matrix_files <- c(
  "barcodes.tsv.gz",
  "features.tsv.gz",
  "matrix.mtx.gz"
)

missing_files <- unlist(
  lapply(
    sample_dirs,
    function(sample_dir) {
      expected <- file.path(
        sample_dir,
        required_matrix_files
      )
      
      expected[!file.exists(expected)]
    }
  ),
  use.names = FALSE
)

if (length(missing_files) > 0) {
  stop(
    "Missing matrix files:\n",
    paste(missing_files, collapse = "\n")
  )
}


seurat_list <- lapply(
  sample_ids,
  function(sample_id) {
    
    counts <- Read10X(
      data.dir = sample_dirs[[sample_id]]
    )
    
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
    obj$animal <- factor(
      gsub("[A-Z]+", "", sample_id)
    )
    
    obj
  }
)

names(seurat_list) <- sample_ids


# ==============================================================================
# 2. Merge all samples
# ==============================================================================

ALL.combined <- merge(
  x = seurat_list[[1]],
  y = seurat_list[-1],
  add.cell.ids = sample_ids,
  project = "ALL"
)


# ==============================================================================
# 3. Quality control
# ==============================================================================

gene_names <- rownames(ALL.combined)


# Mitochondrial genes.
# Mitochondrial feature prefix used for QC.

mito <- "KEH36"

mito_genes <- grep(
  paste0("^", mito),
  gene_names,
  value = TRUE
)

ALL.combined <- PercentageFeatureSet(
  ALL.combined,
  features = mito_genes,
  col.name = "percent.mt"
)


# Ribosomal-associated feature pattern used for QC.

ribo <- paste0(
  "^MRPL|^MRPS|^RPL|^RPS|^PRPS|^RPS6|",
  "^DAP3|^HNRNPLL|^LOC515169|^TRPS1|^UBA52|^WIPF1"
)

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

cell_counts <- as.data.frame(
  table(ALL.combined$orig.ident)
)

colnames(cell_counts) <- c(
  "sample",
  "n_cells"
)

write.csv(
  cell_counts,
  file.path(
    repo_root,
    "results",
    "reanalysis",
    "all_cells",
    "cell_counts_after_qc.csv"
  ),
  row.names = FALSE
)


# ==============================================================================
# 4. SCTransform normalization
# ==============================================================================

ALL.combined <- SCTransform(
  ALL.combined,
  vars.to.regress = c(
    "percent.mt",
    "percent.ribo"
  ),
  verbose = FALSE
)


# ==============================================================================
# 5. Remove genes with zero expression in the SCT data layer
# ==============================================================================

remove_zero_sct_genes <- function(object) {
  
  expr_sct <- GetAssayData(
    object,
    assay = "SCT",
    layer = "data"
  )
  
  zero_genes <- rownames(expr_sct)[
    Matrix::rowSums(expr_sct) == 0
  ]
  
  cat(
    "Genes with all-zero values in SCT@data:",
    length(zero_genes),
    "\n"
  )
  
  if (length(zero_genes) > 0) {
    
    object <- subset(
      object,
      features = setdiff(
        rownames(expr_sct),
        zero_genes
      )
    )
  }
  
  object
}

ALL.combined <- remove_zero_sct_genes(
  ALL.combined
)


# ------------------------------------------------------------------------------
# Reproducibility checkpoint
#
# This does not modify the analysis. It stores the complete object immediately
# before region-specific subsetting and clustering so that expensive upstream
# calculations do not need to be repeated during troubleshooting.
# ------------------------------------------------------------------------------

saveRDS(
  ALL.combined,
  file.path(
    repo_root,
    "processed_data",
    "reanalysis",
    "all_cells",
    "ALL_combined_pre_regions.rds"
  )
)


# ==============================================================================
# 6. Prepare SCT assay for differential expression
# ==============================================================================
#
# IMPORTANT:
# PrepSCTFindMarkers() is run ONCE on the complete object, before regional
# subsetting. In the current Seurat 5.4.0 environment, running it after
# subsetting a region with multiple SCT models triggers a
# "subscript out of bounds" error.
#
# This prepared object is used ONLY for differential-expression testing.
# Region-specific PCA, neighbour graphs, clustering and UMAP are still
# calculated from the unprepared ALL.combined object so marker preparation
# does not alter the clustering path. This remains a compatibility rerun,
# not a guarantee of bit-identical manuscript clustering.
# ==============================================================================

ALL.combined.prepared <- PrepSCTFindMarkers(
  ALL.combined,
  assay = "SCT",
  verbose = TRUE
)


# ==============================================================================
# 7. Region-specific clustering
# ==============================================================================

# Each oviductal region is analysed independently after the common QC and
# SCTransform step.

cluster_region <- function(
    object,
    prepared_object,
    tissue_name,
    prefix
) {
  
  # ---------------------------------------------------------------------------
  # Region subset for dimensional reduction and clustering
  # ---------------------------------------------------------------------------
  
  region <- subset(
    object,
    tissue == tissue_name
  )
  
  DefaultAssay(region) <- "SCT"
  
  
  # ---------------------------------------------------------------------------
  # PCA
  # ---------------------------------------------------------------------------
  
  region <- RunPCA(
    region,
    assay = "SCT",
    verbose = FALSE
  )
  
  
  # ---------------------------------------------------------------------------
  # Nearest-neighbour graph
  # ---------------------------------------------------------------------------
  
  region <- FindNeighbors(
    region,
    dims = 1:50,
    verbose = FALSE
  )
  
  
  # ---------------------------------------------------------------------------
  # Clustering
  # ---------------------------------------------------------------------------
  
  region <- FindClusters(
    region,
    resolution = 0.9,
    verbose = FALSE
  )
  
  
  # ---------------------------------------------------------------------------
  # UMAP
  #
  # UMAP is computed from the first 50 principal components.
  # ---------------------------------------------------------------------------
  
  region <- RunUMAP(
    region,
    dims = 1:50,
    verbose = FALSE
  )
  
  
  # ---------------------------------------------------------------------------
  # Reproducibility checkpoint
  #
  # This checkpoint stores the exact region-level PCA/clustering/UMAP result
  # before differential-expression testing.
  # ---------------------------------------------------------------------------
  
  saveRDS(
    region,
    file.path(
      repo_root,
      "processed_data",
      "reanalysis",
      "all_cells",
      paste0(
        "ALL_",
        prefix,
        "_SCT_clusters_pre_markers.rds"
      )
    )
  )
  
  
  # ---------------------------------------------------------------------------
  # Region subset from the SCT object prepared for differential expression
  #
  # PrepSCTFindMarkers() has already been run once on ALL.combined.prepared.
  # We now subset that prepared object and transfer the cluster identities from
  # the independently clustered region object above.
  # ---------------------------------------------------------------------------
  
  region.prepared <- subset(
    prepared_object,
    tissue == tissue_name
  )
  
  DefaultAssay(region.prepared) <- "SCT"
  
  
  # ---------------------------------------------------------------------------
  # Safety check: both objects must contain exactly the same cells
  # ---------------------------------------------------------------------------
  
  if (!setequal(
    colnames(region),
    colnames(region.prepared)
  )) {
    stop(
      paste0(
        "Cell mismatch between clustered and prepared objects for ",
        tissue_name
      )
    )
  }
  
  
  # ---------------------------------------------------------------------------
  # Transfer original cluster identities
  # ---------------------------------------------------------------------------
  
  original_idents <- Idents(region)
  original_idents <- original_idents[colnames(region.prepared)]
  
  Idents(region.prepared) <- original_idents
  
  
  # Verify transfer before marker testing.
  
  if (!identical(
    as.character(Idents(region.prepared)),
    as.character(Idents(region)[colnames(region.prepared)])
  )) {
    stop(
      paste0(
        "Cluster identity transfer failed for ",
        tissue_name
      )
    )
  }
  
  
  # ---------------------------------------------------------------------------
  # Cluster markers
  # ---------------------------------------------------------------------------
  
  markers <- FindAllMarkers(
    region.prepared,
    assay = "SCT",
    recorrect_umi = FALSE,
    verbose = TRUE
  )
  
  
  # ---------------------------------------------------------------------------
  # Save marker table
  # ---------------------------------------------------------------------------
  
  write_xlsx(
    markers,
    file.path(
      repo_root,
      "results",
      "reanalysis",
      "all_cells",
      "cluster_markers",
      paste0(
        prefix,
        "_cluster_markers.xlsx"
      )
    )
  )
  
  
  # ---------------------------------------------------------------------------
  # Save final clustered object
  #
  # IMPORTANT:
  # Save the original clustered region object, not region.prepared. This keeps
  # PCA, graph, clusters and UMAP exactly on the original analytical path.
  # ---------------------------------------------------------------------------
  
  saveRDS(
    region,
    file.path(
      repo_root,
      "processed_data",
      "reanalysis",
      "all_cells",
      paste0(
        "ALL_",
        prefix,
        "_SCT_clusters.rds"
      )
    )
  )
  
  region
}


# Run the three anatomical regions.

ALL.INF <- cluster_region(
  ALL.combined,
  ALL.combined.prepared,
  "Infundibulum",
  "INF"
)

ALL.AMP <- cluster_region(
  ALL.combined,
  ALL.combined.prepared,
  "Ampulla",
  "AMP"
)

ALL.IST <- cluster_region(
  ALL.combined,
  ALL.combined.prepared,
  "Isthmus",
  "IST"
)


# ==============================================================================
# 8. Unannotated UMAPs
# ==============================================================================

p_INF <- DimPlot(
  ALL.INF,
  reduction = "umap",
  label = TRUE,
  pt.size = 0.1
) +
  ggtitle("Infundibulum")


p_AMP <- DimPlot(
  ALL.AMP,
  reduction = "umap",
  label = TRUE,
  pt.size = 0.1
) +
  ggtitle("Ampulla")


p_IST <- DimPlot(
  ALL.IST,
  reduction = "umap",
  label = TRUE,
  pt.size = 0.1
) +
  ggtitle("Isthmus")


panel <- p_INF / p_AMP / p_IST


ggsave(
  file.path(
    repo_root,
    "results",
    "reanalysis",
    "all_cells",
    "UMAP_unannotated.png"
  ),
  plot = panel,
  width = 10,
  height = 24,
  dpi = 300
)