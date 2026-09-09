# 03_epithelial_reanalysis.R
# Bovine oviduct single-cell RNA-seq
# Epithelial-cell cleaning, SCTransform, Harmony integration and reclustering
# This script reconstructs the epithelial-cell analysis from the annotated
# all-cell objects. Exact manuscript UMAPs, cluster identities and downstream
# figures are reproduced in script 04 from the archived epithelial checkpoints.

# Reproducibility
RNGkind("L'Ecuyer-CMRG")
set.seed(12345)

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

library(Seurat)
library(dplyr)
library(Matrix)
library(writexl)
library(ggplot2)
library(patchwork)
library(harmony)

input_all_dir <- file.path(repo_root, "processed_data", "all_cells", "annotated")
epi_input_dir <- file.path(repo_root, "processed_data", "epithelial", "input")
reanalysis_clean_dir <- file.path(repo_root, "processed_data", "reanalysis", "epithelial", "clean")
reanalysis_clustered_dir <- file.path(repo_root, "processed_data", "reanalysis", "epithelial", "clustered")
results_dir <- file.path(repo_root, "results", "reanalysis", "epithelial")
marker_dir <- file.path(results_dir, "cluster_markers")

dir.create(epi_input_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(reanalysis_clean_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(reanalysis_clustered_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(marker_dir, recursive = TRUE, showWarnings = FALSE)

# -----------------------------------------------------------------------------
# 1. Extract epithelial cells from the annotated all-cell objects
# -----------------------------------------------------------------------------

ALL.INF <- readRDS(file.path(input_all_dir, "ALL_INF_annotated.rds"))
ALL.AMP <- readRDS(file.path(input_all_dir, "ALL_AMP_annotated.rds"))
ALL.IST <- readRDS(file.path(input_all_dir, "ALL_IST_annotated.rds"))

# Historical epithelial definition: ES, EC, ET, E*1 and E*2.
# EN populations are deliberately excluded.
epithelial_pattern <- "^(ES|EC|ET|E\\*1|E\\*2)"

extract_epithelial <- function(object) {
  
  if (!"cluster_sequential_base" %in% colnames(object@meta.data)) {
    stop("Missing cluster_sequential_base metadata required for epithelial extraction.")
  }
  
  keep <- grepl(
    epithelial_pattern,
    as.character(object$cluster_sequential_base)
  )
  
  if (!any(keep)) {
    stop("No epithelial cells matched the historical epithelial definition.")
  }
  
  subset(
    object,
    cells = Cells(object)[keep]
  )
}

EPI.INF <- extract_epithelial(ALL.INF)
EPI.AMP <- extract_epithelial(ALL.AMP)
EPI.IST <- extract_epithelial(ALL.IST)

saveRDS(EPI.INF, file.path(epi_input_dir, "EPI_INF.rds"))
saveRDS(EPI.AMP, file.path(epi_input_dir, "EPI_AMP.rds"))
saveRDS(EPI.IST, file.path(epi_input_dir, "EPI_IST.rds"))

cell_counts <- bind_rows(
  as.data.frame(table(EPI.INF$orig.ident)) %>% mutate(region = "Infundibulum"),
  as.data.frame(table(EPI.AMP$orig.ident)) %>% mutate(region = "Ampulla"),
  as.data.frame(table(EPI.IST$orig.ident)) %>% mutate(region = "Isthmus")
) %>%
  rename(sample = Var1, cell_count = Freq)

write.csv(
  cell_counts,
  file.path(results_dir, "epithelial_cell_counts_by_sample.csv"),
  row.names = FALSE
)

rm(ALL.INF, ALL.AMP, ALL.IST)
gc()

# -----------------------------------------------------------------------------
# 2. Reset epithelial subsets to RNA counts (historical cleaning step)
# -----------------------------------------------------------------------------

clean_epithelial_object <- function(object) {
  DefaultAssay(object) <- "RNA"
  
  if (!"animal" %in% colnames(object@meta.data)) {
    object$animal <- factor(gsub("[A-Z]+", "", object$orig.ident))
  }
  
  for (red_name in names(object@reductions)) {
    object@reductions[[red_name]] <- NULL
  }
  
  for (graph_name in names(object@graphs)) {
    object@graphs[[graph_name]] <- NULL
  }
  
  assays_to_remove <- setdiff(names(object@assays), "RNA")
  for (assay_name in assays_to_remove) {
    object[[assay_name]] <- NULL
  }
  
  Idents(object) <- "orig.ident"
  
  cols_keep <- c(
    "orig.ident", "tissue", "animal", "nCount_RNA", "nFeature_RNA",
    "percent.mt", "percent.ribo"
  )
  
  missing_cols <- setdiff(cols_keep, colnames(object@meta.data))
  if (length(missing_cols) > 0) {
    stop("Missing required epithelial metadata columns: ", paste(missing_cols, collapse = ", "))
  }
  
  object@meta.data <- object@meta.data[, cols_keep, drop = FALSE]
  object
}

EPI.INF <- clean_epithelial_object(EPI.INF)
EPI.AMP <- clean_epithelial_object(EPI.AMP)
EPI.IST <- clean_epithelial_object(EPI.IST)

saveRDS(EPI.INF, file.path(reanalysis_clean_dir, "EPI_INF_CLEAN.rds"))
saveRDS(EPI.AMP, file.path(reanalysis_clean_dir, "EPI_AMP_CLEAN.rds"))
saveRDS(EPI.IST, file.path(reanalysis_clean_dir, "EPI_IST_CLEAN.rds"))

# -----------------------------------------------------------------------------
# 3. Merge epithelial cells and repeat SCTransform
# -----------------------------------------------------------------------------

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

# Historical cleanup: remove genes with zero expression in SCT data.
expr_sct <- GetAssayData(EPI.combined, assay = "SCT", layer = "data")
zero_genes <- rownames(expr_sct)[Matrix::rowSums(expr_sct) == 0]

writeLines(zero_genes, file.path(results_dir, "genes_all_zero_SCT.txt"))
cat("Genes with all-zero values in SCT@data:", length(zero_genes), "\n")

if (length(zero_genes) > 0) {
  EPI.combined <- subset(
    EPI.combined,
    features = setdiff(rownames(expr_sct), zero_genes)
  )
}

# -----------------------------------------------------------------------------
# 4. PCA and Harmony integration
# -----------------------------------------------------------------------------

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

# LISI was used historically as a diagnostic of Harmony integration. It does
# not feed into clustering and is therefore optional here.
if (requireNamespace("lisi", quietly = TRUE)) {
  meta <- EPI.combined@meta.data
  pca_embed <- Embeddings(EPI.combined, "pca")[, 1:30, drop = FALSE]
  harmony_embed <- Embeddings(EPI.combined, "harmony")[, 1:30, drop = FALSE]
  
  ilisi_pca <- lisi::compute_lisi(pca_embed, meta, "orig.ident")
  ilisi_harmony <- lisi::compute_lisi(harmony_embed, meta, "orig.ident")
  clisi_pca <- lisi::compute_lisi(pca_embed, meta, "tissue")
  clisi_harmony <- lisi::compute_lisi(harmony_embed, meta, "tissue")
  
  lisi_summary <- data.frame(
    metric = c("iLISI_batch", "cLISI_tissue"),
    before = c(mean(ilisi_pca$orig.ident), mean(clisi_pca$tissue)),
    after = c(mean(ilisi_harmony$orig.ident), mean(clisi_harmony$tissue))
  )
  
  write_xlsx(lisi_summary, file.path(results_dir, "LISI_summary.xlsx"))
}

# -----------------------------------------------------------------------------
# 5. Region-specific epithelial clustering and DEG lists
# -----------------------------------------------------------------------------

cluster_epithelial_region <- function(object, tissue_name, prefix) {
  region <- subset(object, tissue == tissue_name)
  
  # Retained because this PCA call was present in the historical workflow.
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
    file.path(marker_dir, paste0(prefix, "_epithelial_cluster_markers.xlsx"))
  )
  
  region
}

EPI.INF <- cluster_epithelial_region(EPI.combined, "Infundibulum", "INF")
EPI.AMP <- cluster_epithelial_region(EPI.combined, "Ampulla", "AMP")
EPI.IST <- cluster_epithelial_region(EPI.combined, "Isthmus", "IST")

# -----------------------------------------------------------------------------
# 6. Add region suffixes to cluster IDs and save reanalysis objects
# -----------------------------------------------------------------------------

rename_and_order_clusters_safe <- function(object, suffix) {
  current <- as.character(object$seurat_clusters)
  cleaned <- gsub("(_AMP|_INF|_IST)+$", "", current)
  new_names <- paste0(cleaned, "_", suffix)
  
  unique_clusters <- unique(new_names)
  cluster_nums <- as.numeric(gsub(paste0("_", suffix), "", unique_clusters))
  ordered_levels <- unique_clusters[order(cluster_nums)]
  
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

saveRDS(EPI.INF, file.path(reanalysis_clustered_dir, "EPI_INF_SCT_clusters.rds"))
saveRDS(EPI.AMP, file.path(reanalysis_clustered_dir, "EPI_AMP_SCT_clusters.rds"))
saveRDS(EPI.IST, file.path(reanalysis_clustered_dir, "EPI_IST_SCT_clusters.rds"))

# Unannotated reanalysis UMAPs. These are diagnostic outputs and are not used
# as the canonical manuscript UMAPs.
p_INF <- DimPlot(EPI.INF, reduction = "umap", label = TRUE, pt.size = 0.1) + ggtitle("Infundibulum")
p_AMP <- DimPlot(EPI.AMP, reduction = "umap", label = TRUE, pt.size = 0.1) + ggtitle("Ampulla")
p_IST <- DimPlot(EPI.IST, reduction = "umap", label = TRUE, pt.size = 0.1) + ggtitle("Isthmus")

p_combined <- wrap_plots(p_INF, p_AMP, p_IST, ncol = 3, nrow = 1)

ggsave(
  file.path(results_dir, "UMAP_unannotated_reanalysis.png"),
  p_combined,
  width = 28,
  height = 8,
  dpi = 300
)

cat("\n03 epithelial reanalysis completed.\n")
