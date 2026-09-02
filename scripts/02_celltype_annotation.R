# Bovine oviduct single-cell RNA-seq
# Manual cell-type annotation and extraction of epithelial populations
#
# Input: region-specific clustered Seurat objects and metadata/markers.xlsx
# Output: annotated Seurat objects, annotation figures and epithelial subsets

repo_root <- if (dir.exists("processed_data")) {
  normalizePath(".")
} else if (dir.exists("../processed_data")) {
  normalizePath("..")
} else {
  stop("Could not find the project root.")
}
dir.create(file.path(repo_root, "processed_data", "all_cells", "annotated"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(repo_root, "processed_data", "epithelial", "input"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(repo_root, "results", "all_cells"), recursive = TRUE, showWarnings = FALSE)

library(Seurat)
library(dplyr)
library(tidyr)
library(readxl)
library(writexl)
library(ggplot2)
library(ggrepel)
library(patchwork)

# Load clustered objects

ALL.INF <- readRDS(file.path(repo_root, "processed_data", "all_cells", "ALL_INF_SCT_clusters.rds"))
ALL.AMP <- readRDS(file.path(repo_root, "processed_data", "all_cells", "ALL_AMP_SCT_clusters.rds"))
ALL.IST <- readRDS(file.path(repo_root, "processed_data", "all_cells", "ALL_IST_SCT_clusters.rds"))

# Marker DotPlot before annotation

# Marker genes used to support manual annotation are stored in:

# `metadata/markers.xlsx`

marker_file <- file.path(repo_root, "metadata", "markers.xlsx")

if (file.exists(marker_file)) {
  
  ALL.merged <- merge(
    ALL.INF,
    y = list(ALL.AMP, ALL.IST),
    add.cell.ids = c("INF", "AMP", "IST")
  )
  
  gene_table <- read_excel(marker_file)
  
  gene_categories <- gene_table %>%
    pivot_longer(cols = everything(), names_to = "category", values_to = "gene") %>%
    filter(!is.na(gene))
  
  p_naive <- DotPlot(
    ALL.merged,
    features = unique(gene_categories$gene),
    dot.scale = 4
  ) +
    RotatedAxis()
  
  ggsave(
    file.path(repo_root, "results", "all_cells", "BubblePlot_preLabeling.png"),
    p_naive,
    width = 45,
    height = 20,
    units = "cm",
    dpi = 300
  )
}

# Manual cell-type annotation

# Cluster-to-cell-type mappings.

new_cluster_names_INF <- c(
  "00_EC","01_ES","02_ES","03_ES","04_ET","05_E*2","06_T/NK","07_MØ",
  "08_ES*","09_T","10_EC","11_EC","12_MØ","13_ES","14_EC","15_END",
  "16_E*1","17_FIB","18_ES","19_EC","20_T/NK"
)

new_cluster_names_AMP <- c(
  "00_ET","01_ES","02_ES","03_E*2","04_ES","05_EC",
  "06_ES","07_ES","08_ET","09_ET","10_ET*","11_MØ",
  "12_ET","13_EN","14_EC","15_EC","16_T","17_CLP",
  "18_ES","19_ES","20_EN","21_MØ*","22_E*2","23_E*2",
  "24_B","25_E*1","26_EC","27_T/NK"
)

new_cluster_names_IST <- c(
  "00_ES","01_ES","02_ET","03_EC","04_ES","05_ES",
  "06_T/NK","07_E*1","08_E*2","09_ES","10_T/NK","11_ES",
  "12_ES","13_MØ","14_ES","15_T","16_ES","17_NK",
  "18_E*2","19_MØ","20_E*2","21_ET","22_END","23_FIB",
  "24_ET","25_ES","26_T","27_EC","28_T/NK","29_B",
  "30_NK","31_ET"
)

desired_order_INF <- c(
  "01_ES","02_ES","03_ES","08_ES*","13_ES","18_ES",
  "16_E*1","05_E*2",
  "00_EC","10_EC","11_EC","14_EC","19_EC","04_ET",
  "15_END","17_FIB","07_MØ","12_MØ","09_T","06_T/NK","20_T/NK"
)

desired_order_AMP <- c(
  "01_ES","02_ES","04_ES","06_ES","07_ES","18_ES","19_ES",
  "05_EC","14_EC","15_EC","26_EC",
  "00_ET","08_ET","09_ET","10_ET*","12_ET",
  "25_E*1","03_E*2","22_E*2","23_E*2",
  "13_EN","20_EN","11_MØ","21_MØ*","24_B","16_T","27_T/NK","17_CLP"
)

desired_order_IST <- c(
  "00_ES","01_ES","04_ES","05_ES","09_ES","11_ES","12_ES","14_ES","16_ES","25_ES",
  "03_EC","27_EC",
  "02_ET","21_ET","24_ET","31_ET",
  "07_E*1","08_E*2","18_E*2","20_E*2",
  "22_END","23_FIB","13_MØ","19_MØ","29_B","15_T","26_T",
  "06_T/NK","10_T/NK","28_T/NK","17_NK","30_NK"
)

annotate_object <- function(object, new_names, desired_order) {
  
  if (length(new_names) != length(levels(object))) {
    stop("Number of manual annotations does not match the number of clusters.")
  }
  
  names(new_names) <- levels(object)
  object <- RenameIdents(object, new_names)
  
  Idents(object) <- factor(
    Idents(object),
    levels = desired_order
  )
  
  object$seurat_clusters <- factor(
    Idents(object),
    levels = desired_order
  )
  
  object
}

ALL.INF <- annotate_object(ALL.INF, new_cluster_names_INF, desired_order_INF)
ALL.AMP <- annotate_object(ALL.AMP, new_cluster_names_AMP, desired_order_AMP)
ALL.IST <- annotate_object(ALL.IST, new_cluster_names_IST, desired_order_IST)

# Sequential labels and cluster percentages

add_sequential_labels <- function(object, desired_order) {
  
  cluster_percentages <- round(
    (table(Idents(object)) / length(Idents(object))) * 100,
    1
  )
  
  mapping <- data.frame(
    old_name = desired_order,
    cell_type = gsub("^\\d+_", "", desired_order),
    stringsAsFactors = FALSE
  )
  
  mapping$sequential_number <- ave(
    seq_len(nrow(mapping)),
    mapping$cell_type,
    FUN = seq_along
  )
  
  mapping$new_base_name <- paste(
    mapping$cell_type,
    mapping$sequential_number
  )
  
  mapping$new_name_with_percent <- paste0(
    mapping$new_base_name,
    " (",
    cluster_percentages[mapping$old_name],
    "%)"
  )
  
  object$cluster_sequential <- factor(
    mapping$new_name_with_percent[
      match(as.character(Idents(object)), mapping$old_name)
    ],
    levels = mapping$new_name_with_percent
  )
  
  object$cluster_sequential_base <- factor(
    mapping$new_base_name[
      match(as.character(Idents(object)), mapping$old_name)
    ],
    levels = mapping$new_base_name
  )
  
  list(object = object, mapping = mapping)
}

tmp <- add_sequential_labels(ALL.INF, desired_order_INF)
ALL.INF <- tmp$object
mapping_INF <- tmp$mapping

tmp <- add_sequential_labels(ALL.AMP, desired_order_AMP)
ALL.AMP <- tmp$object
mapping_AMP <- tmp$mapping

tmp <- add_sequential_labels(ALL.IST, desired_order_IST)
ALL.IST <- tmp$object
mapping_IST <- tmp$mapping

# Annotated UMAPs

# UMAP coordinates are taken from the clustered Seurat objects and are not recalculated.

make_umap <- function(object, title) {
  
  umap_data <- Embeddings(object, "umap")
  meta <- object@meta.data
  meta$UMAP_1 <- umap_data[, 1]
  meta$UMAP_2 <- umap_data[, 2]
  
  centroids <- aggregate(
    cbind(UMAP_1, UMAP_2) ~ cluster_sequential_base,
    data = meta,
    FUN = mean
  )
  
  DimPlot(
    object,
    reduction = "umap",
    group.by = "cluster_sequential",
    label = FALSE,
    pt.size = 0.1
  ) +
    labs(title = title) +
    theme(
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank()
    ) +
    geom_label_repel(
      data = centroids,
      aes(
        x = UMAP_1,
        y = UMAP_2,
        label = cluster_sequential_base
      ),
      box.padding = 0.5,
      size = 3.5,
      fontface = "bold",
      max.overlaps = Inf
    )
}

p_INF <- make_umap(ALL.INF, "Infundibulum")
p_AMP <- make_umap(ALL.AMP, "Ampulla")
p_IST <- make_umap(ALL.IST, "Isthmus")

final_umap <- wrap_plots(p_INF, p_AMP, p_IST, ncol = 3)

ggsave(
  file.path(repo_root, "results", "all_cells", "UMAP_annotated.png"),
  final_umap,
  width = 28,
  height = 8,
  dpi = 300
)

# Save annotated objects

saveRDS(
  ALL.INF,
  file.path(repo_root, "processed_data", "all_cells", "annotated", "ALL_INF_annotated.rds")
)

saveRDS(
  ALL.AMP,
  file.path(repo_root, "processed_data", "all_cells", "annotated", "ALL_AMP_annotated.rds")
)

saveRDS(
  ALL.IST,
  file.path(repo_root, "processed_data", "all_cells", "annotated", "ALL_IST_annotated.rds")
)

# Extract epithelial cells

# Retain ES, EC, ET, E*1 and E*2 populations. EN populations are excluded.

epithelial_cell_types <- c("^ES", "^EC", "^ET", "^E\\*1", "^E\\*2")

filter_epithelial_cells <- function(object) {
  
  all_clusters <- unique(as.character(object$cluster_sequential_base))
  
  epithelial_clusters <- all_clusters[
    grep(
      paste(epithelial_cell_types, collapse = "|"),
      all_clusters
    )
  ]
  
  subset(
    object,
    cluster_sequential_base %in% epithelial_clusters
  )
}

EPI.INF <- filter_epithelial_cells(ALL.INF)
EPI.AMP <- filter_epithelial_cells(ALL.AMP)
EPI.IST <- filter_epithelial_cells(ALL.IST)

saveRDS(
  EPI.INF,
  file.path(repo_root, "processed_data", "epithelial", "input", "EPI_INF.rds")
)

saveRDS(
  EPI.AMP,
  file.path(repo_root, "processed_data", "epithelial", "input", "EPI_AMP.rds")
)

saveRDS(
  EPI.IST,
  file.path(repo_root, "processed_data", "epithelial", "input", "EPI_IST.rds")
)
