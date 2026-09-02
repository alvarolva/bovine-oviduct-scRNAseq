repo_root <- if (dir.exists("processed_data")) {
  normalizePath(".")
} else if (dir.exists("../processed_data")) {
  normalizePath("..")
} else {
  stop("Could not find the project root.")
}
dir.create(file.path(repo_root, "processed_data", "epithelial", "annotated"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(repo_root, "results", "epithelial"), recursive = TRUE, showWarnings = FALSE)

library(Seurat)
library(dplyr)
library(tidyr)
library(readxl)
library(writexl)
library(ggplot2)
library(ggrepel)
library(patchwork)

# Load epithelial clustering results

EPI.INF <- readRDS(file.path(repo_root, "processed_data", "epithelial", "clustered", "EPI_INF_SCT_clusters.rds"))
EPI.AMP <- readRDS(file.path(repo_root, "processed_data", "epithelial", "clustered", "EPI_AMP_SCT_clusters.rds"))
EPI.IST <- readRDS(file.path(repo_root, "processed_data", "epithelial", "clustered", "EPI_IST_SCT_clusters.rds"))

# Manual epithelial cluster annotation

# Cluster-to-cell-type mappings.

new_cluster_names_INF <- c(
  "00_ES","01_EC*1","02_EC*1","03_ET","04_ET","05_E*2","06_EC*1",
  "07_ES","08_ES","09_ES","10_EC*1","11_ET","12_EC*1","13_EC",
  "14_ES","15_E*1","16_ET","17_EC","18_E*2"
)

new_cluster_names_AMP <- c(
  "00_ET","01_ES","02_ES","03_E*2","04_ES","05_EC*1",
  "06_ES","07_ES","08_ET","09_EC","10_ES","11_ET",
  "12_ES","13_ET","14_EC*1","15_EC*1","16_ES","17_E*2",
  "18_ES","19_E*2","20_E*2","21_ES","22_E*1","23_ET"
)

new_cluster_names_IST <- c(
  "00_ES","01_ES","02_ES","03_EC*1","04_E*2","05_ET",
  "06_ES","07_ES","08_E*1","09_ET","10_ES","11_EC*1",
  "12_EC*1","13_ES","14_ET","15_ES","16_E*2","17_ES",
  "18_E*2","19_EC","20_EC","21_ET","22_ET"
)

desired_order_INF <- c(
  "00_ES","07_ES","08_ES","09_ES","14_ES",
  "15_E*1","05_E*2","18_E*2",
  "01_EC*1","02_EC*1","06_EC*1","10_EC*1","12_EC*1","13_EC","17_EC",
  "03_ET","04_ET","11_ET","16_ET"
)

desired_order_AMP <- c(
  "01_ES","02_ES","04_ES","06_ES","07_ES",
  "10_ES","12_ES","16_ES","18_ES","21_ES",
  "22_E*1",
  "03_E*2","17_E*2","19_E*2","20_E*2",
  "05_EC*1","09_EC","14_EC*1","15_EC*1",
  "00_ET","08_ET","11_ET","13_ET","23_ET"
)

desired_order_IST <- c(
  "00_ES","01_ES","02_ES","06_ES","07_ES","10_ES","13_ES",
  "15_ES","17_ES",
  "08_E*1",
  "04_E*2","16_E*2","18_E*2",
  "03_EC*1","11_EC*1","12_EC*1","19_EC","20_EC",
  "05_ET","09_ET","14_ET","21_ET","22_ET"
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

EPI.INF <- annotate_object(EPI.INF, new_cluster_names_INF, desired_order_INF)
EPI.AMP <- annotate_object(EPI.AMP, new_cluster_names_AMP, desired_order_AMP)
EPI.IST <- annotate_object(EPI.IST, new_cluster_names_IST, desired_order_IST)

# Sequential labels

# The first cluster within each cell type keeps the base name; additional clusters receive sequential numbers.

add_epithelial_labels <- function(object, desired_order) {
  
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
  
  # EC (without *) begins at EC 2 in the final naming scheme.
  mapping$sequential_number <- ifelse(
    mapping$cell_type == "EC",
    mapping$sequential_number + 1,
    mapping$sequential_number
  )
  
  is_first_cluster <- !duplicated(mapping$cell_type)
  
  mapping$new_base_name <- ifelse(
    mapping$cell_type == "EC",
    paste(mapping$cell_type, mapping$sequential_number),
    ifelse(
      is_first_cluster,
      mapping$cell_type,
      paste(mapping$cell_type, mapping$sequential_number)
    )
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

tmp <- add_epithelial_labels(EPI.INF, desired_order_INF)
EPI.INF <- tmp$object
mapping_INF <- tmp$mapping

tmp <- add_epithelial_labels(EPI.AMP, desired_order_AMP)
EPI.AMP <- tmp$object
mapping_AMP <- tmp$mapping

tmp <- add_epithelial_labels(EPI.IST, desired_order_IST)
EPI.IST <- tmp$object
mapping_IST <- tmp$mapping

# Final epithelial UMAPs

# Reuse UMAP embeddings generated during epithelial reclustering; no UMAP is recalculated here.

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

p_INF <- make_umap(EPI.INF, "Infundibulum")
p_AMP <- make_umap(EPI.AMP, "Ampulla")
p_IST <- make_umap(EPI.IST, "Isthmus")

combined_plot <- wrap_plots(
  p_INF,
  p_AMP,
  p_IST,
  ncol = 3,
  nrow = 1
)

ggsave(
  file.path(repo_root, "results", "epithelial", "EPI_UMAP_combined.png"),
  combined_plot,
  width = 28,
  height = 8,
  dpi = 300
)

# Final epithelial marker DotPlot

# Marker genes are read from:

# `metadata/markers.xlsx`

marker_file <- file.path(repo_root, "metadata", "markers.xlsx")

if (file.exists(marker_file)) {
  
  EPI.merged <- merge(
    EPI.INF,
    y = list(EPI.AMP, EPI.IST),
    add.cell.ids = c("INF", "AMP", "IST")
  )
  
  EPI.merged@meta.data$tissue <- recode(
    EPI.merged@meta.data$tissue,
    "Ampulla" = "AMP",
    "Infundibulum" = "INF",
    "Isthmus" = "IST"
  )
  
  EPI.merged$tissue <- factor(
    EPI.merged$tissue,
    levels = c("INF", "AMP", "IST"),
    labels = c("Infundibulum", "Ampulla", "Isthmus"),
    ordered = TRUE
  )
  
  epithelial_marker_categories <- c(
    "Epithelial cells",
    "Epithelial secretory",
    "Epithelial multiciliated",
    "Epithelial subsets"
  )
  
  gene_table <- read_excel(marker_file) %>%
    select(all_of(epithelial_marker_categories))
  
  gene_categories <- gene_table %>%
    pivot_longer(
      cols = everything(),
      names_to = "category",
      values_to = "gene"
    ) %>%
    filter(!is.na(gene))
  
  original_idents <- Idents(EPI.merged)
  Idents(EPI.merged) <- "cluster_sequential"
  
  p <- DotPlot(
    EPI.merged,
    features = unique(gene_categories$gene),
    dot.scale = 4
  ) +
    RotatedAxis() +
    ggtitle("") +
    theme(
      axis.text.x = element_text(size = 8, angle = 90, vjust = 0.5),
      axis.text.y = element_text(size = 8),
      legend.text = element_text(size = 8),
      legend.title = element_text(size = 10),
      axis.title.x = element_blank(),
      axis.title.y = element_blank()
    )
  
  p$data <- merge(
    p$data,
    gene_categories,
    by.x = "features.plot",
    by.y = "gene"
  )
  
  id_to_tissue <- EPI.merged@meta.data %>%
    group_by(seurat_clusters = EPI.merged@active.ident) %>%
    summarise(tissue = first(tissue), .groups = "drop")
  
  p$data <- p$data %>%
    left_join(
      id_to_tissue,
      by = c("id" = "seurat_clusters")
    )
  
  p <- p +
    facet_grid(
      tissue ~ category,
      scales = "free",
      space = "free",
      switch = "y",
      drop = TRUE
    ) +
    theme(
      strip.text.x = element_text(size = 9, face = "bold"),
      strip.text.y = element_text(size = 9, face = "bold"),
      strip.background = element_blank(),
      strip.placement = "outside"
    )
  
  ggsave(
    file.path(repo_root, "results", "epithelial", "BubblePlot_epithelialcells_postLabeling.png"),
    p,
    width = 30,
    height = 20,
    units = "cm",
    dpi = 300
  )
  
  Idents(EPI.merged) <- original_idents
  
} else {
  
  EPI.merged <- merge(
    EPI.INF,
    y = list(EPI.AMP, EPI.IST),
    add.cell.ids = c("INF", "AMP", "IST")
  )
}

# Cluster reference tables

make_reference <- function(object) {
  
  data.frame(
    cluster_number = as.character(object$seurat_clusters),
    cluster_name_base = as.character(object$cluster_sequential_base),
    cluster_name_with_percent = as.character(object$cluster_sequential)
  ) %>%
    distinct()
}

reference_INF <- make_reference(EPI.INF)
reference_AMP <- make_reference(EPI.AMP)
reference_IST <- make_reference(EPI.IST)

write_xlsx(
  list(
    INF_reference = reference_INF,
    AMP_reference = reference_AMP,
    IST_reference = reference_IST
  ),
  file.path(repo_root, "results", "epithelial", "cluster_reference_tables.xlsx")
)

# Save final annotated objects

saveRDS(
  EPI.INF,
  file.path(repo_root, "processed_data", "epithelial", "annotated", "EPI_INF_annotated.rds")
)

saveRDS(
  EPI.AMP,
  file.path(repo_root, "processed_data", "epithelial", "annotated", "EPI_AMP_annotated.rds")
)

saveRDS(
  EPI.IST,
  file.path(repo_root, "processed_data", "epithelial", "annotated", "EPI_IST_annotated.rds")
)

saveRDS(
  EPI.merged,
  file.path(repo_root, "processed_data", "epithelial", "annotated", "EPI_merged_annotated.rds")
)