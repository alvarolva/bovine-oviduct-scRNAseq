# Bovine oviduct single-cell RNA-seq
# Manual cell-type annotation and extraction of epithelial populations
#
# Canonical input:
#   processed_data/manuscript_objects/ALL_INF_SCT_clusters.rds
#   processed_data/manuscript_objects/ALL_AMP_SCT_clusters.rds
#   processed_data/manuscript_objects/ALL_IST_SCT_clusters.rds
#
# These three RDS files are the archived historical Seurat objects used for the
# original downstream analysis. Script 02 deliberately starts from these objects
# rather than from a new execution of script 01.
#
# Output: cluster-marker tables, unannotated/annotated UMAPs,
# post-labeling marker BubblePlot, annotated Seurat objects and epithelial subsets.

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
dir.create(file.path(repo_root, "results", "all_cells", "cluster_markers"), recursive = TRUE, showWarnings = FALSE)

library(Seurat)
library(dplyr)
library(tidyr)
library(readxl)
library(writexl)
library(ggplot2)
library(ggrepel)
library(patchwork)

# Load clustered objects

manuscript_dir <- file.path(repo_root, "processed_data", "manuscript_objects")

historical_files <- c(
  INF = file.path(manuscript_dir, "ALL_INF_SCT_clusters.rds"),
  AMP = file.path(manuscript_dir, "ALL_AMP_SCT_clusters.rds"),
  IST = file.path(manuscript_dir, "ALL_IST_SCT_clusters.rds")
)

missing_historical_files <- historical_files[!file.exists(historical_files)]

if (length(missing_historical_files) > 0) {
  stop(
    "Missing canonical historical manuscript objects:\n",
    paste(missing_historical_files, collapse = "\n")
  )
}

ALL.INF <- readRDS(historical_files[["INF"]])
ALL.AMP <- readRDS(historical_files[["AMP"]])
ALL.IST <- readRDS(historical_files[["IST"]])


# Validate the historical cluster structure expected by the fixed manuscript
# annotation below.

validate_historical_object <- function(object, region, expected_n_clusters) {
  
  if (!"umap" %in% Reductions(object)) {
    stop(region, ": historical object does not contain a UMAP reduction.")
  }
  
  observed_levels <- levels(Idents(object))
  
  observed_numeric <- sub(
    paste0("_", region, "$"),
    "",
    observed_levels
  )
  
  expected_levels <- as.character(seq_len(expected_n_clusters) - 1L)
  
  if (!identical(observed_numeric, expected_levels)) {
    stop(
      region,
      ": historical cluster identities do not match the expected manuscript mapping.\n",
      "Expected cluster numbers: ",
      paste(expected_levels, collapse = ", "),
      "\nObserved identities: ",
      paste(observed_levels, collapse = ", ")
    )
  }
  
  invisible(TRUE)
}

validate_historical_object(ALL.INF, "INF", 21)
validate_historical_object(ALL.AMP, "AMP", 28)
validate_historical_object(ALL.IST, "IST", 32)


# Regenerate cluster-marker tables from the canonical historical objects.
# These tables are diagnostic outputs; the historical manual annotations below
# are fixed and are not inferred automatically from regenerated markers.

regenerate_cluster_markers <- function(object, prefix) {
  
  DefaultAssay(object) <- "SCT"
  
  markers <- tryCatch(
    FindAllMarkers(
      object,
      assay = "SCT",
      recorrect_umi = FALSE,
      verbose = TRUE
    ),
    error = function(e) {
      warning(
        prefix,
        ": marker regeneration failed under the current Seurat environment. ",
        "The canonical object and downstream manual annotation remain unchanged. ",
        "Error: ", conditionMessage(e)
      )
      return(NULL)
    }
  )
  
  if (!is.null(markers) && nrow(markers) > 0) {
    write_xlsx(
      markers,
      file.path(
        repo_root,
        "results",
        "all_cells",
        "cluster_markers",
        paste0(prefix, "_cluster_markers.xlsx")
      )
    )
  }
  
  invisible(markers)
}

markers_INF <- regenerate_cluster_markers(ALL.INF, "INF")
markers_AMP <- regenerate_cluster_markers(ALL.AMP, "AMP")
markers_IST <- regenerate_cluster_markers(ALL.IST, "IST")

# Unannotated UMAPs from the canonical historical objects
#
# Existing UMAP coordinates and historical cluster identities are used exactly as
# stored in the archived objects. No dimensional reduction or clustering is rerun.

p_INF_unannotated <- DimPlot(
  ALL.INF,
  reduction = "umap",
  label = TRUE,
  pt.size = 0.1
) +
  ggtitle("Infundibulum")

p_AMP_unannotated <- DimPlot(
  ALL.AMP,
  reduction = "umap",
  label = TRUE,
  pt.size = 0.1
) +
  ggtitle("Ampulla")

p_IST_unannotated <- DimPlot(
  ALL.IST,
  reduction = "umap",
  label = TRUE,
  pt.size = 0.1
) +
  ggtitle("Isthmus")

unannotated_umap <- wrap_plots(
  p_INF_unannotated,
  p_AMP_unannotated,
  p_IST_unannotated,
  ncol = 3
)

ggsave(
  file.path(repo_root, "results", "all_cells", "UMAP_unannotated.png"),
  unannotated_umap,
  width = 28,
  height = 8,
  dpi = 300
)


# Manual cell-type annotation

# Cluster-to-cell-type mappings.
#
# These mappings reproduce the historical manual annotation. They must be
# applied to the canonical historical cluster IDs and must not be re-estimated
# from a new clustering run.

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

# Historical cluster colour palettes
#
# These colours are preserved exactly from the original manuscript analysis.

custom_colors_subclusters_INF <- c(
  "01_ES" = "#B71C1C",
  "02_ES" = "#D32F2F",
  "03_ES" = "#F44336",
  "08_ES*" = "#FF5722",
  "13_ES" = "#E91E63",
  "18_ES" = "#FF4081",
  "16_E*1" = "#FF7043",
  "05_E*2" = "#FF8A65",
  "00_EC" = "#0D47A1",
  "10_EC" = "#1565C0",
  "11_EC" = "#1976D2",
  "14_EC" = "#1E88E5",
  "19_EC" = "#42A5F5",
  "04_ET" = "#1B5E20",
  "15_END" = "#D2691E",
  "17_FIB" = "#5D4037",
  "07_MØ" = "#4A148C",
  "12_MØ" = "#7B1FA2",
  "09_T" = "#E65100",
  "06_T/NK" = "#FF6D00",
  "20_T/NK" = "#FF9800"
)

custom_colors_subclusters_AMP <- c(
  "01_ES" = "#B71C1C",
  "02_ES" = "#C62828",
  "04_ES" = "#D32F2F",
  "06_ES" = "#E53935",
  "07_ES" = "#F44336",
  "18_ES" = "#EF5350",
  "19_ES" = "#E57373",
  "25_E*1" = "#D84315",
  "03_E*2" = "#E64A19",
  "22_E*2" = "#FF5722",
  "23_E*2" = "#FF7043",
  "05_EC" = "#0D47A1",
  "14_EC" = "#1565C0",
  "15_EC" = "#1976D2",
  "26_EC" = "#1E88E5",
  "00_ET" = "#1B5E20",
  "08_ET" = "#2E7D32",
  "09_ET" = "#388E3C",
  "10_ET*" = "#43A047",
  "12_ET" = "#4CAF50",
  "13_EN" = "#FFC400",
  "20_EN" = "#FFAB00",
  "11_MØ" = "#4A148C",
  "21_MØ*" = "#6A1B9A",
  "24_B" = "#8E24AA",
  "16_T" = "#E65100",
  "27_T/NK" = "#FF8F00",
  "17_CLP" = "#FF4081"
)

custom_colors_subclusters_IST <- c(
  "00_ES" = "#D32F2F",
  "01_ES" = "#C2185B",
  "04_ES" = "#E91E63",
  "05_ES" = "#F44336",
  "09_ES" = "#FF5722",
  "11_ES" = "#FF7043",
  "12_ES" = "#FF8A65",
  "14_ES" = "#FFAB91",
  "16_ES" = "#FFCDD2",
  "25_ES" = "#D50000",
  "07_E*1" = "#B71C1C",
  "08_E*2" = "#FF5252",
  "18_E*2" = "#FF4081",
  "20_E*2" = "#FF80AB",
  "03_EC" = "#1E88E5",
  "27_EC" = "#1976D2",
  "02_ET" = "#388E3C",
  "21_ET" = "#0B6623",
  "24_ET" = "#2E8B57",
  "31_ET" = "#4CAF50",
  "15_T" = "#FF6D00",
  "26_T" = "#FF9100",
  "06_T/NK" = "#FFAB40",
  "10_T/NK" = "#FF7043",
  "28_T/NK" = "#FF9800",
  "17_NK" = "#FFB74D",
  "30_NK" = "#FFCC80",
  "13_MØ" = "#6A1B9A",
  "19_MØ" = "#9C27B0",
  "22_END" = "#D2691E",
  "23_FIB" = "#795548",
  "29_B" = "#9C4D97"
)

map_historical_colors <- function(mapping, historical_colors) {
  mapped_colors <- historical_colors[mapping$old_name]
  names(mapped_colors) <- mapping$new_name_with_percent
  mapped_colors
}

custom_colors_sequential_INF <- map_historical_colors(
  mapping_INF,
  custom_colors_subclusters_INF
)

custom_colors_sequential_AMP <- map_historical_colors(
  mapping_AMP,
  custom_colors_subclusters_AMP
)

custom_colors_sequential_IST <- map_historical_colors(
  mapping_IST,
  custom_colors_subclusters_IST
)

# Annotated UMAPs

# UMAP coordinates are taken from the clustered Seurat objects and are not recalculated.

make_umap <- function(object, title, cluster_colors) {
  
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
    pt.size = 0.1,
    cols = cluster_colors
  ) +
    labs(title = title) +
    theme(
      plot.title = element_text(
        face = "bold",
        size = 20,
        hjust = 0.5
      ),
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      legend.title = element_text(face = "bold", size = 12)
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
    ) +
    guides(
      color = guide_legend(
        ncol = 1,
        title = title,
        override.aes = list(size = 4)
      )
    )
}

p_INF <- make_umap(
  ALL.INF,
  "Infundibulum",
  custom_colors_sequential_INF
)

p_AMP <- make_umap(
  ALL.AMP,
  "Ampulla",
  custom_colors_sequential_AMP
)

p_IST <- make_umap(
  ALL.IST,
  "Isthmus",
  custom_colors_sequential_IST
)

final_umap <- wrap_plots(p_INF, p_AMP, p_IST, ncol = 3)

ggsave(
  file.path(repo_root, "results", "all_cells", "UMAP_annotated.png"),
  final_umap,
  width = 28,
  height = 8,
  dpi = 300
)


# Post-labeling marker BubblePlot
#
# Historical implementation used in the manuscript. The original cluster labels
# WITH percentages are retained because they distinguish identically named
# clusters across oviduct regions. The only deliberate terminology update is
# "Basal cells" -> "Epithelial subsets".

marker_file <- file.path(repo_root, "metadata", "markers.xlsx")

if (!file.exists(marker_file)) {
  stop("Missing marker panel: ", marker_file)
}

# Merge annotated Seurat objects exactly as in the historical analysis.
ALL.merged <- merge(
  ALL.INF,
  y = list(ALL.AMP, ALL.IST),
  add.cell.ids = c("INF", "AMP", "IST")
)

# Standardize tissue labels and preserve historical plotting order.
ALL.merged@meta.data$tissue <- recode(
  ALL.merged@meta.data$tissue,
  "Ampulla" = "AMP",
  "Infundibulum" = "INF",
  "Isthmus" = "IST"
)

ALL.merged$tissue <- factor(
  ALL.merged$tissue,
  levels = c("INF", "AMP", "IST"),
  labels = c("Infundibulum", "Ampulla", "Isthmus"),
  ordered = TRUE
)

# Load marker table.
gene_table <- read_excel(marker_file)

gene_categories <- gene_table %>%
  pivot_longer(
    cols = everything(),
    names_to = "category",
    values_to = "gene"
  ) %>%
  filter(!is.na(gene))

# Apply only the agreed manuscript-facing terminology update.
gene_categories$category <- trimws(as.character(gene_categories$category))
gene_categories$category[
  gene_categories$category %in% c(
    "Basal cells",
    "Epithelial basal",
    "Epithelial   basal",
    "Epithelial basal cells"
  )
] <- "Epithelial subsets"

# Historical category order, with Basal cells renamed to Epithelial subsets.
category_levels <- c(
  "Epithelial cells",
  "Epithelial secretory",
  "Epithelial multiciliated",
  "Epithelial subsets",
  "Neuronal markers",
  "Endothelial cells",
  "Fibroblasts",
  "Smooth muscle cell",
  "Myeloid cells",
  "B cells",
  "T/NK"
)

category_labels <- c(
  "Epithelial\ncells",
  "Epithelial\nSecretory",
  "Epithelial\nMulticiliated",
  "Epithelial\nsubsets",
  "Neuronal",
  "Endothelial",
  "Fibroblasts",
  "Smooth\nmuscle",
  "Myeloid",
  "B",
  "T/NK"
)

# Fail explicitly if markers.xlsx contains an unexpected category, rather than
# silently dropping it when converting to a factor.
observed_categories <- unique(as.character(gene_categories$category))
missing_from_expected <- setdiff(observed_categories, category_levels)
if (length(missing_from_expected) > 0) {
  stop(
    "Unexpected marker categories in metadata/markers.xlsx: ",
    paste(missing_from_expected, collapse = ", ")
  )
}

gene_categories$category <- factor(
  gene_categories$category,
  levels = category_levels,
  labels = category_labels,
  ordered = TRUE
)

# Use the historical sequential labels WITH percentages.
original_idents <- Idents(ALL.merged)
Idents(ALL.merged) <- "cluster_sequential"

custom_cluster_order <- c(
  # ES clusters
  "ES 1 (10.3%)", "ES 1 (9.6%)", "ES 1 (9.7%)",
  "ES 2 (8.7%)", "ES 2 (9.3%)", "ES 2 (9.5%)",
  "ES 3 (7.2%)", "ES 3 (8.1%)", "ES 3 (8.3%)",
  "ES 4 (2.9%)", "ES 4 (6.7%)", "ES 4 (7.3%)",
  "ES 5 (1.1%)", "ES 5 (3.1%)", "ES 5 (6.7%)",
  "ES 6 (0.8%)", "ES 6 (2.8%)",
  "ES 7 (0.7%)", "ES 7 (2.7%)",
  "ES 8 (2.3%)",
  "ES 9 (2%)",
  "ES 10 (1%)",
  "ES* 1 (5.7%)",
  
  # EC clusters
  "EC 1 (10%)", "EC 1 (7.8%)", "EC 1 (8.4%)",
  "EC 2 (0.8%)", "EC 2 (2.6%)", "EC 2 (4.3%)",
  "EC 3 (2%)", "EC 3 (4%)",
  "EC 4 (0.1%)", "EC 4 (2.7%)",
  "EC 5 (1.1%)",
  
  # ET clusters
  "ET 1 (8.2%)", "ET 1 (9.6%)", "ET 1 (9%)",
  "ET 2 (1.4%)", "ET 2 (6.4%)",
  "ET 3 (1%)", "ET 3 (4.4%)",
  "ET 4 (0.2%)", "ET 4 (2.8%)",
  "ET* 1 (3.1%)",
  
  # E* clusters
  "E*1 1 (0.2%)", "E*1 1 (1.4%)", "E*1 1 (4.2%)",
  "E*2 1 (3.6%)", "E*2 1 (7.5%)", "E*2 1 (8.4%)",
  "E*2 2 (0.5%)", "E*2 2 (1.7%)",
  "E*2 3 (0.3%)", "E*2 3 (1.6%)",
  
  # EN clusters
  "EN 1 (2.8%)", "EN 2 (0.6%)",
  
  # FIB clusters
  "FIB 1 (1.1%)", "FIB 1 (1.4%)",
  
  # END clusters
  "END 1 (1.2%)", "END 1 (1.4%)",
  
  # MØ clusters
  "MØ 1 (2.4%)", "MØ 1 (2.8%)", "MØ 1 (5.8%)",
  "MØ 2 (1.6%)", "MØ 2 (3.9%)",
  "MØ* 1 (0.5%)",
  
  # T clusters
  "T 1 (1.4%)", "T 1 (2.1%)", "T 1 (5.1%)",
  "T 2 (0.8%)",
  
  # T/NK clusters
  "T/NK 1 (0.1%)", "T/NK 1 (5.2%)", "T/NK 1 (6.3%)",
  "T/NK 2 (0.7%)", "T/NK 2 (2.8%)",
  "T/NK 3 (0.6%)",
  
  # NK clusters
  "NK 1 (1.9%)", "NK 2 (0.4%)",
  
  # B clusters
  "B 1 (0.2%)", "B 1 (0.5%)",
  
  # CLP cluster
  "CLP 1 (0.9%)"
)

Idents(ALL.merged) <- factor(
  Idents(ALL.merged),
  levels = custom_cluster_order
)

# Historical DotPlot implementation.
p_bubble_final <- DotPlot(
  ALL.merged,
  features = unique(gene_categories$gene),
  dot.scale = 4
) +
  RotatedAxis() +
  ggtitle("") +
  theme(
    axis.text.x = element_text(size = 8, angle = 90),
    axis.text.y = element_text(size = 6),
    legend.text = element_text(size = 8),
    legend.title = element_text(size = 10),
    axis.title.x = element_blank(),
    axis.title.y = element_blank()
  )

# Add marker-category information exactly as in the historical code.
p_bubble_final$data <- merge(
  p_bubble_final$data,
  gene_categories,
  by.x = "features.plot",
  by.y = "gene"
)

id_to_tissue <- ALL.merged@meta.data %>%
  group_by(seurat_clusters = ALL.merged@active.ident) %>%
  summarise(tissue = first(tissue), .groups = "drop")

p_bubble_final$data <- p_bubble_final$data %>%
  left_join(id_to_tissue, by = c("id" = "seurat_clusters"))

# Historical faceting: tissue by marker category.
p_bubble_final <- p_bubble_final +
  facet_grid(
    tissue ~ category,
    scales = "free",
    space = "free",
    switch = "y",
    drop = TRUE
  ) +
  theme(
    strip.text.x = element_text(angle = 0, hjust = 0.5, size = 6, face = "bold"),
    strip.text.y = element_text(angle = 0, hjust = 0.5, size = 6, face = "bold"),
    strip.background = element_blank(),
    strip.placement = "outside"
  )

ggsave(
  file.path(repo_root, "results", "all_cells", "BubblePlot_postLabeling.png"),
  plot = p_bubble_final,
  width = 45,
  height = 20,
  units = "cm",
  dpi = 300
)

# Restore merged-object identities after plotting.
Idents(ALL.merged) <- original_idents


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