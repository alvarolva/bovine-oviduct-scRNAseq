# 04_epithelial_annotation.R
# Exact manuscript reproduction from the archived epithelial Seurat checkpoints.
# The canonical RDS objects preserve the historical clustering and UMAP embeddings;
# this script regenerates DEG lists, manual annotation, manuscript UMAPs and the
# post-labeling marker BubblePlot without recalculating clustering or UMAP.

repo_root <- if (dir.exists("processed_data")) {
  normalizePath(".")
} else if (dir.exists("../processed_data")) {
  normalizePath("..")
} else {
  stop("Could not find the project root.")
}

library(Seurat)
library(dplyr)
library(tidyr)
library(readxl)
library(writexl)
library(ggplot2)
library(ggrepel)
library(patchwork)

canonical_dir <- file.path(repo_root, "processed_data", "manuscript_objects")
annotated_dir <- file.path(repo_root, "processed_data", "epithelial", "annotated")
results_dir <- file.path(repo_root, "results", "epithelial")
marker_dir <- file.path(results_dir, "cluster_markers")

dir.create(annotated_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(marker_dir, recursive = TRUE, showWarnings = FALSE)

# -----------------------------------------------------------------------------
# 1. Load canonical historical epithelial checkpoints
# -----------------------------------------------------------------------------

EPI.INF <- readRDS(file.path(canonical_dir, "EPI_INF_SCT_clusters.rds"))
EPI.AMP <- readRDS(file.path(canonical_dir, "EPI_AMP_SCT_clusters.rds"))
EPI.IST <- readRDS(file.path(canonical_dir, "EPI_IST_SCT_clusters.rds"))

validate_historical_object <- function(object, region, expected_n_clusters) {
  if (!"umap" %in% Reductions(object)) {
    stop(region, ": canonical historical object does not contain a UMAP reduction.")
  }
  
  observed_levels <- levels(Idents(object))
  observed_numeric <- sub(paste0("_", region, "$"), "", observed_levels)
  expected_levels <- as.character(seq_len(expected_n_clusters) - 1L)
  
  if (!identical(observed_numeric, expected_levels)) {
    stop(
      region, ": unexpected historical cluster IDs. Observed: ",
      paste(observed_levels, collapse = ", ")
    )
  }
  
  invisible(TRUE)
}

validate_historical_object(EPI.INF, "INF", 19)
validate_historical_object(EPI.AMP, "AMP", 24)
validate_historical_object(EPI.IST, "IST", 23)

# -----------------------------------------------------------------------------
# 2. Regenerate epithelial cluster DEG lists from canonical objects
# -----------------------------------------------------------------------------

regenerate_cluster_markers <- function(object, prefix) {
  DefaultAssay(object) <- "SCT"
  
  markers <- FindAllMarkers(
    object,
    assay = "SCT",
    recorrect_umi = FALSE,
    verbose = TRUE
  )
  
  write_xlsx(
    markers,
    file.path(marker_dir, paste0(prefix, "_epithelial_cluster_markers.xlsx"))
  )
  
  markers
}

markers_INF <- regenerate_cluster_markers(EPI.INF, "INF")
markers_AMP <- regenerate_cluster_markers(EPI.AMP, "AMP")
markers_IST <- regenerate_cluster_markers(EPI.IST, "IST")

# Unannotated canonical UMAPs before manual labels.
p0_INF <- DimPlot(EPI.INF, reduction = "umap", label = TRUE, pt.size = 0.1) + ggtitle("Infundibulum")
p0_AMP <- DimPlot(EPI.AMP, reduction = "umap", label = TRUE, pt.size = 0.1) + ggtitle("Ampulla")
p0_IST <- DimPlot(EPI.IST, reduction = "umap", label = TRUE, pt.size = 0.1) + ggtitle("Isthmus")

ggsave(
  file.path(results_dir, "EPI_UMAP_unannotated.png"),
  wrap_plots(p0_INF, p0_AMP, p0_IST, ncol = 3, nrow = 1),
  width = 28,
  height = 8,
  dpi = 300
)

# -----------------------------------------------------------------------------
# 3. Historical manual epithelial annotation
# -----------------------------------------------------------------------------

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
    stop("Number of manual annotations does not match the number of historical clusters.")
  }
  
  names(new_names) <- levels(object)
  object <- RenameIdents(object, new_names)
  Idents(object) <- factor(Idents(object), levels = desired_order)
  object$seurat_clusters <- factor(Idents(object), levels = desired_order)
  object
}

EPI.INF <- annotate_object(EPI.INF, new_cluster_names_INF, desired_order_INF)
EPI.AMP <- annotate_object(EPI.AMP, new_cluster_names_AMP, desired_order_AMP)
EPI.IST <- annotate_object(EPI.IST, new_cluster_names_IST, desired_order_IST)

add_epithelial_labels <- function(object, desired_order) {
  cluster_percentages <- round((table(Idents(object)) / length(Idents(object))) * 100, 1)
  
  mapping <- data.frame(
    old_name = desired_order,
    cell_type = gsub("^\\d+_", "", desired_order),
    stringsAsFactors = FALSE
  )
  
  mapping$sequential_number <- ave(
    seq_len(nrow(mapping)), mapping$cell_type, FUN = seq_along
  )
  
  # Historical final nomenclature: EC (without *) begins at EC 2.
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
    mapping$new_base_name, " (", cluster_percentages[mapping$old_name], "%)"
  )
  
  object$cluster_sequential <- factor(
    mapping$new_name_with_percent[match(as.character(Idents(object)), mapping$old_name)],
    levels = mapping$new_name_with_percent
  )
  
  object$cluster_sequential_base <- factor(
    mapping$new_base_name[match(as.character(Idents(object)), mapping$old_name)],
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

# -----------------------------------------------------------------------------
# 4. Historical epithelial UMAP colors
# -----------------------------------------------------------------------------

custom_colors_subclusters_INF <- c(
  # ES - Rojos a rosados (6 clusters)
  "00_ES" = "#B71C1C",     # Darkest red
  "07_ES" = "#D32F2F",     # Dark red
  "08_ES" = "#F44336",     # Red
  "09_ES" = "#E91E63",     # Pink-red
  "14_ES" = "#FF4081",     # Hot pink
  
  # E* - Salmones/naranjas (3 clusters)
  "15_E*1" = "#FF7043",     # Salmon
  "05_E*2" = "#FF8A65",   # Light salmon
  "18_E*2" = "#FFAB91",   # Very light salmon
  
  # EC - Azules (7 clusters)
  "01_EC*1" = "#0D47A1",   # Navy (darkest)
  "02_EC*1" = "#1565C0",   # Dark blue
  "06_EC*1" = "#1976D2",   # Royal blue
  "10_EC*1" = "#1E88E5",   # Blue
  "12_EC*1" = "#2196F3",   # Bright blue
  "13_EC" = "#42A5F5",     # Light blue
  "17_EC" = "#64B5F6",     # Very light blue
  
  # ET - Verdes (4 clusters)
  "03_ET" = "#1B5E20",     # Dark green
  "04_ET" = "#2E7D32",     # Medium dark green
  "11_ET" = "#388E3C",     # Forest green
  "16_ET" = "#43A047"      # Medium green
)

custom_colors_subclusters_AMP <- c(
  "01_ES" = "#8B0000",     # Darkest red
  "02_ES" = "#B22222",     # Very dark red
  "04_ES" = "#DC143C",     # Dark red
  "06_ES" = "#E53935",     # Medium dark red
  "07_ES" = "#F44336",     # Red
  "10_ES" = "#EF5350",     # Medium red
  "12_ES" = "#E91E63",     # Pink-red
  "16_ES" = "#EC407A",     # Pink
  "18_ES" = "#F06292",     # Light pink
  "21_ES" = "#F48FB1",    # Very light pink
  
  "22_E*1" = "#FF7043",     # Salmon
  
  "03_E*2" = "#FF8A65",   # Light salmon
  "17_E*2" = "#FFAB91",   # Very light salmon
  "19_E*2" = "#FFCCBC",   # Pale salmon
  "20_E*2" = "#FFE0B2",   # Cream salmon
  
  "05_EC*1" = "#0D47A1",   # Navy (darkest)
  "09_EC" = "#1565C0",     # Dark blue
  "14_EC*1" = "#1976D2",   # Royal blue
  "15_EC*1" = "#1E88E5",   # Blue
  
  "00_ET" = "#1B5E20",  # Dark green (híbrido ET/EC - verde oscuro)
  "08_ET" = "#2E7D32",     # Medium dark green
  "11_ET" = "#388E3C",     # Forest green
  "13_ET" = "#43A047",     # Medium green
  "23_ET" = "#4CAF50"      # Bright green
)

custom_colors_subclusters_IST <- c(
  "00_ES" = "#C62828",
  "01_ES" = "#D32F2F",
  "02_ES" = "#B71C1C",     # Darkest red
  "06_ES" = "#D32F2F",     # Dark red
  "07_ES" = "#F44336",     # Red
  "10_ES" = "#EF5350",     # Medium red
  "13_ES" = "#E91E63",     # Pink-red
  "15_ES" = "#EC407A",     # Pink
  "17_ES" = "#F06292",     # Light pink
  "08_E*1" = "#FF7043",     # Salmon
  "04_E*2" = "#FF8A65",   # Light salmon
  "16_E*2" = "#FFAB91",   # Very light salmon
  "18_E*2" = "#FFCCBC",   # Pale salmon
  "03_EC*1" = "#0D47A1",   # Navy (darkest)
  "11_EC*1" = "#1565C0",   # Dark blue
  "12_EC*1" = "#1976D2",   # Royal blue
  "19_EC" = "#1E88E5",     # Blue
  "20_EC" = "#42A5F5",     # Light blue
  "05_ET" = "#1B5E20",     # Dark green
  "09_ET" = "#2E7D32",     # Medium dark green
  "14_ET" = "#4CAF50",  # Purple (claro)
  "21_ET" = "#388E3C",     # Forest green
  "22_ET" = "#43A047"      # Medium green
)


map_historical_colors <- function(mapping, historical_colors) {
  mapped_colors <- historical_colors[mapping$old_name]
  names(mapped_colors) <- mapping$new_name_with_percent
  mapped_colors
}

colors_INF <- map_historical_colors(mapping_INF, custom_colors_subclusters_INF)
colors_AMP <- map_historical_colors(mapping_AMP, custom_colors_subclusters_AMP)
colors_IST <- map_historical_colors(mapping_IST, custom_colors_subclusters_IST)

make_umap <- function(object, title, colors) {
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
    cols = colors
  ) +
    labs(title = title) +
    theme(
      plot.title = element_text(face = "bold", size = 12, hjust = 0, vjust = 2),
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      legend.title = element_text(face = "bold", size = 12)
    ) +
    geom_label_repel(
      data = centroids,
      aes(x = UMAP_1, y = UMAP_2, label = cluster_sequential_base),
      box.padding = 0.5,
      size = 3.5,
      fontface = "bold",
      max.overlaps = Inf
    ) +
    guides(color = guide_legend(ncol = 1, title = title, override.aes = list(size = 4)))
}

p_INF <- make_umap(EPI.INF, "Infundibulum", colors_INF)
p_AMP <- make_umap(EPI.AMP, "Ampulla", colors_AMP)
p_IST <- make_umap(EPI.IST, "Isthmus", colors_IST)

ggsave(file.path(results_dir, "EPI_UMAP_INF.png"), p_INF, width = 12, height = 8, dpi = 300)
ggsave(file.path(results_dir, "EPI_UMAP_AMP.png"), p_AMP, width = 12, height = 8, dpi = 300)
ggsave(file.path(results_dir, "EPI_UMAP_IST.png"), p_IST, width = 12, height = 8, dpi = 300)

ggsave(
  file.path(results_dir, "EPI_UMAP_annotated.png"),
  wrap_plots(p_INF, p_AMP, p_IST, ncol = 3, nrow = 1),
  width = 28,
  height = 8,
  dpi = 300
)

# -----------------------------------------------------------------------------
# 5. Historical post-labeling epithelial BubblePlot
# -----------------------------------------------------------------------------

marker_file <- file.path(repo_root, "metadata", "markers.xlsx")
if (!file.exists(marker_file)) {
  stop("Missing manual marker panel: ", marker_file)
}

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

gene_table <- read_excel(marker_file)
names(gene_table) <- trimws(names(gene_table))

# Historical files used the basal-cell label; the final manuscript/repository
# terminology is "Epithelial subsets".
basal_variants <- c(
  "Basal cells", "Epithelial basal", "Epithelial basal cells", "Epithelial   basal"
)
names(gene_table)[names(gene_table) %in% basal_variants] <- "Epithelial subsets"

epithelial_marker_categories <- c(
  "Epithelial cells",
  "Epithelial secretory",
  "Epithelial multiciliated",
  "Epithelial subsets"
)

missing_categories <- setdiff(epithelial_marker_categories, names(gene_table))
if (length(missing_categories) > 0) {
  stop("Missing epithelial marker categories: ", paste(missing_categories, collapse = ", "))
}

gene_categories <- gene_table %>%
  select(all_of(epithelial_marker_categories)) %>%
  pivot_longer(cols = everything(), names_to = "category", values_to = "gene") %>%
  filter(!is.na(gene))

gene_categories$category <- factor(
  gene_categories$category,
  levels = epithelial_marker_categories,
  ordered = TRUE
)

original_idents <- Idents(EPI.merged)
Idents(EPI.merged) <- "cluster_sequential"


custom_cluster_order <- c(
  # INF - ES clusters (5)
  "ES (12.9%)", "ES 2 (6.1%)", "ES 3 (5.9%)", "ES 4 (5.1%)", "ES 5 (2.3%)",
  
  # AMP - ES clusters (10)  
  "ES (9.7%)", "ES 2 (9.6%)", "ES 3 (7.3%)", "ES 4 (6%)", "ES 5 (4.9%)",
  "ES 6 (3.6%)", "ES 7 (3.2%)", "ES 8 (1.6%)", "ES 9 (1.2%)", "ES 10 (0.4%)",
  
  # IST - ES clusters (9) - Note: now 9 instead of 7, includes ES/ET hybrids
  "ES (14.5%)", "ES 2 (13.2%)", "ES 3 (9.9%)", "ES 4 (4.5%)", "ES 5 (4.2%)",
  "ES 6 (3.4%)", "ES 7 (2.7%)", "ES 8 (2.6%)", "ES 9 (2%)",
  
  # INF - E*1 clusters (1)
  "E*1 (1.9%)",
  
  # AMP - E*1 clusters (1)
  "E*1 (0.4%)",
  
  # IST - E*1 clusters (1)
  "E*1 (4%)",
  
  # INF - E*2 clusters (2)
  "E*2 (7%)", "E*2 2 (0.2%)",
  
  # AMP - E*2 clusters (4)
  "E*2 (9.5%)", "E*2 2 (1.4%)", "E*2 3 (0.9%)", "E*2 4 (0.8%)",
  
  # IST - E*2 clusters (3)
  "E*2 (5.8%)", "E*2 2 (2.2%)", "E*2 3 (1.3%)",
  
  # INF - EC*1/EC clusters (7)
  "EC*1 (10.2%)", "EC*1 2 (10.1%)", "EC*1 3 (6.3%)", "EC*1 4 (4.3%)",
  "EC*1 5 (3.1%)", "EC 2 (2.9%)", "EC 3 (1.3%)",
  
  # AMP - EC*1/EC clusters (4)
  "EC*1 (6.4%)", "EC 2 (3.6%)", "EC*1 2 (3.1%)", "EC*1 3 (2.9%)",
  
  # IST - EC*1/EC clusters (5)
  "EC*1 (9.2%)", "EC*1 2 (3.4%)", "EC*1 3 (3.2%)", "EC 2 (0.6%)", "EC 3 (0.6%)",
  
  # INF - ET clusters (4)
  "ET (7.8%)", "ET 2 (7.2%)", "ET 3 (3.6%)", "ET 4 (1.7%)",
  
  # AMP - ET clusters (5 - includes ET/EC1 which is now just ET)
  "ET (13.1%)", "ET 2 (3.7%)", "ET 3 (3.3%)", "ET 4 (3.2%)", "ET 5 (0.1%)",
  
  # IST - ET clusters (5)
  "ET (5.5%)", "ET 2 (3.8%)", "ET 3 (2.7%)", "ET 4 (0.4%)", "ET 5 (0.3%)"
)


observed_cluster_labels <- unique(as.character(Idents(EPI.merged)))
missing_from_order <- setdiff(observed_cluster_labels, custom_cluster_order)
if (length(missing_from_order) > 0) {
  stop(
    "Historical epithelial BubblePlot order is missing labels: ",
    paste(missing_from_order, collapse = ", ")
  )
}

Idents(EPI.merged) <- factor(Idents(EPI.merged), levels = custom_cluster_order)

p <- DotPlot(
  EPI.merged,
  features = unique(gene_categories$gene),
  dot.scale = 4
) +
  RotatedAxis() +
  ggtitle("") +
  theme(
    axis.text.x = element_text(size = 8, angle = 90, vjust = 0.5),
    axis.text.y = element_text(size = 8, hjust = 0.5),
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
  left_join(id_to_tissue, by = c("id" = "seurat_clusters"))

p <- p +
  facet_grid(
    tissue ~ category,
    scales = "free",
    space = "free",
    switch = "y",
    drop = TRUE
  ) +
  theme(
    strip.text.x = element_text(angle = 0, hjust = 0.5, size = 9, face = "bold"),
    strip.text.y = element_text(angle = 0, hjust = 0.5, size = 9, face = "bold"),
    strip.background = element_blank(),
    strip.placement = "outside"
  )

ggsave(
  file.path(results_dir, "BubblePlot_epithelialcells_postLabeling.png"),
  p,
  width = 30,
  height = 20,
  units = "cm",
  dpi = 300
)

Idents(EPI.merged) <- original_idents

# -----------------------------------------------------------------------------
# 6. Cluster reference tables with historical colors
# -----------------------------------------------------------------------------

make_reference <- function(object, historical_colors) {
  data.frame(
    cluster_number = as.character(object$seurat_clusters),
    cluster_name_base = as.character(object$cluster_sequential_base),
    cluster_name_with_percent = as.character(object$cluster_sequential),
    stringsAsFactors = FALSE
  ) %>%
    distinct() %>%
    mutate(cluster_color = unname(historical_colors[cluster_number]))
}

reference_INF <- make_reference(EPI.INF, custom_colors_subclusters_INF)
reference_AMP <- make_reference(EPI.AMP, custom_colors_subclusters_AMP)
reference_IST <- make_reference(EPI.IST, custom_colors_subclusters_IST)

write_xlsx(
  list(
    INF_reference = reference_INF,
    AMP_reference = reference_AMP,
    IST_reference = reference_IST
  ),
  file.path(results_dir, "cluster_reference_tables.xlsx")
)

# -----------------------------------------------------------------------------
# 7. Save final annotated epithelial objects
# -----------------------------------------------------------------------------

saveRDS(EPI.INF, file.path(annotated_dir, "EPI_INF_annotated.rds"))
saveRDS(EPI.AMP, file.path(annotated_dir, "EPI_AMP_annotated.rds"))
saveRDS(EPI.IST, file.path(annotated_dir, "EPI_IST_annotated.rds"))
saveRDS(EPI.merged, file.path(annotated_dir, "EPI_merged_annotated.rds"))

cat("\n04 epithelial manuscript reproduction completed.\n")
