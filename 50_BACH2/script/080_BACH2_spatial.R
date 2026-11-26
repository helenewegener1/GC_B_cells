library(Seurat)
library(tidyverse)
library(glue)
library(zellkonverter)
library(arrow)
library(patchwork)

source("50_BACH2/script/080_spatial_markers.R")

# ------------------------------------------------------------------------------
# Load data
# ------------------------------------------------------------------------------

# # CIIR data 
# ciir_samples_path <- "00_data/Spatial_data/"
# samples <- list.files(ciir_samples_path)
# ciir_samples_list <- lapply(
#   samples, function(sample){
#     LoadXenium(data.dir = glue("{ciir_samples_path}/{sample}"))
#   }
# ) %>% setNames(samples)

# # Fred send this 
# ciir_samplesium <- readRDS("00_data/ciir_samplesium.rds")
# sce <- readH5AD("00_data/ciir_samplesium5k_scVI_CellCharter_batch2_reannot_SCP.h5ad")

out_dir <- "50_BACH2/plot/080_BACH2_spatial/"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# # ------------------------------------------------------------------------------
# # QC
# # ------------------------------------------------------------------------------
# 
# # N genes 
# map(ciir_samples_list, base::nrow)
# 
# # N cells 
# map(ciir_samples_list, base::ncol)
# 
# VlnPlot(ciir_samples_list[[4]], features = c("nFeature_Xenium", "nCount_Xenium"), pt.size = 0)
# 
# # Standard filtering 
# ciir_samples_list <- lapply(ciir_samples_list, function(obj) subset(obj, nCount_Xenium > 20))
# 
# # No MT content filtering since we don't have those genes in the panel. 
# 
# # ------------------------------------------------------------------------------
# # Merge and run the standard single-cell workflow
# # ------------------------------------------------------------------------------
# 
# ciir_samples <- merge(ciir_samples_list[[1]], ciir_samples_list[-1], add.cell.ids = samples)
# ciir_samples <- JoinLayers(ciir_samples)
# 
# ciir_samples <- NormalizeData(ciir_samples)
# ciir_samples <- FindVariableFeatures(ciir_samples)
# ciir_samples <- ScaleData(ciir_samples)
# ciir_samples <- RunPCA(ciir_samples, features = rownames(ciir_samples))    # use all panel genes
# ElbowPlot(ciir_samples, ndims = 50)
# 
# ciir_samples <- RunUMAP(ciir_samples, dims = 1:30)
# ciir_samples <- FindNeighbors(ciir_samples, dims = 1:30)
# ciir_samples <- FindClusters(ciir_samples, resolution = 0.5)
# 
# # Add meta data
# ciir_samples$sample <- colnames(ciir_samples) %>% str_split_i("_", 2)
# 
# # Check for batch effects between samples
# DimPlot(ciir_samples, label = TRUE)
# DimPlot(ciir_samples, group.by = "sample")
# DimPlot(ciir_samples, split.by = "sample")
# 
# # Integrate
# ciir_samples_int <- ciir_samples
# ciir_samples_int[["Xenium"]] <- split(ciir_samples_int[["Xenium"]], f = ciir_samples_int[["sample"]] %>% pull())
# Layers(ciir_samples_int)
# 
# ciir_samples_int <- IntegrateLayers(
#   ciir_samples_int, 
#   method = HarmonyIntegration,
#   orig.reduction = "pca", 
#   new.reduction = "harmony",
#   assay = "Xenium", 
#   verbose = FALSE
# )
# 
# 
# ciir_samples_int <- RunUMAP(ciir_samples_int, reduction = "harmony", dims = 1:30)
# ciir_samples_int <- FindNeighbors(ciir_samples_int, reduction = "harmony", dims = 1:30)
# ciir_samples_int <- FindClusters(ciir_samples_int, resolution = 0.1)
# 
# ciir_samples_int <- JoinLayers(ciir_samples_int)    # needed before FindAllMarkers / DE
# 
# # Plot 
# DimPlot(ciir_samples_int, label = TRUE, group.by = "Xenium_snn_res.0.1") #+ NoLegend() 
# ggsave(glue("{out_dir}/DitPlot_integrated_clusters_res01.png"), width = 6, height = 5)
# DimPlot(ciir_samples_int, label = TRUE, group.by = "Xenium_snn_res.0.3") #+ NoLegend() 
# ggsave(glue("{out_dir}/DitPlot_integrated_clusters_res03.png"), width = 6, height = 5)
# DimPlot(ciir_samples_int, group.by = "sample")
# DimPlot(ciir_samples_int, split.by = "sample")
# 
# # VlnPlot(ciir_samples_int, features = "BACH2", raster=FALSE)
# 
# # ------------------------------------------------------------------------------
# # Look at markers 
# # ------------------------------------------------------------------------------
# 
# # grep("BACH2", rownames(ciir_samples_int), value = TRUE)
# 
# FeaturePlot(ciir_samples_int, "BACH2")
# # FeaturePlot(ciir_samples_int, b_markers$B_pan)
# # FeaturePlot(ciir_samples_int, b_markers$GC_B)
# # FeaturePlot(ciir_samples_int, b_markers$Plasma)
# 
# # Plot all markers 
# for (set_name in names(marker_sets)) {
#   for (cell_type in names(marker_sets[[set_name]])) {
#     
#     genes <- intersect(marker_sets[[set_name]][[cell_type]], rownames(ciir_samples))
#     if (length(genes) == 0) {
#       message("Skipping ", set_name, " / ", cell_type, ": no genes on panel")
#       next
#     }
#     
#     ncol <- min(3, length(genes))
#     nrow <- ceiling(length(genes) / ncol)
#     
#     p <- FeaturePlot(ciir_samples_int, features = genes, ncol = ncol, 
#                      reduction = "umap", raster = FALSE) +
#       plot_annotation(title = paste(set_name, cell_type, sep = " | "))
#     
#     
#     ggsave(glue("{out_dir}/FeaturePlots/FeaturePlot_{set_name}_{cell_type}.png"),
#            plot = p, width = 4 * ncol, height = 4 * nrow + 0.5, dpi = 150)
#   }
# }
# 
# # ------------------------------------------------------------------------------
# # Annotate
# # ------------------------------------------------------------------------------
# 
# ciir_samples_int@meta.data <- ciir_samples_int@meta.data %>% 
#   mutate(
#     annotation_1_HW = case_when(
#       Xenium_snn_res.0.3 %in% c(0, 4, 18, 21) ~ "B_cells", # not sure about 18
#       Xenium_snn_res.0.3 %in% c(10) ~ "PCs",
#       Xenium_snn_res.0.3 %in% c(1, 2) ~ "T_cells",
#       Xenium_snn_res.0.3 %in% c(3, 8, 16, 19) ~ "Epithelial_cells", 
#       # .default = Xenium_snn_res.0.3
#       .default = "other"
#     ),
#     annotation_2_HW = case_when(
#       Xenium_snn_res.0.3 %in% c(4) ~ "GC_B_cells", 
#       .default = annotation_1_HW
#     )
#   )
# 
# ciir_samples_int@meta.data$annotation_1_HW %>% table(useNA = "always")
# 
# DimPlot(ciir_samples_int, label = TRUE, group.by = "annotation_1_HW", cols = annotation_colors$annotation_2_HW) #+ NoLegend() 
# ggsave(glue("{out_dir}/DitPlot_integrated_clusters_annotation_1_HW.png"), width = 6, height = 5)
# DimPlot(ciir_samples_int, label = TRUE, group.by = "annotation_2_HW", cols = annotation_colors$annotation_2_HW) #+ NoLegend() 
# ggsave(glue("{out_dir}/DitPlot_integrated_clusters_annotation_2_HW.png"), width = 6, height = 5)

# saveRDS(ciir_samples_int, "50_BACH2/out/spatial_ciir_samples_int.rds")
ciir_samples_int <- readRDS("50_BACH2/out/spatial_ciir_samples_int.rds")

# ------------------------------------------------------------------------------
# The spatial part: clusters on the tissue
# ------------------------------------------------------------------------------

out_dir_spatial_1 <- glue("{out_dir}/spatial_1")
dir.create(out_dir_spatial_1, recursive = TRUE, showWarnings = FALSE)

# Rename fovs to sample names 
fov_to_sample <- sapply(Images(ciir_samples_int), function(f) {
  unique(ciir_samples_int$sample[Cells(ciir_samples_int[[f]])])
})

names(ciir_samples_int@images) <- fov_to_sample[names(ciir_samples_int@images)]
Images(ciir_samples_int)

# Annotation plot
for (fov in Images(ciir_samples_int)){
  
  # fov <- "HH35"
  ImageDimPlot(ciir_samples_int, fov = fov, size = 0.5, group.by = "annotation_2_HW", cols = annotation_colors$annotation_2_HW)
  ggsave(glue("{out_dir_spatial_1}/{fov}_annotation_2_HW.png"))
  
}

# BACH2
for (fov in Images(ciir_samples_int)){
  
  # fov <- "HH35"
  ImageFeaturePlot(ciir_samples_int, fov = fov, size = 0.5, features = "BACH2")
  ggsave(glue("{out_dir_spatial_1}/{fov}_BACH2.png"))
  
}


ImageFeaturePlot(
  ciir_samples_int, fov = fov, features = "BACH2",  #b_markers$B_pan
)

ImageFeaturePlot(
  ciir_samples_int, fov = fov, features = "BACH2" #b_markers$B_pan
)



ImageFeaturePlot(
  ciir_samples_int, fov = fov, features = t_markers$T_pan[[1]]
)

# ------------------------------------------------------------------------------
# Zoom in on GC B cells
# ------------------------------------------------------------------------------

# ciir_samples_GC <- subset(ciir_samples_int, annotation_2_HW == "GC_B_cells")
# 
# DefaultAssay(ciir_samples_GC) <- "Xenium"
# 
# # Check cell numbers per sample first
# table(ciir_samples_GC$sample)
# 
# # Make sure layers are split by sample (join first in case they were joined)
# ciir_samples_GC[["Xenium"]] <- JoinLayers(ciir_samples_GC[["Xenium"]])
# ciir_samples_GC[["Xenium"]] <- split(ciir_samples_GC[["Xenium"]], f = ciir_samples_GC$sample)
# 
# # Re-run the workflow on the subset
# ciir_samples_GC <- NormalizeData(ciir_samples_GC)
# ciir_samples_GC <- FindVariableFeatures(ciir_samples_GC, nfeatures = 1000)
# ciir_samples_GC <- ScaleData(ciir_samples_GC)
# ciir_samples_GC <- RunPCA(ciir_samples_GC, npcs = 30)
# ElbowPlot(ciir_samples_GC, ndims = 30)
# 
# # Reintegrate
# ciir_samples_GC <- IntegrateLayers(
#   ciir_samples_GC,
#   method = HarmonyIntegration,
#   orig.reduction = "pca",
#   new.reduction = "GC_harmony",
#   verbose = FALSE
# )
# 
# ciir_samples_GC <- RunUMAP(ciir_samples_GC, reduction = "GC_harmony", dims = 1:20)
# ciir_samples_GC <- FindNeighbors(ciir_samples_GC, reduction = "GC_harmony", dims = 1:20)
# ciir_samples_GC <- FindClusters(ciir_samples_GC, resolution = 0.3)
# 
# ciir_samples_GC <- JoinLayers(ciir_samples_GC)

# Plot
out_dir_GC <- glue("{out_dir}/GC_B_cells")
dir.create(out_dir_GC, recursive = TRUE, showWarnings = FALSE)

# DimPlot(ciir_samples_GC, group.by = "sample")
# DimPlot(ciir_samples_GC, label = TRUE, group.by = "Xenium_snn_res.0.3")
# ggsave(glue("{out_dir_GC}/DimPlot_GC_B_cells_res03.png"))
# 
# # Plot GC markers 
# set_name <- "b_markers"
# # names(marker_sets[[set_name]])
# gc_b_cell_markers <- c("GC_B", "GC_darkzone", "GC_lightzone", "BACH2", "B_naive", "B_memory", "Plasma")
# for (cell_type in gc_b_cell_markers) {
#   
#   genes <- intersect(marker_sets[[set_name]][[cell_type]], rownames(ciir_samples))
#   if (length(genes) == 0) {
#     message("Skipping ", set_name, " / ", cell_type, ": no genes on panel")
#     next
#   }
#   
#   ncol <- min(3, length(genes))
#   nrow <- ceiling(length(genes) / ncol)
#   
#   p <- FeaturePlot(ciir_samples_GC, features = genes, ncol = ncol, 
#                    reduction = "umap", raster = FALSE) +
#     plot_annotation(title = paste(set_name, cell_type, sep = " | "))
#   
#   
#   ggsave(glue("{out_dir_GC}/FeaturePlots/FeaturePlot_{set_name}_{cell_type}.png"),
#          plot = p, width = 4 * ncol, height = 4 * nrow + 0.5, dpi = 150)
# }
# 
# # Annotate
# ciir_samples_GC@meta.data <- ciir_samples_GC@meta.data %>%
#   mutate(
#     annotation_GC_1_HW = case_when(
#       Xenium_snn_res.0.3 %in% c(0, 4) ~ "DZ",
#       Xenium_snn_res.0.3 %in% c(1) ~ "transitioning", # ??
#       Xenium_snn_res.0.3 %in% c(2, 3) ~ "LZ",
#       Xenium_snn_res.0.3 %in% c(5) ~ "Pre_PB",
#       .default = "other"
#     )
#   )
# 
# ciir_samples_GC@meta.data$annotation_GC_1_HW %>% table(useNA = "always")
# 
# DimPlot(ciir_samples_GC, label = TRUE, group.by = "annotation_GC_1_HW", cols = annotation_colors$annotation_GC_1_HW) #+ NoLegend()
# ggsave(glue("{out_dir_GC}/DitPlot_integrated_clusters_annotation_GC_1_HW.png"), width = 6, height = 5)
# 
# # Check BACH2
# VlnPlot(ciir_samples_GC, features = "BACH2", group.by = "Xenium_snn_res.0.3")
# ggsave(glue("{out_dir_GC}/VlnPlot_BACH2.png"))
# FeaturePlot(ciir_samples_GC, features = "BACH2", split.by = "sample")
# 
# 
# # Transfer lables to ciir_samples_int
# # Named vector: cell name -> GC label
# gc_labels <- setNames(ciir_samples_GC$annotation_GC_1_HW, Cells(ciir_samples_GC))
# 
# ciir_samples_int@meta.data <- ciir_samples_int@meta.data %>%
#   mutate(
#     annotation_3_HW = coalesce(
#       gc_labels[rownames(.)],              # GC label if the cell is in the subset
#       as.character(annotation_2_HW)        # otherwise keep the existing label
#     )
#   )
# 
# ciir_samples_int@meta.data$annotation_3_HW %>% table(useNA = "always")
# DimPlot(ciir_samples_int, group.by = "annotation_3_HW", cols = annotation_colors$annotation_3_HW)
# 
# saveRDS(ciir_samples_int, "50_BACH2/out/spatial_ciir_samples_GC.rds")
ciir_samples_GC <- readRDS("50_BACH2/out/spatial_ciir_samples_GC.rds")


# ------------------------------------------------------------------------------
# Spatial on GC B cells 
# ------------------------------------------------------------------------------

out_dir_spatial_2 <- glue("{out_dir}/spatial_GC_B_cells")
dir.create(out_dir_spatial_2, recursive = TRUE, showWarnings = FALSE)

# Annotation plot
for (fov in Images(ciir_samples_int)){
  
  # fov <- "HH35"
  ImageDimPlot(ciir_samples_int, fov = fov, size = 0.5, group.by = "annotation_3_HW", cols = annotation_colors$annotation_3_HW)
  ggsave(glue("{out_dir_spatial_2}/{fov}_annotation_3_HW.png"), dpi = 1000)
  
}

# ------------------------------------------------------------------------------
# Zoom in on a GC 
# ------------------------------------------------------------------------------

# library(future)
# plan("sequential")
options(future.globals.maxSize = 8 * 1024^3) # To handle larger slices 

# fov <- "HH75"
# fov <- "HH56"
fov <- "HH35"
# extra <- "_1"
extra <- "_2"

# Find the coordinates of the region
ImageDimPlot(ciir_samples_int, fov = fov, group.by = "annotation_2_HW",
             cols = annotation_colors$annotation_2_HW, 
             axes = TRUE, size = 0.5, dark.background = FALSE)

# Crop
zoom <- Crop(ciir_samples_int[[fov]],
             # x = c(1900, 3000), y = c(1000, 2000), # HH75 - 1
             # x = c(800, 1100), y = c(800, 1100), # HH56 - 1
             # x = c(1500, 2300), y = c(800, 1500), # HH35 - 1
             x = c(4400, 5000), y = c(6300, 7000), # HH75 - 2
             coords = "plot")
fov_zoom <- glue("{fov}_zoom{extra}")
ciir_samples_int[[fov_zoom]] <- zoom

out_dir_zoom_markers <- glue("{out_dir_spatial_2}/zoom/{fov_zoom}")
dir.create(out_dir_zoom_markers, recursive = TRUE, showWarnings = FALSE)

# Plot fov_zoom - annotation 
# ImageDimPlot(ciir_samples_int, fov = fov_zoom, group.by = "annotation_3_HW",
#              cols = annotation_colors$annotation_3_HW, size = 1.5, 
#              dark.background = FALSE) + plot_annotation(title = fov_zoom)
# ggsave(glue("{out_dir_zoom_markers}/{fov_zoom}_annotation_3_HW.png"), dpi = 1000, width = 10, height = 7)

ImageDimPlot(ciir_samples_int, fov = fov_zoom, group.by = "annotation_2_HW",
             cols = annotation_colors$annotation_3_HW, size = 1.5, 
             dark.background = FALSE) + plot_annotation(title = fov_zoom)
ggsave(glue("{out_dir_zoom_markers}/{fov_zoom}_annotation_2_HW.png"), dpi = 1000, width = 10, height = 7)

# # Plot fov_zoom - markers
# features <- c("BACH2", "AICDA", "MKI67")
# ImageFeaturePlot(ciir_samples_int, fov = fov_zoom, features = features,
#              size = 1.5, dark.background = FALSE) + plot_annotation(title = fov_zoom)
# # ggsave(glue("{out_dir_spatial_2}/zoom/{fov_zoom}_BACH2.png"), dpi = 1000, width = 15, height = 5)
# ggsave(glue("{out_dir_spatial_2}/zoom/{fov_zoom}_markers.png"), dpi = 1000, width = 15, height = 5)

# Cell types to highlight (adjust to your labels)
marker_sets <- list(
  b_markers       = b_markers,
  t_markers       = t_markers,
  dc_markers      = dc_markers
  # myeloid_markers = myeloid_markers,
  # innate_lymphoid = innate_lymphoid,
  # structural      = structural
)

for (set_name in names(marker_sets)) {
  for (cell_type in names(marker_sets[[set_name]])) {
    
    # set_name <- "b_markers"
    # cell_type <- "GC_darkzone"
    
    genes <- intersect(marker_sets[[set_name]][[cell_type]], rownames(ciir_samples_int))
    if (length(genes) == 0) {
      message("Skipping ", set_name, " / ", cell_type, ": no genes on panel")
      next
    }
    
    n_col <- min(3, length(genes))
    n_row <- ceiling(length(genes) / n_col)
    
    p <- ImageFeaturePlot(ciir_samples_int, fov = fov_zoom, features = genes,
                          size = 1, dark.background = TRUE) &
      scale_fill_viridis_c() &
      scale_colour_viridis_c()
    
    p <- p + plot_layout(ncol = n_col) +
      plot_annotation(title = paste(fov_zoom, set_name, cell_type, sep = " | "))
    
    # p
    
    ggsave(file.path(out_dir_zoom_markers,
                     paste0(fov_zoom, "_", set_name, "_", cell_type, ".png")),
           plot = p, width = 5 * n_col, height = 4.5 * n_row + 0.5, dpi = 300)
  }
}

# # Plotting Centroids VS segments / nucleus
# # Look into this
# DefaultBoundary(ciir_samples_int[[fov_zoom]]) <- "segmentation"
# 
# ImageDimPlot(ciir_samples_int, fov = fov_zoom, group.by = "annotation_3_HW",
#              cols = annotation_colors$annotation_3_HW,
#              border.color = "white", border.size = 0.1,
#              dark.background = FALSE)
# 
# 
# Boundaries(ciir_samples_list[["Xen_HH35_PP"]][["fov"]])   # straight after loading
# Boundaries(ciir_samples_int[["HH35"]])                     # after merging/integration
# list.files("00_data/Spatial_data/Xen_HH35_PP", pattern = "boundaries")
