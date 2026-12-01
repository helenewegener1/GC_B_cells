library(rhdf5)
library(tidyverse)
library(Seurat)
library(glue)
library(patchwork)
source("10_broad_annotation/script/color_palette.R")

# ------------------------------------------------------------------------------
# sample_molecule_info.hd file
# ------------------------------------------------------------------------------

WD <- "/home/projects/dtu_00062/people/helweg/projects/GC_B_cells/"

base <- glue("{WD}/05_run_cellranger/out_v9/")
samples <- list.files(base) %>% str_remove("^res_")

mol_files <- unlist(lapply(samples, function(sample) {
  OUTS_DIR <- glue("{base}/res_{sample}/outs/per_sample_outs")
  dirs     <- list.dirs(OUTS_DIR, recursive = FALSE, full.names = FALSE)

  # Same naming as in the Seurat loading script: sample, or sample_<OCM> when multiplexed
  list_names <- if (length(dirs) == 1 && dirs == glue("res_{sample}")) sample else glue("{sample}_{dirs}")

  setNames(glue("{OUTS_DIR}/{dirs}/count/sample_molecule_info.h5"), list_names)
}))

mol_files
# # all(file.exists(mol_files))
# 
# # Exonic (umi_type 1) and intronic (umi_type 0) molecules per cell barcode
# umi_df <- bind_rows(lapply(mol_files, function(f) {
#   
#   # f <- "05_run_cellranger/out_v9//res_HH153-SI-PP-nonINF-MEM-AND-GC-AND-TFH-AND-PB-Pool2/outs/per_sample_outs/res_HH153-SI-PP-nonINF-MEM-AND-GC-AND-TFH-AND-PB-Pool2/count/sample_molecule_info.h5" 
#   
#   run    <- basename(dirname(dirname(dirname(dirname(dirname(f))))))   # res_...
#   sample <- basename(dirname(dirname(f)))                              # per_sample_outs/<sample>
#   
#   bc   <- h5read(f, "barcodes")
#   bidx <- h5read(f, "barcode_idx") + 1
#   ut   <- h5read(f, "umi_type")
#   gg   <- h5read(f, "gem_group")
#   if (length(unique(gg)) > 1) warning("More than one gem group in ", f)
#   
#   # Same key format as for DropletQC
#   run_clean   <- sub("^res_", "", run)
#   sample_name <- if (sample %in% c("Red", "Blue", "Green", "Yellow")) paste0(run_clean, "_", sample) else run_clean
#   
#   data.frame(
#     key      = paste(sample_name, paste0(bc, "-", gg[1]), sep = "_"),
#     exonic   = tabulate(bidx[ut == 1], nbins = length(bc)),
#     intronic = tabulate(bidx[ut == 0], nbins = length(bc))
#   ) %>%
#     filter(exonic + intronic > 0)
#   
# }))
# 
# saveRDS(umi_df, glue("{WD}/50_BACH2/out/04_umi_df.rds"))
umi_df <- readRDS("50_BACH2/out/04_umi_df.rds")

# Meta data 
seu_obj <- readRDS("50_BACH2/out/seu_obj_L1_L3_annotation.rds")

md <- seu_obj@meta.data %>%
  select(key, patient, sample, L1_annotation, L1_L3_annotation, nCount_RNA, nuclear_fraction) %>%
  left_join(umi_df, by = "key") %>%
  mutate(nf_umi = intronic / (exonic + intronic))

nrow(md)
sum(is.na(md$exonic))   # should be 0; otherwise the key formats differ

# Plot: Exonic vs intronic RNA per cell type
outdir <- "50_BACH2/plot/04_gex/sample_molecule_info_all"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

nf_lines <- data.frame(nf = c(0.1, 0.25, 0.5)) %>%
  mutate(intercept = log10(nf / (1 - nf)))

md_plot <- md %>% filter(exonic > 0, intronic > 0)

L1_L3_colors <- c(L1_colors, L3_GC_pretty_colors)

ggplot(md_plot, aes(exonic, intronic)) +
  geom_point(data = select(md_plot, -L1_L3_annotation), colour = "grey85", size = 0.1) +
  geom_point(aes(colour = L1_L3_annotation), size = 0.2, alpha = 0.4) +
  geom_abline(data = nf_lines, aes(slope = 1, intercept = intercept),
              linetype = "dashed", linewidth = 0.3) +
  facet_wrap(vars(L1_L3_annotation)) +
  scale_x_log10() +
  scale_y_log10() +
  scale_colour_manual(values = L1_L3_colors) +
  labs(x = "Exonic UMIs", y = "Intronic UMIs",
       title = "Exonic vs intronic RNA per cell type",
       subtitle = "Grey: all cells; dashed lines: nuclear fraction (UMI-based) 0.1, 0.25, 0.5") +
  theme_bw() +
  theme(legend.position = "none")

ggsave(glue("{outdir}/exonic_VS_intronic_RNA.png"), width = 10, height = 7.5)

#
# Build an exon-only count matrix for the cells in your seu_object
#
# library(rhdf5)
# library(Matrix)
# 
# # seu_obj <- gc_seu_obj_subset_int   # your seu_object with the four v9 patients
# # for now we use the full seu_object: seu_seu_obj
# 
# # exon_counts(): exon-only count matrix (genes x cells) for one sample
# # Counting the exonic molecules (UMIs) per gene and cell = the counts Cell Ranger
# # would produce with include-introns = false.
# exon_counts <- function(f, sample_name, genes_keep) {
#   bc    <- h5read(f, "barcodes")
#   bidx  <- h5read(f, "barcode_idx") + 1
#   gg    <- h5read(f, "gem_group")
#   fidx  <- h5read(f, "feature_idx") + 1
#   ut    <- h5read(f, "umi_type")
#   genes <- make.unique(h5read(f, "features/name"))   # same gene names as Read10X
#   
#   keep  <- ut == 1                                   # exonic molecules only
#   key   <- paste(sample_name, paste0(bc, "-", gg[1]), sep = "_")
#   cf    <- factor(key[bidx[keep]])
#   
#   m <- sparseMatrix(i = fidx[keep], j = as.integer(cf), x = 1,
#                     dims = c(length(genes), nlevels(cf)),
#                     dimnames = list(genes, levels(cf)))
#   m[intersect(genes_keep, genes), , drop = FALSE]
# }
# 
# # Sample names present in the object
# samples_in_seu_obj <- names(mol_files)[names(mol_files) %in% unique(sub("_[ACGT]+-\\d+$", "", seu_obj$key))]
# 
# # Apply exon_counts to every sample in the object
# exon_list <- lapply(samples_in_seu_obj, function(s) {
#   m <- exon_counts(mol_files[[s]], s, rownames(seu_obj))
#   m[, colnames(m) %in% seu_obj$key, drop = FALSE]        # cells in the seu_object only
# })
# 
# # Give all matrices the same genes in the same order (genes absent in a sample get 0)
# genes <- rownames(seu_obj)
# exon_list <- lapply(exon_list, function(m) {
#   missing <- setdiff(genes, rownames(m))
#   rbind(m, Matrix(0, length(missing), ncol(m),
#                   dimnames = list(missing, colnames(m)), sparse = TRUE))[genes, ]
# })
# 
# # Combine the samples into one matrix
# exon_mat <- do.call(cbind, exon_list)
# 
# # Put the cells in the same order as the object and use the object's cell names
# exon_mat <- exon_mat[, seu_obj$key]
# colnames(exon_mat) <- colnames(seu_obj)
# dim(exon_mat)   # number of columns should equal ncol(seu_obj)
# 
# # Add as a separate assay next to RNA
# seu_obj[["exon"]] <- CreateAssay5Object(counts = exon_mat)
# 
# #
# # Run the same pipeline on both assays
# #
# 
# # Function to run seurat workflow + integration on each assay
# # since we have subsetted the UMIs
# run_pipeline <- function(obj, assay, prefix) {
# 
#   # obj <- seu_obj
#   # assay <- "exon"
#   # prefix <- "exon"
# 
#   DefaultAssay(obj) <- assay
#   obj[[assay]] <- split(obj[[assay]], f = obj$sample)
# 
#   obj <- NormalizeData(obj)
#   obj <- FindVariableFeatures(obj, nfeatures = 2500)
#   hvg <- VariableFeatures(obj)
#   # Exclude Ig genes, TCR genes, MT and RB genes from variable features
#   hvg <- hvg[!grepl("^IG[HKL][VDJC]|^IGH[AEGMD]|^TR[ABDG][VDJC]|^MT-|^RP[SL]\\d", hvg)]
#   # hvg <- hvg[!grepl("^IG[HKL][VDJC]|^IGH[AEGMD]|^TR[ABDG][VDJC]", hvg)]
#   VariableFeatures(obj) <- head(hvg, 2000)
# 
#   obj <- ScaleData(obj)
#   obj <- RunPCA(obj, reduction.name = paste0("pca_", prefix), verbose = FALSE)
#   obj <- IntegrateLayers(obj, method = HarmonyIntegration, assay = assay,
#                          orig.reduction = paste0("pca_", prefix),
#                          new.reduction = paste0("int_", prefix), verbose = FALSE)
#   obj[[assay]] <- JoinLayers(obj[[assay]])
# 
#   obj <- FindNeighbors(obj, reduction = paste0("int_", prefix), dims = 1:30,
#                        graph.name = paste0(prefix, c("_nn", "_snn")))
#   obj <- FindClusters(obj, graph.name = paste0(prefix, "_snn"), resolution = 0.5,
#                       cluster.name = paste0("clusters_", prefix))
#   obj <- RunUMAP(obj, reduction = paste0("int_", prefix), dims = 1:30,
#                  reduction.name = paste0("umap_", prefix))
#   obj
# 
# }
# 
# # seu_obj <- obj
# 
# seu_obj <- run_pipeline(seu_obj, "RNA",  "full")   # with intronic reads (control)
# seu_obj <- run_pipeline(seu_obj, "exon", "exon")   # exon only
# 
# saveRDS(seu_obj, glue("{WD}/50_BACH2/out/seu_obj_full_exon.rds"))
seu_obj <- readRDS(glue("{WD}/50_BACH2/out/seu_obj_full_exon.rds"))

# Compare where the BACH2 cells go

# Same cells, same colours, two UMAPs
DimPlot(seu_obj, reduction = "umap_full", group.by = "L1_L3_annotation", label = TRUE, repel = TRUE, cols = L1_L3_colors) +
  NoLegend() + ggtitle("With intronic reads") |
  DimPlot(seu_obj, reduction = "umap_exon", group.by = "L1_L3_annotation", label = TRUE, repel = TRUE, cols = L1_L3_colors) +
  NoLegend() + ggtitle("Exon only")

ggsave(glue("{outdir}/DimPlot_full_exon.png"), width = 13, height = 7)

# ------------------------------------------------------------------------------
# Subset to GC B cells 
# ------------------------------------------------------------------------------

# seu_gcb_obj <- subset(seu_obj, !is.na(L3_GCB_annotation))
# seu_gcb_obj <- run_pipeline(seu_gcb_obj, "RNA",  "full")   # with intronic reads (control)
# seu_gcb_obj <- run_pipeline(seu_gcb_obj, "exon", "exon")   # exon only

# saveRDS(seu_gcb_obj, glue("{WD}/50_BACH2/out/seu_gcb_obj_full_exon.rds"))
seu_gcb_obj <- readRDS(glue("{WD}/50_BACH2/out/seu_gcb_obj_full_exon.rds"))

# Add clonal data
df_clonal <- readRDS("")

# ------------------------------------------------------------------------------
# Check correct that exonic and intronic split makes sense
# ------------------------------------------------------------------------------

full <- LayerData(seu_gcb_obj, assay = "RNA",  layer = "counts")
exon <- LayerData(seu_gcb_obj, assay = "exon", layer = "counts")

# share of exonic molecules per cell, should be < 1
summary(colSums(exon) / colSums(full))   

# Which genes lose the most? The intronic share per gene:
genes <- intersect(rownames(full), rownames(exon))
gene_df <- data.frame(
  gene          = genes,
  full          = rowSums(full[genes, ]),
  exon          = rowSums(exon[genes, ])
) |>
  dplyr::filter(full >= 100) |>
  dplyr::mutate(intronic_share = round(1 - exon / full, 2)) |>
  dplyr::arrange(dplyr::desc(intronic_share))

head(gene_df, 20)                                                       # most intronic
gene_df[gene_df$gene %in% c("FCER2", "BCL2", "CCR6", "CD83", "BACH2",
                            "TTN", "LARGE1", "PDE4D", "MALAT1"), ]

# split by GCB cell 
g <- c("FCER2", "BCL2", "CCR6", "CD83", "BACH2", "TTN", "LARGE1", "PDE4D", "MALAT1")
plot_df <- FetchData(seu_gcb_obj,
                     vars = c("L3_GCB_annotation", paste0("rna_", g), paste0("exon_", g))) |>
  pivot_longer(-L3_GCB_annotation, names_to = "feature", values_to = "expression") |>
  mutate(
    counts = ifelse(grepl("^rna_", feature), "With intronic reads", "Exon only"),
    counts = factor(counts, levels = c("With intronic reads", "Exon only")),
    gene   = factor(sub("^(rna|exon)_", "", feature), levels = g)
  )

ggplot(plot_df, aes(L3_GCB_annotation, expression, fill = L3_GCB_annotation)) +
  geom_violin(scale = "width", colour = NA, alpha = 0.8) +
  scale_fill_manual(values = L3_GC_pretty_colors) + 
  facet_grid(gene ~ counts, scales = "free_y") +
  labs(x = NULL, y = "Normalised expression") +
  theme_bw(base_size = 9) +
  theme(
    legend.position  = "none",
    axis.text.x      = element_text(angle = 45, hjust = 1),
    strip.text.y     = element_text(angle = 0),
    panel.grid       = element_blank()
  )

ggsave(glue("{outdir}/gcb_vln_full_vs_exon.png"), width = 10, height = 2 * length(g), dpi = 600)


# ------------------------------------------------------------------------------
# ------------------------------------------------------------------------------

# Same cells, same colours, two UMAPs
DimPlot(seu_gcb_obj, reduction = "umap_full", group.by = "L1_L3_annotation", label = TRUE, repel = TRUE, cols = L1_L3_colors) +
  NoLegend() + ggtitle("GC B cells: With intronic reads") |
  DimPlot(seu_gcb_obj, reduction = "umap_exon", group.by = "L1_L3_annotation", label = TRUE, repel = TRUE, cols = L1_L3_colors) +
  NoLegend() + ggtitle("GC B cells: Exon only")
ggsave(glue("{outdir}/DimPlot_gcb_full_exon.png"), width = 13, height = 7)

# Clusters
DimPlot(seu_gcb_obj, reduction = "umap_full", group.by = "clusters_full", label = TRUE, repel = TRUE) +
  NoLegend() + ggtitle("GC B cells: With intronic reads") |
  DimPlot(seu_gcb_obj, reduction = "umap_exon", group.by = "clusters_full", label = TRUE, repel = TRUE) +
  NoLegend() + ggtitle("GC B cells: Exon only")
ggsave(glue("{outdir}/DimPlot_gcb_clusters_full_exon.png"), width = 13, height = 7)

# Features 1
features <- c("FCER2", "BCL2", "CCR6", "CD83")

p_full <- FeaturePlot(seu_gcb_obj, reduction = "umap_full",
                      features = paste0("rna_", features), order = TRUE, ncol = 4)
p_exon <- FeaturePlot(seu_gcb_obj, reduction = "umap_exon",
                      features = paste0("exon_", features), order = TRUE, ncol = 4)

(p_full / p_exon) + plot_annotation(title = "Top: with intronic reads (full UMAP)   Bottom: exon only (exon UMAP)")
ggsave(glue("{outdir}/FeaturePlot_gcb1_full_exon.png"), width = 14, height = 7)

# Features 2
p_full <- FeaturePlot(seu_gcb_obj, reduction = "umap_full",
                      features = c("nCount_RNA", "nFeature_RNA", "rna_BACH2", "rna_LARGE1"), order = TRUE, ncol = 4)
p_exon <- FeaturePlot(seu_gcb_obj, reduction = "umap_exon",
                      features = c("nCount_exon", "nFeature_exon", "exon_BACH2", "exon_LARGE1"), order = TRUE, ncol = 4)

(p_full / p_exon) + plot_annotation(title = "Top: with intronic reads (full UMAP)   Bottom: exon only (exon UMAP)")
ggsave(glue("{outdir}/FeaturePlot_gcb2_full_exon.png"), width = 14, height = 7)

# Features 3
features <- c("BCL6", "AICDA", "S1PR2", "GCSAM")

p_full <- FeaturePlot(seu_gcb_obj, reduction = "umap_full",
                      features = paste0("rna_", features), order = TRUE, ncol = 4)
p_exon <- FeaturePlot(seu_gcb_obj, reduction = "umap_exon",
                      features = paste0("exon_", features), order = TRUE, ncol = 4)

(p_full / p_exon) + plot_annotation(title = "Top: with intronic reads (full UMAP)   Bottom: exon only (exon UMAP)")
ggsave(glue("{outdir}/FeaturePlot_gcb3_full_exon.png"), width = 14, height = 7)

# Isotype expression (not BCR)
DefaultAssay(seu_gcb_obj) <- "exon"
VlnPlot(seu_gcb_obj, features = c("IGHD", "IGHM", "IGHA1", "IGHA2", "IGHG1", "IGHG3"),
        group.by = "L3_GCB_annotation", pt.size = 0, ncol = 3)
ggsave(glue("{outdir}/Vln_gcb_isotyopes_full_exon.png"), width = 13, height = 7.5)

# # Which clusters do the BACH2 cells fall into? (row = annotation, fraction per cluster)
# bach2 <- grepl("BACH2", seu_obj$L3_GCB_annotation)
# round(prop.table(table(seu_obj$L3_GCB_annotation[bach2], seu_obj$clusters_full[bach2]), 1), 2)
# round(prop.table(table(seu_obj$L3_GCB_annotation[bach2], seu_obj$clusters_exon[bach2]), 1), 2)
# 
# # What else is in the exon cluster(s) the BACH2 cells end up in?
# round(prop.table(table(seu_obj$clusters_exon, seu_obj$L3_GCB_annotation), 1), 2)
# 
# # Markers on exon counts only
# DefaultAssay(seu_obj) <- "exon"
# DotPlot(seu_obj, features = c("FCER2", "BCL2", "CCR6", "CD83", "NR4A3", "BACH2",
#                           "BCL6", "AICDA", "S1PR2", "MKI67", "TTN", "LARGE1"),
#         group.by = "clusters_exon") + RotatedAxis()



