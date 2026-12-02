library(rhdf5)
library(tidyverse)
library(Seurat)
library(glue)
library(patchwork)

# ------------------------------------------------------------------------------
# sample_molecule_info.hd file
# ------------------------------------------------------------------------------

WD <- "/home/projects/dtu_00062/people/helweg/projects/GC_B_cells/"
# WD <- getwd()

source(glue("{WD}/10_broad_annotation/script/color_palette.R"))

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
# all(file.exists(mol_files))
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
umi_df <- readRDS(glue("{WD}/50_BACH2/out/04_umi_df.rds"))

# Meta data 
seu_obj <- readRDS(glue("{WD}/50_BACH2/out/seu_obj_L1_L3_annotation.rds"))
# samples <- seu_obj$sample %>% unique()

md <- seu_obj@meta.data %>%
  select(key, patient, sample, L1_annotation, L1_L3_annotation, nCount_RNA, nuclear_fraction) %>%
  left_join(umi_df, by = "key") %>%
  mutate(nf_umi = intronic / (exonic + intronic))

nrow(md)
sum(is.na(md$exonic))   # should be 0; otherwise the key formats differ

# Plot: Exonic vs intronic RNA per cell type
outdir <- glue("{WD}/50_BACH2/plot/04_gex/sample_molecule_info_all")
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

# ------------------------------------------------------------------------------
# Build an exon-only count matrix for the cells in your seu_object
# ------------------------------------------------------------------------------
library(rhdf5)
library(Matrix)

# seu_obj <- gc_seu_obj_subset_int   # your seu_object with the four v9 patients
# for now we use the full seu_object: seu_seu_obj

# ------------------------------------------------------------------------------
# build_umi_assay(): genes x cells count matrix for one molecule type, for all
# samples, with the same genes and cell order as seu_obj
#   umi_type = 1  exonic molecules
#   umi_type = 0  intronic molecules
#
# molecule_info.h5 has one row per molecule (UMI), with:
#   barcode_idx  which cell barcode it belongs to (index into "barcodes")
#   feature_idx  which gene it belongs to (index into "features/name")
#   umi_type     1 = exonic, 0 = intronic
# ------------------------------------------------------------------------------
build_umi_assay <- function(seu_obj, samples, umi_type) {
  
  genes_keep <- rownames(seu_obj)
  
  # 1. Count matrix per sample
  mat_list <- lapply(samples, function(s) {
    f <- mol_files[[s]]
    
    # Read the per-molecule information (+1: file is 0-based, R is 1-based)
    bc    <- h5read(f, "barcodes")
    bidx  <- h5read(f, "barcode_idx") + 1
    gg    <- h5read(f, "gem_group")
    fidx  <- h5read(f, "feature_idx") + 1
    ut    <- h5read(f, "umi_type")
    genes <- make.unique(h5read(f, "features/name"))   # same gene names as Read10X
    
    # Keep only molecules of the requested type
    keep <- ut == umi_type
    
    # Cell key in the same format as seu_obj$key: "<sample>_<barcode>-1"
    key <- paste(s, paste0(bc, "-", gg[1]), sep = "_")
    cf  <- factor(key[bidx[keep]])
    
    # Count molecules per gene (row) and cell (column); duplicates are summed
    m <- sparseMatrix(i = fidx[keep], j = as.integer(cf), x = 1,
                      dims = c(length(genes), nlevels(cf)),
                      dimnames = list(genes, levels(cf)))
    
    # Genes in the object, cells in the object
    m <- m[intersect(genes_keep, genes), , drop = FALSE]
    m[, colnames(m) %in% seu_obj$key, drop = FALSE]
  })
  
  # 2. Same genes in the same order for all samples (genes absent in a sample get 0)
  mat_list <- lapply(mat_list, function(m) {
    missing <- setdiff(genes_keep, rownames(m))
    rbind(m, Matrix(0, length(missing), ncol(m),
                    dimnames = list(missing, colnames(m)), sparse = TRUE))[genes_keep, ]
  })
  
  # 3. Combine the samples into one matrix
  mat <- do.call(cbind, mat_list)
  
  # 4. Cells with no molecules of this type are missing; add them as zero columns
  missing_cells <- setdiff(seu_obj$key, colnames(mat))
  if (length(missing_cells) > 0) {
    message(length(missing_cells), " cells have no molecules of umi_type ", umi_type, "; set to 0")
    mat <- cbind(mat, Matrix(0, nrow(mat), length(missing_cells),
                             dimnames = list(genes_keep, missing_cells), sparse = TRUE))
  }
  
  # 5. Same cell order and cell names as the object
  mat <- mat[, seu_obj$key]
  colnames(mat) <- colnames(seu_obj)
  mat
}

# ------------------------------------------------------------------------------
# Build the exon and intron assays
# ------------------------------------------------------------------------------

# Samples present both as molecule files and in the object
samples_in_seu_obj <- intersect(names(mol_files), unique(sub("_[ACGT]+-\\d+$", "", seu_obj$key)))
samples_in_seu_obj
setdiff(unique(sub("_[ACGT]+-\\d+$", "", seu_obj$key)), names(mol_files))   # samples in the object without a v9 molecule file

exon_mat   <- build_umi_assay(seu_obj, samples_in_seu_obj, umi_type = 1)
intron_mat <- build_umi_assay(seu_obj, samples_in_seu_obj, umi_type = 0)

dim(exon_mat)     # columns should equal ncol(seu_obj)
dim(intron_mat)

seu_obj[["exon"]]   <- CreateAssay5Object(counts = exon_mat)
seu_obj[["intron"]] <- CreateAssay5Object(counts = intron_mat)

# Check: exon + intron should equal the full counts (differences should be ~0)
summary(Matrix::colSums(exon_mat) + Matrix::colSums(intron_mat) -
          Matrix::colSums(LayerData(seu_obj, assay = "RNA", layer = "counts")))

saveRDS(seu_obj, glue("{WD}/50_BACH2/out/seu_obj_full_exon_intron_pre.rds"))

# ------------------------------------------------------------------------------
# Run the same pipeline on both assays
# ------------------------------------------------------------------------------

# Function to run seurat workflow + integration on each assay
# since we have subsetted the UMIs
run_pipeline <- function(obj, assay, prefix) {

  # obj <- seu_obj
  # assay <- "exon"
  # prefix <- "exon"

  DefaultAssay(obj) <- assay
  obj[[assay]] <- split(obj[[assay]], f = obj$sample)

  obj <- NormalizeData(obj)
  obj <- FindVariableFeatures(obj, nfeatures = 2500)
  hvg <- VariableFeatures(obj)
  # Exclude Ig genes, TCR genes, MT and RB genes from variable features
  # hvg <- hvg[!grepl("^IG[HKL][VDJC]|^IGH[AEGMD]|^TR[ABDG][VDJC]|^MT-|^RP[SL]\\d", hvg)]
  hvg <- hvg[!grepl("^IG[HKL][VDJC]|^IGH[AEGMD]|^TR[ABDG][VDJC]", hvg)]
  VariableFeatures(obj) <- head(hvg, 2000)

  obj <- ScaleData(obj)
  obj <- RunPCA(obj, reduction.name = paste0("pca_", prefix), verbose = FALSE)
  obj <- IntegrateLayers(obj, method = HarmonyIntegration, assay = assay,
                         orig.reduction = paste0("pca_", prefix),
                         new.reduction = paste0("int_", prefix), verbose = FALSE)
  obj[[assay]] <- JoinLayers(obj[[assay]])

  obj <- FindNeighbors(obj, reduction = paste0("int_", prefix), dims = 1:30,
                       graph.name = paste0(prefix, c("_nn", "_snn")))
  obj <- FindClusters(obj, graph.name = paste0(prefix, "_snn"), resolution = 0.5,
                      cluster.name = paste0("clusters_", prefix))
  obj <- RunUMAP(obj, reduction = paste0("int_", prefix), dims = 1:30,
                 reduction.name = paste0("umap_", prefix))
  obj

}

# seu_obj <- obj

seu_obj <- run_pipeline(seu_obj, "RNA",  "full")   # with intronic reads (control)
seu_obj <- run_pipeline(seu_obj, "exon", "exon")   # exon only

saveRDS(seu_obj, glue("{WD}/50_BACH2/out/seu_obj_full_exon_intron.rds"))
# # seu_obj <- readRDS(glue("{WD}/50_BACH2/out/seu_obj_full_exon.rds"))
# 
# # Compare where the BACH2 cells go
# 
# # Same cells, same colours, two UMAPs
# DimPlot(seu_obj, reduction = "umap_full", group.by = "L1_L3_annotation", label = TRUE, repel = TRUE, cols = L1_L3_colors) +
#   NoLegend() + ggtitle("With intronic reads") |
#   DimPlot(seu_obj, reduction = "umap_exon", group.by = "L1_L3_annotation", label = TRUE, repel = TRUE, cols = L1_L3_colors) +
#   NoLegend() + ggtitle("Exon only")
# 
# ggsave(glue("{outdir}/DimPlot_full_exon.png"), width = 13, height = 7)
# 
# # ------------------------------------------------------------------------------
# # Subset to GC B cells 
# # ------------------------------------------------------------------------------
# 
# # seu_gcb_obj <- subset(seu_obj, !is.na(L3_GCB_annotation))
# # seu_gcb_obj <- run_pipeline(seu_gcb_obj, "RNA",  "full")   # with intronic reads (control)
# # seu_gcb_obj <- run_pipeline(seu_gcb_obj, "exon", "exon")   # exon only
# 
# # saveRDS(seu_gcb_obj, glue("{WD}/50_BACH2/out/seu_gcb_obj_full_exon.rds"))
# seu_gcb_obj <- readRDS(glue("{WD}/50_BACH2/out/seu_gcb_obj_full_exon.rds"))
# 
# # Add clonal data
# # df_clonal <- readRDS("")
# 
# # ------------------------------------------------------------------------------
# # Check correct that exonic and intronic split makes sense
# # ------------------------------------------------------------------------------
# 
# full <- LayerData(seu_gcb_obj, assay = "RNA",  layer = "counts")
# exon <- LayerData(seu_gcb_obj, assay = "exon", layer = "counts")
# 
# # share of exonic molecules per cell, should be < 1
# summary(colSums(exon) / colSums(full))   
# 
# # Which genes lose the most? The intronic share per gene:
# genes <- intersect(rownames(full), rownames(exon))
# gene_df <- data.frame(
#   gene          = genes,
#   full          = rowSums(full[genes, ]),
#   exon          = rowSums(exon[genes, ])
# ) |>
#   dplyr::filter(full >= 100) |>
#   dplyr::mutate(intronic_share = round(1 - exon / full, 2)) |>
#   dplyr::arrange(dplyr::desc(intronic_share))
# 
# head(gene_df, 20)                                                       # most intronic
# gene_df[gene_df$gene %in% c("FCER2", "BCL2", "CCR6", "CD83", "BACH2",
#                             "TTN", "LARGE1", "PDE4D", "MALAT1"), ]
# 
# # split by GCB cell 
# g <- c("FCER2", "BCL2", "CCR6", "CD83", "BACH2", "TTN", "LARGE1", "PDE4D", "MALAT1")
# plot_df <- FetchData(seu_gcb_obj,
#                      vars = c("L3_GCB_annotation", paste0("rna_", g), paste0("exon_", g))) |>
#   pivot_longer(-L3_GCB_annotation, names_to = "feature", values_to = "expression") |>
#   mutate(
#     counts = ifelse(grepl("^rna_", feature), "With intronic reads", "Exon only"),
#     counts = factor(counts, levels = c("With intronic reads", "Exon only")),
#     gene   = factor(sub("^(rna|exon)_", "", feature), levels = g)
#   )
# 
# ggplot(plot_df, aes(L3_GCB_annotation, expression, fill = L3_GCB_annotation)) +
#   geom_violin(scale = "width", colour = NA, alpha = 0.8) +
#   scale_fill_manual(values = L3_GC_pretty_colors) + 
#   facet_grid(gene ~ counts, scales = "free_y") +
#   labs(x = NULL, y = "Normalised expression") +
#   theme_bw(base_size = 9) +
#   theme(
#     legend.position  = "none",
#     axis.text.x      = element_text(angle = 45, hjust = 1),
#     strip.text.y     = element_text(angle = 0),
#     panel.grid       = element_blank()
#   )
# 
# ggsave(glue("{outdir}/gcb_vln_full_vs_exon.png"), width = 10, height = 2 * length(g), dpi = 600)
# 
# 
# # ------------------------------------------------------------------------------
# # ------------------------------------------------------------------------------
# 
# # Same cells, same colours, two UMAPs
# DimPlot(seu_gcb_obj, reduction = "umap_full", group.by = "L1_L3_annotation", label = TRUE, repel = TRUE, cols = L1_L3_colors) +
#   NoLegend() + ggtitle("GC B cells: With intronic reads") |
#   DimPlot(seu_gcb_obj, reduction = "umap_exon", group.by = "L1_L3_annotation", label = TRUE, repel = TRUE, cols = L1_L3_colors) +
#   NoLegend() + ggtitle("GC B cells: Exon only")
# ggsave(glue("{outdir}/DimPlot_gcb_full_exon.png"), width = 13, height = 7)
# 
# # Clusters
# DimPlot(seu_gcb_obj, reduction = "umap_full", group.by = "clusters_full", label = TRUE, repel = TRUE) +
#   NoLegend() + ggtitle("GC B cells: With intronic reads") |
#   DimPlot(seu_gcb_obj, reduction = "umap_exon", group.by = "clusters_full", label = TRUE, repel = TRUE) +
#   NoLegend() + ggtitle("GC B cells: Exon only")
# ggsave(glue("{outdir}/DimPlot_gcb_clusters_full_exon.png"), width = 13, height = 7)
# 
# # Features 1
# features <- c("FCER2", "BCL2", "CCR6", "CD83")
# 
# p_full <- FeaturePlot(seu_gcb_obj, reduction = "umap_full",
#                       features = paste0("rna_", features), order = TRUE, ncol = 4)
# p_exon <- FeaturePlot(seu_gcb_obj, reduction = "umap_exon",
#                       features = paste0("exon_", features), order = TRUE, ncol = 4)
# 
# (p_full / p_exon) + plot_annotation(title = "Top: with intronic reads (full UMAP)   Bottom: exon only (exon UMAP)")
# ggsave(glue("{outdir}/FeaturePlot_gcb1_full_exon.png"), width = 14, height = 7)
# 
# # Features 2
# p_full <- FeaturePlot(seu_gcb_obj, reduction = "umap_full",
#                       features = c("nCount_RNA", "nFeature_RNA", "rna_BACH2", "rna_LARGE1"), order = TRUE, ncol = 4)
# p_exon <- FeaturePlot(seu_gcb_obj, reduction = "umap_exon",
#                       features = c("nCount_exon", "nFeature_exon", "exon_BACH2", "exon_LARGE1"), order = TRUE, ncol = 4)
# 
# (p_full / p_exon) + plot_annotation(title = "Top: with intronic reads (full UMAP)   Bottom: exon only (exon UMAP)")
# ggsave(glue("{outdir}/FeaturePlot_gcb2_full_exon.png"), width = 14, height = 7)
# 
# # Features 3
# features <- c("BCL6", "AICDA", "S1PR2", "GCSAM")
# 
# p_full <- FeaturePlot(seu_gcb_obj, reduction = "umap_full",
#                       features = paste0("rna_", features), order = TRUE, ncol = 4)
# p_exon <- FeaturePlot(seu_gcb_obj, reduction = "umap_exon",
#                       features = paste0("exon_", features), order = TRUE, ncol = 4)
# 
# (p_full / p_exon) + plot_annotation(title = "Top: with intronic reads (full UMAP)   Bottom: exon only (exon UMAP)")
# ggsave(glue("{outdir}/FeaturePlot_gcb3_full_exon.png"), width = 14, height = 7)
# 
# # Isotype expression (not BCR)
# DefaultAssay(seu_gcb_obj) <- "exon"
# VlnPlot(seu_gcb_obj, features = c("IGHD", "IGHM", "IGHA1", "IGHA2", "IGHG1", "IGHG3"),
#         group.by = "L3_GCB_annotation", pt.size = 0, ncol = 3)
# ggsave(glue("{outdir}/Vln_gcb_isotyopes_full_exon.png"), width = 13, height = 7.5)
# 
# # # Which clusters do the BACH2 cells fall into? (row = annotation, fraction per cluster)
# # bach2 <- grepl("BACH2", seu_obj$L3_GCB_annotation)
# # round(prop.table(table(seu_obj$L3_GCB_annotation[bach2], seu_obj$clusters_full[bach2]), 1), 2)
# # round(prop.table(table(seu_obj$L3_GCB_annotation[bach2], seu_obj$clusters_exon[bach2]), 1), 2)
# # 
# # # What else is in the exon cluster(s) the BACH2 cells end up in?
# # round(prop.table(table(seu_obj$clusters_exon, seu_obj$L3_GCB_annotation), 1), 2)
# # 
# # # Markers on exon counts only
# # DefaultAssay(seu_obj) <- "exon"
# # DotPlot(seu_obj, features = c("FCER2", "BCL2", "CCR6", "CD83", "NR4A3", "BACH2",
# #                           "BCL6", "AICDA", "S1PR2", "MKI67", "TTN", "LARGE1"),
# #         group.by = "clusters_exon") + RotatedAxis()
# 
# # ------------------------------------------------------------------------------
# # DEGs
# # ------------------------------------------------------------------------------
# 
# seu_gcb_obj$patient %>% unique()
# DefaultAssay(seu_gcb_obj) <- "exon"
# seu_gcb_obj <- NormalizeData(seu_gcb_obj)   # if not already done on the exon assay
# Idents(seu_gcb_obj) <- "L3_GCB_annotation"
# 
# # # DEGs: All against all 
# # deg_all <- FindAllMarkers(seu_gcb_obj, assay = "exon", only.pos = TRUE,
# #                           min.pct = 0.1, logfc.threshold = 0.25)
# # 
# # deg_all %>%
# #   group_by(cluster) %>%
# #   slice_max(avg_log2FC, n = 15) %>%
# #   print(n = Inf)
# 
# # DEGs: BACH2 against all 
# for (pop in c("BACH2+", "BACH2_cycling")){
#   
#   # pop <- "BACH2+"
#   # gc_other <- setdiff(unique(seu_gcb_obj$L3_GCB_annotation), c("BACH2+", "BACH2_cycling"))   # adjust to your labels
#   
#   if (str_detect(pop, "cycling")){
#     gc_other <- grep("cycling", unique(seu_gcb_obj$L3_GCB_annotation), value = TRUE)
#     gc_other <- setdiff(gc_other, pop)
#   } else {
#     gc_other <- grep("cycling", unique(seu_gcb_obj$L3_GCB_annotation), value = TRUE, invert = TRUE)
#     gc_other <- setdiff(gc_other, pop)
#   }
#   
#   deg_bach2 <- FindMarkers(seu_gcb_obj, assay = "exon",
#                            ident.1 = pop, ident.2 = gc_other,
#                            min.pct = 0.1, logfc.threshold = 0.25
#                            )
#   
#   head(deg_bach2[order(-deg_bach2$avg_log2FC), ], 30)   # up in BACH2+
#   head(deg_bach2[order(deg_bach2$avg_log2FC), ], 30)    # down in BACH2+
#   
#   # Top 50 up and down in BACH2+
#   top_up   <- rownames(deg_bach2)[order(-deg_bach2$avg_log2FC)][1:50]
#   top_down <- rownames(deg_bach2)[order(deg_bach2$avg_log2FC)][1:50]
#   genes_hm <- c(top_up, top_down)
#   
#   # Average exon expression per population, scaled per gene
#   avg <- AverageExpression(seu_gcb_obj, assays = "exon", features = genes_hm,
#                            group.by = "L3_GCB_annotation", layer = "data")$exon
#   avg_scaled <- t(scale(t(log1p(as.matrix(avg)))))
#   
#   row_anno <- data.frame(Direction = rep(c(glue("Up in {pop}"), glue("Down in {pop}")), each = 50),
#                          row.names = genes_hm)
#   library(pheatmap)
#   pheatmap(avg_scaled[genes_hm, ],
#            main = glue("Top DEGs in {pop} vs other GC B cells (exon-only counts)"),
#            cluster_rows = FALSE, cluster_cols = TRUE,
#            annotation_row = row_anno,
#            color = colorRampPalette(c("#2a78d6", "white", "#eb6834"))(100),
#            breaks = seq(-2, 2, length.out = 101),
#            fontsize_row = 7, angle_col = 90, 
#            filename = glue("{outdir}/heatmap_deg_{pop}_exon.png"), width = 7, height = 11)
#   
# }
# 
# # Quantify with gene lengths: test whether gene length and gene type predict the fold change across all genes
# gene_info <- gene_len %>%
#   left_join(data.frame(gene_id = genes_gr$gene_id, gene_type = genes_gr$gene_type), by = "gene_id") %>%
#   distinct(gene_name, .keep_all = TRUE)
# 
# # for (pop in c("BACH2+", "BACH2_cycling")){
# for (pop in unique(seu_gcb_obj$L3_GCB_annotation)){
# 
#   # pop <- "BACH2+"
#   # pop <- "DZ"
# 
#   if (str_detect(pop, "cycling")){
#     gc_other <- grep("cycling", unique(seu_gcb_obj$L3_GCB_annotation), value = TRUE)
#     gc_other <- setdiff(gc_other, pop)
#     other_type <- "cycling"
#   } else {
#     gc_other <- grep("cycling", unique(seu_gcb_obj$L3_GCB_annotation), value = TRUE, invert = TRUE)
#     gc_other <- setdiff(gc_other, pop)
#     other_type <- "non-cycling"
#   }
#   
#   deg_bach2 <- FindMarkers(seu_gcb_obj, assay = "exon",
#                            ident.1 = pop, ident.2 = gc_other,
#                            min.pct = 0.1, logfc.threshold = 0 # include all genes 
#   )
#   
#   deg_df <- deg_bach2 %>%
#     tibble::rownames_to_column("gene") %>%
#     left_join(gene_info, by = c("gene" = "gene_name"))
#   
#   # 1. Fold change vs gene span
#   spear_cor <- cor(log10(deg_df$span_kb), deg_df$avg_log2FC, method = "spearman", use = "complete.obs")
#   ggplot(deg_df, aes(span_kb, avg_log2FC)) +
#     geom_point(alpha = 0.3, size = 0.5) +
#     geom_smooth(method = "lm", fullrange = FALSE) +
#     scale_x_log10() +
#     labs(
#       title    = glue("Fold change versus gene length: {pop} vs other {other_type} GC B cells (exon-only counts)"),
#       subtitle = glue("Spearman (gene span vs log2FC) = {round(spear_cor, 2)}; n = {sum(!is.na(deg_df$span_kb))} genes"),
#       x = "Gene span (kb, log10)",
#       y = glue("log2FC {pop} vs other {other_type} GC")
#     ) +
#     theme_bw()
#   
#   ggsave(glue("{outdir}/gcb_FC_vs_genelength_{pop}.png"), width = 7.5, height = 5)
# 
#   
#   # 2. Fold change by gene type
#   plot_df <- deg_df %>%
#     filter(gene_type %in% c("protein_coding", "lncRNA"))
#   
#   n_df <- plot_df %>%
#     count(gene_type) %>%
#     mutate(label = paste0("n = ", n))
#   
#   ggplot(plot_df, aes(gene_type, avg_log2FC)) +
#     geom_boxplot(outlier.shape = NA) +
#     geom_text(data = n_df, aes(x = gene_type, y = Inf, label = label),
#               vjust = 1.5, size = 3.5) +
#     labs(title = glue("Fold change by gene type: {pop} vs other {other_type} GC B cells (exon-only counts)"),
#          x = NULL, y = "avg_log2FC") +
#     theme_bw()
#   
#   ggsave(glue("{outdir}/gcb_FC_vs_genetype_{pop}.png"), width = 7.5, height = 5)
#   
#   
# }
# 
# 
# 
# 
# 
# # ------------------------------------------------------------------------------
# # PCA
# # ------------------------------------------------------------------------------
# 
# Reductions(seu_gcb_obj)
# 
# # PCA plots 
# DimPlot(seu_gcb_obj, group.by = "L3_GCB_annotation", cols = L3_GC_pretty_colors, reduction = "pca_exon", dims = c(1, 2))
# ggsave(glue("{outdir}/gcb_PCA_1_2.png"))
# DimPlot(seu_gcb_obj, group.by = "L3_GCB_annotation", cols = L3_GC_pretty_colors, reduction = "pca_exon", dims = c(1, 3))
# ggsave(glue("{outdir}/gcb_PCA_1_3.png"))
# DimPlot(seu_gcb_obj, group.by = "L3_GCB_annotation", cols = L3_GC_pretty_colors, reduction = "pca_exon", dims = c(2, 3))
# ggsave(glue("{outdir}/gcb_PCA_2_3.png"))
# 
# # Variance explained by top 10 PCs
# pca <- seu_gcb_obj[["pca_exon"]]
# 
# # Variance explained by top 10 PCs
# # Stdev() only covers the computed PCs, so divide by the total variance of the
# # scaled input features to get the true fraction of variance explained
# feats     <- rownames(Loadings(pca))
# scaled    <- GetAssayData(seu_gcb_obj, assay = DefaultAssay(pca), layer = "scale.data")[feats, ]
# total_var <- sum(apply(scaled, 1, var))
# 
# var_df <- data.frame(
#   PC            = factor(paste0("PC", 1:10), levels = paste0("PC", 1:10)),
#   var_explained = Stdev(pca)[1:10]^2 / total_var * 100
# )
# var_df$cumulative <- cumsum(var_df$var_explained)
# var_df
# 
# ggplot(var_df, aes(PC, var_explained)) +
#   geom_col(fill = "grey40") +
#   geom_text(aes(label = sprintf("%.1f%%", var_explained)), vjust = -0.3, size = 3) +
#   labs(x = NULL, y = "Variance explained (%)") +
#   theme_classic() + 
#   labs(
#     title = "PCA loading for GC B cell populations"
#   )
# ggsave(glue("{outdir}/gcb_PCA_variance_explained.png"))
# 
# # Loading for top 50 positive and negative genes
# top_loadings <- function(pca, pc, n = 50) {
#   l <- Loadings(pca)[, pc]
#   pos <- head(sort(l, decreasing = TRUE), n)
#   neg <- head(sort(l, decreasing = FALSE), n)
#   rbind(
#     data.frame(PC = paste0("PC", pc), direction = "positive", rank = seq_len(n),
#                gene = names(pos), loading = unname(pos)),
#     data.frame(PC = paste0("PC", pc), direction = "negative", rank = seq_len(n),
#                gene = names(neg), loading = unname(neg))
#   )
# }
# 
# loadings_df <- do.call(rbind, lapply(1:10, function(i) top_loadings(pca, i)))
# head(loadings_df)
# 
# # Wide table: one column per PC and direction, easy to scan or export
# loadings_wide <- tidyr::pivot_wider(
#   loadings_df[, c("PC", "direction", "rank", "gene")],
#   names_from = c(PC, direction), values_from = gene
# )
# # write.csv(loadings_wide, "integrated_pca_top50_loadings.csv", row.names = FALSE)
# 
# # Plots: with balanced = TRUE, nfeatures is split evenly, so 100 gives 50 + 50
# VizDimLoadings(seu_gcb_obj, reduction = "pca_exon", dims = 1:3,
#                nfeatures = 100, balanced = TRUE, ncol = 3)
# ggsave(glue("{outdir}/gcb_PCA_loadings.png"), width = 12, height = 14)
# 
# DimHeatmap(seu_gcb_obj, reduction = "pca_exon", dims = 1:3,
#            nfeatures = 100, cells = 500, balanced = TRUE)
# 
# # Genes for PC1 positive and PC2 negative (for Claude)
# pc1_neg <- subset(loadings_df, PC == "PC1" & direction == "negative")$gene
# pc2_pos <- subset(loadings_df, PC == "PC2" & direction == "positive")$gene
# pc3_neg <- subset(loadings_df, PC == "PC3" & direction == "negative")$gene
# 
# cat("PC1-:", pc1_neg, "\n\n")
# cat("PC2+:", pc2_pos, "\n\n")
# cat("PC3-:", pc3_neg, "\n\n")
# 
# # Does quiescence programme correlate with nuclear fraction?
# quiesc <- c("KLF2", "TXNIP", "PIK3IP1", "SESN1", "TSC22D3", "FCER2", "FCRL5", "BCL2")
# damage <- c("NDUFA8", "ATP5MC2", "GAPDH", "LDHA", "ACTB", "PFN1", "EIF4A1", "NPM1")   # cytoplasmic; low = damaged
# 
# seu_gcb_obj <- AddModuleScore(seu_gcb_obj, list(quiesc, damage), assay = "exon", name = "prog")
# bach2 <- seu_gcb_obj$L3_GCB_annotation == "BACH2+"
# 
# cor(seu_gcb_obj$prog1[bach2], seu_gcb_obj$nuclear_fraction[bach2], method = "spearman", use = "complete.obs")
# cor(seu_gcb_obj$prog1[bach2], seu_gcb_obj$prog2[bach2],            method = "spearman", use = "complete.obs")
# 
# p1 <- VlnPlot(seu_gcb_obj, features = "prog1", group.by = "L3_GCB_annotation", pt.size = 0, cols = L3_GC_pretty_colors) +
#   labs(title = "Quiescence programme",
#        subtitle = "KLF2, TXNIP, PIK3IP1, SESN1, TSC22D3, FCER2, FCRL5, BCL2\nHigh = quiescent / GC-exit-like",
#        x = NULL, y = "Module score") +
#   NoLegend()
# 
# p2 <- VlnPlot(seu_gcb_obj, features = "prog2", group.by = "L3_GCB_annotation", pt.size = 0, cols = L3_GC_pretty_colors) +
#   labs(title = "Abundant cytoplasmic mRNAs",
#        subtitle = "NDUFA8, ATP5MC2, GAPDH, LDHA, ACTB, PFN1, EIF4A1, NPM1\nLow = loss of cytoplasmic RNA (damaged)",
#        x = NULL, y = "Module score") +
#   NoLegend()
# 
# p1 | p2
# ggsave(glue("{outdir}/gcb_vln_quiescence_vs_cytoplasmic.png"), width = 11, height = 5)
# 
# 
# # Test for cytoplasmic genes
# # 200 most expressed genes and ribosomal 
# top_expr <- names(sort(Matrix::rowMeans(LayerData(seu_gcb_obj, assay = "exon", layer = "data")), decreasing = TRUE))[1:200]
# rp_genes <- grep("^RP[SL]\\d", rownames(seu_gcb_obj), value = TRUE)
# 
# p1 <- VlnPlot(seu_gcb_obj, features = "indep1", group.by = "L3_GCB_annotation", pt.size = 0, cols = L3_GC_pretty_colors) +
#   labs(title = "Most highly expressed genes",
#        subtitle = "Top 200 genes by mean expression across all cells (exon-only counts)\nLow = loss of abundant cytoplasmic RNA (damaged)",
#        x = NULL, y = "Module score") +
#   NoLegend()
# 
# p2 <- VlnPlot(seu_gcb_obj, features = "indep2", group.by = "L3_GCB_annotation", pt.size = 0, cols = L3_GC_pretty_colors) +
#   labs(title = "Ribosomal protein genes",
#        subtitle = "All RPS/RPL genes (exon-only counts)\nLow = loss of abundant cytoplasmic RNA (damaged)",
#        x = NULL, y = "Module score") +
#   NoLegend()
# 
# p1 | p2
# ggsave(glue("{outdir}/gcb_vln_top_expressed_ribosomal.png"), width = 11, height = 5)
# 
# ------------------------------------------------------------------------------
# Get gene length
# ------------------------------------------------------------------------------

# library(rtracklayer)
# library(GenomicRanges)
# 
# gtf <- import("03_prep_references/out/refdata-gex-GRCh38-2024-A/genes/genes.gtf.gz")
# 
# # Genomic span per gene (incl. introns)
# genes_gr <- gtf[gtf$type == "gene"]
# gene_len <- data.frame(
#   gene_id   = genes_gr$gene_id,
#   gene_name = genes_gr$gene_name,
#   span_kb   = width(genes_gr) / 1000
# )
# 
# # Total exonic length per gene (union of all exons, overlaps counted once)
# exons      <- gtf[gtf$type == "exon"]
# exon_union <- reduce(split(exons, exons$gene_id))
# exon_len   <- data.frame(
#   gene_id = names(exon_union),
#   exon_kb = sum(width(exon_union)) / 1000
# )
# 
# gene_len <- gene_len %>%
#   left_join(exon_len, by = "gene_id") %>%
#   mutate(exon_density = round(exon_kb / span_kb, 3))
# 
# gene_len %>% filter(gene_name %in% c("BACH2", "BCL2", "FCER2", "CCR6", "CD83",
#                                      "TTN", "LARGE1", "PDE4D", "MALAT1", "KCNQ1OT1"))
# 
# # Distribution of gene length
# p <- ggplot(gene_len, aes(x = span_kb)) +
#   geom_density() +
#   scale_x_log10(
#     breaks = c(0.1, 1, 10, 100, 1000),
#     # labels = scales::label_number()
#   ) +
#   theme_bw() +
#   labs(
#     title = "Distribution of gene length",
#     x = "Gene length (kb)",
#     y = "Density"
#   )
# 
# ggsave(glue("{outdir}/gene_length.png"), p)
# 
# 
# # Highlight genes 
# library(ggrepel)
# 
# # Genes to highlight
# # genes_of_interest <- c("BACH2", "LARGE1")
# # name <- "BACH2"
# 
# # genes_of_interest <- c("IGHM", "IGHD", paste0("IGHA", c(1,2)), "IGHE", paste0("IGHG", c(1,2,3,4)))
# # name <- "IGH"
# 
# # genes_of_interest <- grep("IGHV", gene_len$gene_name, value = TRUE)
# # name <- "IGHV"
# 
# # genes_of_interest <- grep("IGHJ", gene_len$gene_name, value = TRUE)
# # name <- "IGHJ"
# 
# # # library(msigdbr)
# # hallmark_apoptosis <- msigdbr(species = "Homo sapiens", category = "H") |>
# #   dplyr::filter(gs_name == "HALLMARK_APOPTOSIS") |>
# #   dplyr::pull(gene_symbol)
# # genes_of_interest <- gene_len %>% filter(gene_name %in% hallmark_apoptosis) %>% pull(gene_name)
# # name <- "HALLMARK_APOPTOSIS"
# 
# # cell_death_markers <- unique(c(
# #   # Intrinsic (mitochondrial) apoptosis, pro-apoptotic
# #   "BAX", "BAK1", "BOK", "BCL2L11", "BBC3", "PMAIP1", "BID", "BAD",
# #   "BMF", "HRK", "CYCS", "APAF1", "CASP9", "DIABLO",
# #   # Anti-apoptotic / survival
# #   "BCL2", "BCL2L1", "MCL1", "BCL2A1", "BCL2L2",
# #   "XIAP", "BIRC2", "BIRC3", "BIRC5", "CFLAR",
# #   # Extrinsic (death receptor) apoptosis
# #   "FAS", "FASLG", "TNFRSF10A", "TNFRSF10B", "TNFSF10",
# #   "TNFRSF1A", "FADD", "TRADD", "CASP8", "CASP10",
# #   # Executioner phase
# #   "CASP3", "CASP6", "CASP7", "PARP1", "DFFA", "DFFB", "ENDOG", "AIFM1",
# #   # p53-mediated apoptosis
# #   "TP53", "MDM2", "CDKN1A", "PERP", "TP53I3", "FDXR",
# #   # Necroptosis
# #   "RIPK1", "RIPK3", "MLKL", "ZBP1", "TNF",
# #   # Pyroptosis
# #   "CASP1", "CASP4", "CASP5", "GSDMD", "GSDME", "NLRP3",
# #   "NLRC4", "AIM2", "PYCARD", "IL1B", "IL18",
# #   # Ferroptosis (regulators and readout genes)
# #   "GPX4", "SLC7A11", "AIFM2", "ACSL4", "LPCAT3", "ALOX15",
# #   "TFRC", "NCOA4", "FTH1", "FTL", "HMOX1", "PTGS2", "CHAC1",
# #   # Autophagy-associated
# #   "BECN1", "ATG5", "ATG7", "ATG12", "ULK1", "MAP1LC3B", "SQSTM1",
# #   # Parthanatos
# #   "PARP1", "AIFM1", "MIF"
# # ))
# # genes_of_interest <- gene_len %>% filter(gene_name %in% cell_death_markers) %>% pull(gene_name)
# # name <- "cell_death_markers"
# 
# # Distribution of gene length
# p2 <- p + 
#   geom_vline(
#     data = gene_len %>% filter(gene_name %in% genes_of_interest), 
#     aes(xintercept = span_kb), 
#     linetype = "dashed", 
#     colour = "firebrick"
#   ) + 
#   # geom_text_repel(
#   #   data = highlight,
#   #   aes(x = span_kb-50, y = 0, label = gene_name),
#   #   nudge_y = 0.05,
#   #   direction = "x",
#   #   angle = 90,
#   #   size = 3,
#   #   colour = "firebrick",
#   #   segment.colour = NA
#   # ) +
#   scale_x_log10(
#     breaks = c(0.1, 1, 10, 100, 1000),
#     labels = scales::label_number()
#   ) + 
#   theme_bw() + 
#   labs(
#     title = glue("Distribution of gene length: {name}"), 
#     x = "Gene length (kb)", 
#     y = "Density"
#   )
# 
# p2
# ggsave(glue("{outdir}/gene_length_{name}.png"), p2)
