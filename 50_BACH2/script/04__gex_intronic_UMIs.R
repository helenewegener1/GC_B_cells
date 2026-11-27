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
seu_seu_obj <- readRDS("50_BACH2/out/seu_seu_obj_L1_L3_annotation.rds")

md <- seu_seu_obj@meta.data %>%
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
library(rhdf5)
library(Matrix)

# seu_obj <- gc_seu_obj_subset_int   # your seu_object with the four v9 patients
# for now we use the full seu_object: seu_seu_obj

# exon_counts(): exon-only count matrix (genes x cells) for one sample
# Counting the exonic molecules (UMIs) per gene and cell = the counts Cell Ranger
# would produce with include-introns = false.
exon_counts <- function(f, sample_name, genes_keep) {
  bc    <- h5read(f, "barcodes")
  bidx  <- h5read(f, "barcode_idx") + 1
  gg    <- h5read(f, "gem_group")
  fidx  <- h5read(f, "feature_idx") + 1
  ut    <- h5read(f, "umi_type")
  genes <- make.unique(h5read(f, "features/name"))   # same gene names as Read10X
  
  keep  <- ut == 1                                   # exonic molecules only
  key   <- paste(sample_name, paste0(bc, "-", gg[1]), sep = "_")
  cf    <- factor(key[bidx[keep]])
  
  m <- sparseMatrix(i = fidx[keep], j = as.integer(cf), x = 1,
                    dims = c(length(genes), nlevels(cf)),
                    dimnames = list(genes, levels(cf)))
  m[intersect(genes_keep, genes), , drop = FALSE]
}

# Sample names present in the object
samples_in_seu_obj <- names(mol_files)[names(mol_files) %in% unique(sub("_[ACGT]+-\\d+$", "", seu_obj$key))]

# Apply exon_counts to every sample in the object
exon_list <- lapply(samples_in_seu_obj, function(s) {
  m <- exon_counts(mol_files[[s]], s, rownames(seu_obj))
  m[, colnames(m) %in% seu_obj$key, drop = FALSE]        # cells in the seu_object only
})

# Give all matrices the same genes in the same order (genes absent in a sample get 0)
genes <- rownames(obj)
exon_list <- lapply(exon_list, function(m) {
  missing <- setdiff(genes, rownames(m))
  rbind(m, Matrix(0, length(missing), ncol(m),
                  dimnames = list(missing, colnames(m)), sparse = TRUE))[genes, ]
})

# Combine the samples into one matrix
exon_mat <- do.call(cbind, exon_list)

# Put the cells in the same order as the object and use the object's cell names
exon_mat <- exon_mat[, obj$key]
colnames(exon_mat) <- colnames(obj)
dim(exon_mat)   # number of columns should equal ncol(obj)

# Add as a separate assay next to RNA
obj[["exon"]] <- CreateAssay5Object(counts = exon_mat)

#
# Run the same pipeline on both assays
#

# Function to run seurat workflow + integration on each assay
# since we have subsetted the UMIs
run_pipeline <- function(seu_obj, assay, prefix) {
  DefaultAssay(seu_obj) <- assay
  seu_obj[[assay]] <- split(seu_obj[[assay]], f = seu_obj$orig.ident)
  
  seu_obj <- NormalizeData(seu_obj)
  seu_obj <- FindVariableFeatures(seu_obj, nfeatures = 2500)
  hvg <- VariableFeatures(seu_obj)
  hvg <- hvg[!grepl("^IG[HKL][VDJC]|^IGH[AEGMD]|^TR[ABDG][VDJC]|^MT-|^RP[SL]\\d", hvg)]
  VariableFeatures(seu_obj) <- head(hvg, 2000)
  
  seu_obj <- ScaleData(seu_obj)
  seu_obj <- RunPCA(seu_obj, reduction.name = paste0("pca_", prefix), verbose = FALSE)
  seu_obj <- IntegrateLayers(seu_obj, method = HarmonyIntegration,
                         orig.reduction = paste0("pca_", prefix),
                         new.reduction = paste0("int_", prefix), verbose = FALSE)
  seu_obj[[assay]] <- JoinLayers(seu_obj[[assay]])
  
  seu_obj <- FindNeighbors(seu_obj, reduction = paste0("int_", prefix), dims = 1:30,
                       graph.name = paste0(prefix, c("_nn", "_snn")))
  seu_obj <- FindClusters(seu_obj, graph.name = paste0(prefix, "_snn"), resolution = 0.5,
                      cluster.name = paste0("clusters_", prefix))
  seu_obj <- RunUMAP(seu_obj, reduction = paste0("int_", prefix), dims = 1:30,
                 reduction.name = paste0("umap_", prefix))
  seu_obj
}

seu_obj <- run_pipeline(seu_obj, "RNA",  "full")   # with intronic reads (control)
seu_obj <- run_pipeline(seu_obj, "exon", "exon")   # exon only

# Compare where the BACH2 cells go

# Same cells, same colours, two UMAPs
DimPlot(seu_obj, reduction = "umap_full", group.by = "L3_GCB_annotation", label = TRUE, repel = TRUE) +
  NoLegend() + ggtitle("With intronic reads") |
  DimPlot(seu_obj, reduction = "umap_exon", group.by = "L3_GCB_annotation", label = TRUE, repel = TRUE) +
  NoLegend() + ggtitle("Exon only")

# Which clusters do the BACH2 cells fall into? (row = annotation, fraction per cluster)
bach2 <- grepl("BACH2", seu_obj$L3_GCB_annotation)
round(prop.table(table(seu_obj$L3_GCB_annotation[bach2], seu_obj$clusters_full[bach2]), 1), 2)
round(prop.table(table(seu_obj$L3_GCB_annotation[bach2], seu_obj$clusters_exon[bach2]), 1), 2)

# What else is in the exon cluster(s) the BACH2 cells end up in?
round(prop.table(table(seu_obj$clusters_exon, seu_obj$L3_GCB_annotation), 1), 2)

# Markers on exon counts only
DefaultAssay(seu_obj) <- "exon"
DotPlot(seu_obj, features = c("FCER2", "BCL2", "CCR6", "CD83", "NR4A3", "BACH2",
                          "BCL6", "AICDA", "S1PR2", "MKI67", "TTN", "LARGE1"),
        group.by = "clusters_exon") + RotatedAxis()



