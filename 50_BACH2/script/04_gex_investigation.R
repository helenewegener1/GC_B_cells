library(tidyverse)
library(Seurat)
library(glue)
library(qs2)
library(GeneNMF)
library(RColorBrewer)
library(msigdbr)
library(fgsea)
library(patchwork)
source("10_broad_annotation/script/color_palette.R")

# ------------------------------------------------------------------------------
# Load data
# ------------------------------------------------------------------------------

gc_obj <- qs_read("00_data/GCB_cells_comb_wo_119pop_Oct_2026_annotated.qs2")

# Create outdit
outdir <- glue("50_BACH2/plot/04_gex")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# Plot - PCA
# ------------------------------------------------------------------------------

# Create outdit
outdir_pca <- glue("50_BACH2/plot/04_gex/PCA")
dir.create(outdir_pca, recursive = TRUE, showWarnings = FALSE)

gc_obj <- RunPCA(gc_obj, reduction.name = "integrated_pca")
Reductions(gc_obj)

DimPlot(gc_obj, group.by = "L3_GCB_annotation", cols = L3_GC_pretty_colors)
ggsave(glue("{outdir_pca}/UMAP.png"))
DimPlot(gc_obj, group.by = "L3_GCB_annotation", cols = L3_GC_pretty_colors, reduction = "integrated_pca", dims = c(1, 2))
ggsave(glue("{outdir_pca}/PCA_1_2.png"))
DimPlot(gc_obj, group.by = "L3_GCB_annotation", cols = L3_GC_pretty_colors, reduction = "integrated_pca", dims = c(1, 3))
ggsave(glue("{outdir_pca}/PCA_1_3.png"))
DimPlot(gc_obj, group.by = "L3_GCB_annotation", cols = L3_GC_pretty_colors, reduction = "integrated_pca", dims = c(2, 3))
ggsave(glue("{outdir_pca}/PCA_2_3.png"))

# Variance explained by top 10 PCs
pca <- gc_obj[["integrated_pca"]]

# Variance explained by top 10 PCs
# Stdev() only covers the computed PCs, so divide by the total variance of the
# scaled input features to get the true fraction of variance explained
feats     <- rownames(Loadings(pca))
scaled    <- GetAssayData(gc_obj, assay = DefaultAssay(pca), layer = "scale.data")[feats, ]
total_var <- sum(apply(scaled, 1, var))

var_df <- data.frame(
  PC            = factor(paste0("PC", 1:10), levels = paste0("PC", 1:10)),
  var_explained = Stdev(pca)[1:10]^2 / total_var * 100
)
var_df$cumulative <- cumsum(var_df$var_explained)
var_df

ggplot(var_df, aes(PC, var_explained)) +
  geom_col(fill = "grey40") +
  geom_text(aes(label = sprintf("%.1f%%", var_explained)), vjust = -0.3, size = 3) +
  labs(x = NULL, y = "Variance explained (%)") +
  theme_classic() + 
  labs(
    title = "PCA loading for GC B cell populations"
  )
ggsave(glue("{outdir_pca}/PCA_variance_explained.png"))

# Loading for top 50 positive and negative genes
top_loadings <- function(pca, pc, n = 50) {
  l <- Loadings(pca)[, pc]
  pos <- head(sort(l, decreasing = TRUE), n)
  neg <- head(sort(l, decreasing = FALSE), n)
  rbind(
    data.frame(PC = paste0("PC", pc), direction = "positive", rank = seq_len(n),
               gene = names(pos), loading = unname(pos)),
    data.frame(PC = paste0("PC", pc), direction = "negative", rank = seq_len(n),
               gene = names(neg), loading = unname(neg))
  )
}

loadings_df <- do.call(rbind, lapply(1:10, function(i) top_loadings(pca, i)))
head(loadings_df)

# Wide table: one column per PC and direction, easy to scan or export
loadings_wide <- tidyr::pivot_wider(
  loadings_df[, c("PC", "direction", "rank", "gene")],
  names_from = c(PC, direction), values_from = gene
)
# write.csv(loadings_wide, "integrated_pca_top50_loadings.csv", row.names = FALSE)

# Plots: with balanced = TRUE, nfeatures is split evenly, so 100 gives 50 + 50
VizDimLoadings(gc_obj, reduction = "integrated_pca", dims = 1:2,
               nfeatures = 100, balanced = TRUE, ncol = 3)
ggsave(glue("{outdir_pca}/PCA_loadings.png"), width = 7, height = 14)

DimHeatmap(gc_obj, reduction = "integrated_pca", dims = 1:3,
           nfeatures = 100, cells = 500, balanced = TRUE)

# Genes for PC1 positive and PC2 negative (for Claude)
pc1_pos <- subset(loadings_df, PC == "PC1" & direction == "positive")$gene
pc2_neg <- subset(loadings_df, PC == "PC2" & direction == "negative")$gene

cat("PC1+:", pc1_pos, "\n\n")
cat("PC2-:", pc2_neg, "\n\n")

# Check long genes
long_genes <- c("TTN", "LARGE1", "PDE4D", "MAML3", "AUTS2", "ANK3", "KCNQ5", "ZNF804A",
                "SOX5", "PDGFD", "WWOX", "LPP", "TRIO", "THRB", "NEDD4L", "MSI2", "EXT1")
gc_obj <- AddModuleScore(gc_obj, features = list(long_genes), name = "long_gene_score")

emb <- Embeddings(gc_obj, "integrated_pca")
qc  <- FetchData(gc_obj, vars = c("nCount_RNA", "nFeature_RNA", "percent.mt", "long_gene_score1"))
round(cor(emb[, 1:2], qc, method = "spearman"), 2)

# Is the population driven by one sample or library?
table(gc_obj$pc_pop, gc_obj$orig.ident)

# QC and markers in the population vs the rest
VlnPlot(gc_obj, features = c("long_gene_score1", "nCount_RNA", "nFeature_RNA", "percent.mt"),
        group.by = "L3_GCB_annotation", pt.size = 0, ncol = 2, cols = L3_GC_pretty_colors)
ggsave(glue("{outdir_pca}/VlnPlot_long_genes.png"), width = 9, height = 7)

VlnPlot(gc_obj, features = c("FCER2", "BCL2", "CCR6", "CD83", "NR4A3",
                             "BCL6", "AICDA", "S1PR2", "MKI67", "PRDM1"),
        group.by = "L3_GCB_annotation", pt.size = 0)

# PCA loading - long genes highlighted 
library(ggtext)

L <- Loadings(gc_obj, reduction = "integrated_pca")
plot_df <- do.call(rbind, lapply(1:2, function(i) {
  l   <- L[, i]
  sel <- c(head(sort(l, decreasing = TRUE), 50), head(sort(l), 50))
  data.frame(PC = paste0("PC_", i), gene = names(sel), loading = unname(sel))
}))
plot_df$highlight <- plot_df$gene %in% long_genes

plot_df <- plot_df[order(plot_df$PC, plot_df$loading), ]
plot_df$y <- factor(paste(plot_df$PC, plot_df$gene, sep = "__"),
                    levels = paste(plot_df$PC, plot_df$gene, sep = "__"))
lab_map <- setNames(ifelse(plot_df$highlight,
                           sprintf("<span style='color:firebrick'>%s</span>", plot_df$gene),
                           plot_df$gene),
                    plot_df$y)

ggplot(plot_df, aes(loading, y, colour = highlight)) +
  geom_point(size = 1.5) +
  scale_colour_manual(values = c(`FALSE` = "blue", `TRUE` = "firebrick"), guide = "none") +
  scale_y_discrete(labels = function(x) lab_map[x]) +
  facet_wrap(~ PC, scales = "free", ncol = 2) +
  labs(x = "Loading", y = NULL) +
  theme_classic() +
  theme(axis.text.y = element_markdown(size = 8))
ggsave(glue("{outdir_pca}/PCA_loadings_long_genes.png"), width = 7.5, height = 10)

# ------------------------------------------------------------------------------
# DropletQC
# ------------------------------------------------------------------------------

# Subset to our 4 samples
gc_obj_subset <- gc_obj
gc_obj_subset <- subset(gc_obj_subset, Patient %in% c("HH117", "HH119", "HH151", "HH153"))

gc_obj_subset <- NormalizeData(gc_obj_subset)
gc_obj_subset <- FindVariableFeatures(gc_obj_subset)
gc_obj_subset <- ScaleData(gc_obj_subset)
gc_obj_subset <- RunPCA(gc_obj_subset, features = rownames(gc_obj_subset))    # use all panel genes
ElbowPlot(gc_obj_subset, ndims = 50)

gc_obj_subset <- RunUMAP(gc_obj_subset, dims = 1:30)
gc_obj_subset <- FindNeighbors(gc_obj_subset, dims = 1:30)
gc_obj_subset <- FindClusters(gc_obj_subset, resolution = 0.5)

# Check for batch effects between samples
DimPlot(gc_obj_subset, label = TRUE)
DimPlot(gc_obj_subset, group.by = "Sample_name")
DimPlot(gc_obj_subset, group.by = "L3_GCB_annotation", cols = L3_GC_pretty_colors)

# Integrate
gc_obj_subset_int <- gc_obj_subset
Layers(gc_obj_subset_int)
gc_obj_subset_int[["RNA"]] <- split(gc_obj_subset_int[["RNA"]], f = gc_obj_subset_int$Patient)
Layers(gc_obj_subset_int)

gc_obj_subset_int <- IntegrateLayers(
  gc_obj_subset_int, 
  method = HarmonyIntegration,
  orig.reduction = "pca", 
  new.reduction = "harmony_subset",
  assay = "RNA", 
  verbose = FALSE
)

Reductions(gc_obj_subset_int)
gc_obj_subset_int <- RunUMAP(gc_obj_subset_int, reduction = "harmony_subset", dims = 1:10)
gc_obj_subset_int <- FindNeighbors(gc_obj_subset_int, reduction = "harmony_subset", dims = 1:10)
gc_obj_subset_int <- FindClusters(gc_obj_subset_int, resolution = 0.1)

gc_obj_subset_int <- JoinLayers(gc_obj_subset_int)    # needed before FindAllMarkers / DE

DimPlot(gc_obj_subset_int, group.by = "L3_GCB_annotation", cols = L3_GC_pretty_colors)
DimPlot(gc_obj_subset_int, group.by = "L3_GCB_annotation", reduction = "pca", cols = L3_GC_pretty_colors)

# Create outdit
outdir_DropletQC <- glue("50_BACH2/plot/04_gex/DropletQC")
dir.create(outdir_DropletQC, recursive = TRUE, showWarnings = FALSE)

nf_df <- read.delim("05_run_cellranger/out_DropletQC/dropletqc_nuclear_fraction.tsv")

# Wrangle nf_df
nf_df <- nf_df %>% 
  mutate(
    sample = case_when(
        sample %in% c("Red", "Blue", "Green", "Yellow") ~ glue("HH151-SI-PP-nonINF-MEM-AND-GC-AND-TFH-AND-PB_{sample}"),
        .default = sample %>% str_replace_all("res_", "")
    ),
    key = paste(sample, barcode, sep = "_"),
    donor = sub("^res_(HH\\d+).*", "\\1", run),
    label = sub("^res_HH\\d+-", "", run)
  )

multiplexed <- nf_df$sample != nf_df$run
nf_df$label[multiplexed] <- paste0(nf_df$label[multiplexed], " (", nf_df$sample[multiplexed], ")")

gc_obj_subset_int$key <- paste(gc_obj_subset_int$Sample_name, sub("_\\d+", "", colnames(gc_obj_subset_int)), sep = "_") 

# s1 <- nf_df$sample %>% unique()
# s2 <- gc_obj$Sample_name %>% unique()
# table(s1 %in% s2)

table(nf_df$sample %in% gc_obj_subset_int$Sample_name)
table(nf_df$key %in% gc_obj_subset_int@meta.data$key)

# Wrangle gc_obj
nf_vec <- setNames(nf_df$nuclear_fraction, nf_df$key)
stopifnot(!anyDuplicated(nf_df$key))

gc_obj_subset_int <- AddMetaData(
  gc_obj_subset_int,
  metadata = setNames(unname(nf_vec[gc_obj_subset_int$key]), colnames(gc_obj_subset_int)),
  col.name = "nuclear_fraction"
)

table(!is.na(gc_obj_subset_int$nuclear_fraction))   # check the matching worked

p_nf <- ggplot(nf_df, aes(x = nuclear_fraction, y = sample, fill = donor)) +
  geom_violin(colour = NA, alpha = 0.35, scale = "width") +
  geom_boxplot(width = 0.25, outlier.shape = NA, colour = "grey20", linewidth = 0.3) +
  scale_fill_manual(values = patient_color_values, name = "Donor") +
  facet_grid(donor ~ ., scales = "free_y", space = "free_y") +
  coord_cartesian(xlim = c(0, 1)) +
  labs(
    x = "Nuclear fraction (DropletQC)", y = NULL, 
    title = "Nuclear fraction",
    subtitle = "Nuclear fraction: intronic reads / (intronic + exonic reads) per cell"
  ) +
  theme_classic(base_size = 9) +
  theme(
    strip.text.y      = element_text(angle = 0, face = "bold"),
    strip.background  = element_blank(),
    panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.3),
    legend.position   = "none"
  )
p_nf

ggsave(glue("{outdir_DropletQC}/dropletqc_nuclear_fraction_per_sample.png"), p_nf, width = 6.5, height = 5)

# BACH2 cells across samples 
gc_obj_subset_int@meta.data %>% 
  count(Patient, Sample_name, L3_GCB_annotation) %>% 
  filter(L3_GCB_annotation %in% c("BACH2+", "BACH2_cycling")) %>% 
  ggplot(aes(y = Sample_name, x = n, fill = L3_GCB_annotation)) + 
  geom_col() + 
  scale_fill_manual(values = L3_GC_pretty_colors) + 
  theme_classic() + 
  facet_grid(Patient ~ ., scales = "free_y", space = "free_y") +
  # coord_cartesian(xlim = c(0, 1)) + 
  theme(
    strip.text.y      = element_text(angle = 0, face = "bold"),
    strip.background  = element_blank(),
    panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.3),
    legend.position   = "none"
  )

ggsave(glue("{outdir_DropletQC}/BACH2_count_per_sample.png"), width = 6.5, height = 5)

# Check long genes
long_genes <- c("TTN", "LARGE1", "PDE4D", "MAML3", "AUTS2", "ANK3", "KCNQ5", "ZNF804A",
                "SOX5", "PDGFD", "WWOX", "LPP", "TRIO", "THRB", "NEDD4L", "MSI2", "EXT1")
gc_obj_subset_int <- AddModuleScore(gc_obj_subset_int, features = list(long_genes), name = "long_gene_score")

# 1. Is the population the high-nuclear-fraction tail?
cor(Embeddings(gc_obj_subset_int, "pca")[, 1:2], gc_obj_subset_int$nuclear_fraction,
    method = "spearman", use = "complete.obs")

VlnPlot(gc_obj_subset_int, features = c("nCount_RNA", "nFeature_RNA", "percent.mt", "nuclear_fraction", "long_gene_score1", "MALAT1"),
        group.by = "L3_GCB_annotation", pt.size = 0, cols = L3_GC_pretty_colors)
ggsave(glue("{outdir_DropletQC}/VlnPlot.png"), width = 12, height = 6.5)

# 2. Damaged cells: high nuclear fraction AND low UMI
FeatureScatter(gc_obj_subset_int, "nuclear_fraction", "nCount_RNA",
               group.by = "L3_GCB_annotation", pt.size = 0.3, cols = L3_GC_pretty_colors) +
  scale_y_log10()
ggsave(glue("{outdir_DropletQC}/FeatureScatter_nuclear_fraction_VS_nCount.png"))

# PCA
DimPlot(gc_obj_subset_int, reduction = "pca", dims = c(1, 2),
        group.by = "L3_GCB_annotation", cols = L3_GC_pretty_colors,
        pt.size = 0.2) 
ggsave(glue("{outdir_DropletQC}/PCA_subset.png"))

# 3. On the PCA
FeaturePlot(gc_obj_subset_int, "nuclear_fraction", reduction = "pca", dims = c(1, 2)) +
  scale_colour_viridis_c()

# Cells whose annotation contains "BACH2" (adjust the pattern to your label)
ann <- gc_obj_subset_int$L3_GCB_annotation
gc_obj_subset_int$bach2_group <- case_when(
  grepl("BACH2_cycling", ann, fixed = TRUE) ~ "BACH2 cycling",
  grepl("BACH2+",        ann, fixed = TRUE) ~ "BACH2+",
  .default = "Other"
)
gc_obj_subset_int$bach2_group <- factor(gc_obj_subset_int$bach2_group,
                                        levels = c("Other", "BACH2+", "BACH2 cycling"))
table(gc_obj_subset_int$bach2_group)

p_nf <- FeaturePlot(gc_obj_subset_int, "nuclear_fraction", reduction = "pca", dims = c(1, 2)) +
  scale_colour_viridis_c()

p_bach2 <- DimPlot(gc_obj_subset_int, reduction = "pca", dims = c(1, 2),
                   group.by = "bach2_group", order = c("BACH2 cycling", "BACH2+"),
                   cols = c(Other = "grey85", `BACH2+` = L3_GC_pretty_colors[["BACH2+"]], `BACH2 cycling` = L3_GC_pretty_colors[["BACH2_cycling"]]),
                   pt.size = 0.2) +
  ggtitle("BACH2 populations")

p_nf | p_bach2
ggsave(glue("{outdir_DropletQC}/FeaturePlot_PCA_nuclear_fraction_VS_nCount.png"), width = 13, height = 5.7)


# Check filter on nuclear_fraction
gc_obj_subset_int@meta.data$orig.ident %>% table()

md <- gc_obj_subset_int@meta.data %>%
  mutate(cell = rownames(.)) %>%
  group_by(Sample_name) %>%
  mutate(
    nf_thr  = median(nuclear_fraction, na.rm = TRUE) + 3 * mad(nuclear_fraction, na.rm = TRUE),
    damaged = !is.na(nuclear_fraction) & nuclear_fraction > nf_thr
  ) %>%
  ungroup()

gc_obj_subset_int$damaged <- setNames(md$damaged, md$cell)[colnames(gc_obj_subset_int)]

# How much is removed per library, and from which populations
table(gc_obj_subset_int$orig.ident, gc_obj_subset_int$damaged)
round(prop.table(table(gc_obj_subset_int$L3_GCB_annotation, gc_obj_subset_int$damaged), 1), 2)

# Check the cutoff visually
FeatureScatter(gc_obj_subset_int, "nuclear_fraction", "nCount_RNA",
               group.by = "damaged", pt.size = 0.3) + scale_y_log10()

# nCount_RNA VS percent.mt colored by nuclear_fraction
gc_obj_subset_int@meta.data %>% 
  ggplot(aes(x = nCount_RNA, y = percent.mt, colour = nuclear_fraction)) +
  geom_point(size = 0.1) +
  scale_x_log10() +
  scale_y_log10() +
  scale_colour_viridis_c() +
  facet_wrap(vars(L3_GCB_annotation)) +
  theme_bw()
ggsave(glue("{outdir_DropletQC}/nCount_VS_percentMT_nuclear_fraction.png"), width = 11, height = 7)

# CD83, NR4A3, KDM6B, CREM
genes <- c("CD83", "NR4A3", "KDM6B", "CREM")

plot_df <- gc_obj_subset_int@meta.data %>%
  bind_cols(FetchData(gc_obj_subset_int, vars = genes, layer = "data"))

for (gene in genes) {
  
  # gene <- "CD83"
  plot_df %>%
    ggplot(aes(x = nCount_RNA, y = .data[[gene]], colour = nuclear_fraction)) +
    geom_point(size = 0.1) +
    scale_x_log10() +
    scale_colour_viridis_c() +
    facet_wrap(vars(L3_GCB_annotation)) +
    labs(y = glue("{gene} expression (log-normalised)")) +
    theme_bw()
  
  ggsave(glue("{outdir_DropletQC}/nCount_VS_{gene}_nuclear_fraction.png"),
         width = 11, height = 6.5)
}

# ------------------------------------------------------------------------------
# Nuclear fraction other poopulations 
# ------------------------------------------------------------------------------

seu_obj <- readRDS("30_seurat_integration/out/seurat_integrated_10PCs_annotated.rds")
nf_df <- read.delim("05_run_cellranger/out_DropletQC/dropletqc_nuclear_fraction.tsv")

# Transfer L3_GCB_annotation from the GC subset to the full object via key
l3_vec <- setNames(as.character(gc_obj_subset_int$L3_GCB_annotation), gc_obj_subset_int$key)
stopifnot(!anyDuplicated(names(l3_vec)))

seu_obj <- AddMetaData(
  seu_obj,
  metadata = setNames(unname(l3_vec[seu_obj$key]), colnames(seu_obj)),
  col.name = "L3_GCB_annotation"
)

seu_obj$L1_L3_annotation <- coalesce(
  as.character(seu_obj$L3_GCB_annotation),
  as.character(seu_obj$L1_annotation)
)

table(seu_obj$L1_L3_annotation, useNA = "ifany")
L1_L3_colors <- c(L1_colors, L3_GC_pretty_colors)

# Create outdit
outdir_DropletQC_all <- glue("50_BACH2/plot/04_gex/DropletQC_all")
dir.create(outdir_DropletQC_all, recursive = TRUE, showWarnings = FALSE)

# Wrangle nf_df
nf_df <- nf_df %>% 
  mutate(
    sample = case_when(
      sample %in% c("Red", "Blue", "Green", "Yellow") ~ glue("HH151-SI-PP-nonINF-MEM-AND-GC-AND-TFH-AND-PB_{sample}"),
      .default = sample %>% str_replace_all("res_", "")
    ),
    key = paste(sample, barcode, sep = "_"),
    donor = sub("^res_(HH\\d+).*", "\\1", run),
    label = sub("^res_HH\\d+-", "", run)
  )

multiplexed <- nf_df$sample != nf_df$run
nf_df$label[multiplexed] <- paste0(nf_df$label[multiplexed], " (", nf_df$sample[multiplexed], ")")

seu_obj$key <- paste(seu_obj$sample, sub("_\\d+", "", colnames(seu_obj)), sep = "_") 

# s1 <- nf_df$sample %>% unique()
# s2 <- seu_obj$sample %>% unique()
# table(s1 %in% s2)

table(nf_df$sample %in% seu_obj$sample)
table(nf_df$key %in% seu_obj@meta.data$key)

# Wrangle gc_obj
nf_vec <- setNames(nf_df$nuclear_fraction, nf_df$key)
stopifnot(!anyDuplicated(nf_df$key))

seu_obj <- AddMetaData(
  seu_obj,
  metadata = setNames(unname(nf_vec[seu_obj$key]), colnames(seu_obj)),
  col.name = "nuclear_fraction"
)

table(!is.na(seu_obj$nuclear_fraction))   # check the matching worked

# Check long genes
long_genes <- c("TTN", "LARGE1", "PDE4D", "MAML3", "AUTS2", "ANK3", "KCNQ5", "ZNF804A",
                "SOX5", "PDGFD", "WWOX", "LPP", "TRIO", "THRB", "NEDD4L", "MSI2", "EXT1")
seu_obj <- AddModuleScore(seu_obj, features = list(long_genes), name = "long_gene_score")

# VlnPlot 
VlnPlot(seu_obj, features = c("nCount_RNA", "nFeature_RNA", "percent.mt", "nuclear_fraction", "long_gene_score1", "MALAT1"),
        group.by = "L1_L3_annotation", pt.size = 0, cols = L1_L3_colors)
ggsave(glue("{outdir_DropletQC_all}/VlnPlot.png"), width = 14.5, height = 6.5)

# nCount_RNA VS percent.mt colored by nuclear_fraction
seu_obj@meta.data %>% 
  ggplot(aes(x = nCount_RNA, y = percent.mt, colour = nuclear_fraction)) +
  geom_point(size = 0.1) +
  scale_x_log10() +
  scale_y_log10() +
  scale_colour_viridis_c() +
  facet_wrap(vars(L1_annotation)) +
  theme_bw()
ggsave(glue("{outdir_DropletQC_all}/nCount_VS_percentMT_nuclear_fraction.png"), width = 11, height = 6.5)

# CD83, NR4A3, KDM6B, CREM
genes <- c("CD83", "NR4A3", "KDM6B", "CREM")

plot_df <- seu_obj@meta.data %>%
  bind_cols(FetchData(seu_obj, vars = genes, layer = "data"))

for (gene in genes) {
  
  # gene <- "CD83"
  plot_df %>%
    ggplot(aes(x = nCount_RNA, y = .data[[gene]], colour = nuclear_fraction)) +
    geom_point(size = 0.1) +
    scale_x_log10() +
    scale_colour_viridis_c() +
    facet_wrap(vars(L1_annotation)) +
    labs(y = glue("{gene} expression (log-normalised)")) +
    theme_bw()
  
  ggsave(glue("{outdir_DropletQC_all}/nCount_VS_{gene}_nuclear_fraction.png"),
         width = 11, height = 6.5)
}

# High nuclear fraction = high nuclear or low exonic?

# nCount_RNA includes intronic and exonic UMIs
md <- seu_obj@meta.data %>%
  filter(!is.na(nuclear_fraction)) %>%
  mutate(
    exonic   = nCount_RNA * (1 - nuclear_fraction),
    intronic = nCount_RNA * nuclear_fraction
  )

# 1. Exonic VS intronic RNA per cell type
nf_lines <- data.frame(nf = c(0.1, 0.25, 0.5)) %>%
  mutate(intercept = log10(nf / (1 - nf)), label = paste0("NF = ", nf))

ggplot(md, aes(exonic, intronic)) +
  geom_point(data = select(md, -L1_L3_annotation), colour = "grey85", size = 0.1) + # plot all points 
  geom_point(aes(colour = L1_L3_annotation), size = 0.2, alpha = 0.4) + # plot cell type on top 
  geom_abline(data = nf_lines, aes(slope = 1, intercept = intercept),
              linetype = "dashed", linewidth = 0.3) +
  facet_wrap(vars(L1_L3_annotation)) +
  scale_x_log10() +
  scale_y_log10() +
  scale_colour_manual(values = L1_L3_colors) +
  labs(x = "Exonic UMIs (est.)", y = "Intronic UMIs (est.)",
       title = "Exonic vs intronic RNA per cell type",
       subtitle = "Grey: all cells; dashed lines: nuclear fraction 0.1, 0.25, 0.5") +
  theme_bw() +
  theme(legend.position = "none")

ggsave(glue("{outdir_DropletQC_all}/exonic_VS_intronic_RNA.png"), width = 10, height = 7.5)

# 2. Relative to other GC B cells in the same library (log2 fold change of medians)
ref <- md %>%
  filter(L1_L3_annotation %in% c("BACH2+", "BACH2_cycling")) %>%
  group_by(orig.ident) %>%
  summarise(ref_exonic = median(exonic), ref_intronic = median(intronic))

rel <- md %>%
  inner_join(ref, by = "orig.ident") %>%
  group_by(L1_L3_annotation) %>%
  summarise(
    n_cells         = n(),
    log2FC_exonic   = round(median(log2(exonic   / ref_exonic)), 2),
    log2FC_intronic = round(median(log2(intronic / ref_intronic)), 2),
    median_NF       = round(median(nuclear_fraction), 3)
  ) %>%
  arrange(log2FC_exonic)
rel

# 3. Exonic vs intronic per cell
ggplot(md, aes(exonic, intronic)) +
  geom_point(data = filter(md, !grepl("BACH2", L1_L3_annotation)), colour = "grey80", size = 0.3) +
  geom_point(data = filter(md, grepl("BACH2", L1_L3_annotation)), aes(colour = L1_L3_annotation), size = 0.5) +
  scale_x_log10() + scale_y_log10() +
  scale_colour_manual(values = c(`BACH2+` = "firebrick", `BACH2 cycling` = "#2a78d6")) +
  labs(x = "Exonic UMIs (est.)", y = "Intronic UMIs (est.)", colour = NULL) +
  theme_bw()


# # ------------------------------------------------------------------------------
# # Quick checks 
# # ------------------------------------------------------------------------------
# 
# DimPlot(gc_obj)
# 
# DimPlot(gc_obj, group.by = "BACH2_bool", cols = c("grey", L3_GC_pretty_colors[["BACH2+"]]))
# DimPlot(gc_obj, group.by = "BACH2cyc_bool", cols = c("grey", L3_GC_pretty_colors[["BACH2_cycling"]]))
# 
# DimPlot(gc_obj %>% subset(L6_GCB_annotation %in% names(L3_GC_pretty_colors)), group.by = "L6_GCB_annotation", split.by = "Patient", ncol = 7, cols = L3_GC_pretty_colors)
# ggsave(glue("{outdir}/Dimplot_L6_split.png"), width = 13, height = 5)
# 
# DimPlot(gc_obj, group.by = "L6_GCB_annotation", cols = L3_GC_pretty_colors)
# ggsave(glue("{outdir}/Dimplot_L6.png"), width = 10, height = 6)
# 
# # DotPlot(gc_obj %>% subset(L6_GCB_annotation %in% names(L3_GC_pretty_colors)), )
# 
#  # Plot features 
# # features <- c(
# #   "nFeature_RNA", "nCount_RNA", "percent.mt", "percent.ribo", 
# #   "BACH2", "PRDM1", "MKI67", "AIDA", "PAX5", "BCL6", "XBP1", "SDC1"
# # )
# 
# features <- c(
#   "nFeature_RNA", "nCount_RNA", "percent.mt", "percent.ribo", "MKI67",
#   "BACH2", "AIDA", "PAX5", "BCL6", "CDKN1A", "BCL2L11", "BBC3", "CD9", "BCL2",#, "CCR6", "CD40"
#   "HHEX", "TLE3", "ZBTB32" # pre memory markers
# )
# 
# grep("PRDM1", rownames(gc_obj), value = TRUE)
# grep("BBC3", rownames(gc_obj), value = TRUE)
# # Bach2 expression: Repressing Blimp1 and the plasma cell fate.
# # CSR Factor Expression: AID, Pax5, Bcl6. 
# # Absence of Plasma Cell Markers: Low expression of Blimp1, CD138, Xbp1.
# 
# VlnPlot(gc_obj, features = features, pt.size = 0)
# 
# # ------------------------------------------------------------------------------
# # Quick checks 
# # ------------------------------------------------------------------------------
# 
# 
# 
# # ------------------------------------------------------------------------------
# # Investigate mitochondrial content 
# # ------------------------------------------------------------------------------
# 
# # # Find MT genes
# # mt_genes <- grep("^MT-", rownames(gc_obj), value = TRUE)
# # VlnPlot(gc_obj, features = mt_genes, pt.size = 0)
# # 
# # # Long data frame: one row per cell × gene, grouped by active identities
# # mt_df <- FetchData(gc_obj, vars = mt_genes, layer = "data", assay = "RNA") %>%
# #   mutate(ident = Idents(gc_obj)) %>%
# #   pivot_longer(-ident, names_to = "gene", values_to = "expr") %>%
# #   mutate(gene = factor(gene, levels = mt_genes))
# # 
# # ggplot(mt_df, aes(x = ident, y = expr, fill = ident)) +
# #   geom_violin(scale = "width", alpha = 0.7, colour = NA) +
# #   geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA, linewidth = 0.4) +
# #   facet_wrap(~ gene, ncol = 4) +
# #   labs(x = NULL, y = NULL, title = "Mitochondrial genes") +
# #   theme_classic() +
# #   theme(
# #     plot.title       = element_text(face = "bold", size = 20, hjust = 0.5),
# #     strip.background = element_blank(),
# #     strip.text       = element_text(face = "bold", hjust = 0.5),
# #     axis.text.x      = element_text(angle = 45, hjust = 1),
# #     legend.position  = "none"
# #   )
# # ggsave(glue("{outdir}/MT_genes.png"), width = 14, height = 7.5)
# # 
# # # Add MT module score
# # mt_genes_flat <- str_flatten(mt_genes, collapse = ", ")
# # gc_obj <- AddModuleScore(gc_obj, features = list(mt_genes), name = "MT_score") # stored as gc_obj$MT_score1
# # FeaturePlot(gc_obj, features = "MT_score1")
# # VlnPlot(gc_obj, features = c(features, "MT_score1"), pt.size = 0, ncol = 5) + plot_annotation(title = glue("MT module score ({mt_genes_flat})"))
# # ggsave(glue("{outdir}/MT_module_score.png"), width = 13, height = 8)
# 
# # plot_vars <- c(features, "MT_score1")
# plot_vars <- features
# 
# annotation_levels <- c(
#   "BACH2+", "BACH2_cycling", "LZ", "LZ_transitioning", "DZ_cycling", "DZ", 
#   "Pre_MBC_cycling", "Pre_MBC", "Pre_PB"#, "Naive_B_cells", "Memory_B_cells", "PCs", "Unconventional_B_cells"
# )
# 
# vln_df <- FetchData(gc_obj, vars = plot_vars, layer = "data", assay = "RNA") %>%
#   # mutate(ident = Idents(gc_obj)) %>%
#   mutate(
#     ident = gc_obj$L3_GCB_annotation,
#     ident = factor(ident, levels = annotation_levels)
#   ) %>%
#   pivot_longer(-ident, names_to = "feature", values_to = "expr") %>%
#   mutate(feature = factor(feature, levels = plot_vars))
# 
# ggplot(vln_df, aes(x = ident, y = expr, fill = ident)) +
#   geom_violin(scale = "width", alpha = 0.7, colour = NA) +
#   geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA, linewidth = 0.4) +
#   facet_wrap(~ feature, ncol = 5, scales = "free_y") +
#   # labs(x = NULL, y = NULL) +
#   scale_fill_manual(values = L3_GC_pretty_colors) + 
#   theme_classic() +
#   theme(
#     plot.title       = element_text(face = "bold", size = 16, hjust = 0.5),
#     strip.background = element_blank(),
#     strip.text       = element_text(face = "bold"),
#     axis.text.x      = element_text(angle = 45, hjust = 1),
#     legend.position  = "none"
#   )
# ggsave(glue("{outdir}/MT_module_score_pretty.png"), width = 16, height = 7)
# 
# 
# 
# # ------------------------------------------------------------------------------
# # NMF gene programs for BACH2
# # ------------------------------------------------------------------------------
# 
# # Subset to population and reintegrate 
# # gc_obj_bach2 <- subset(gc_obj, L6_GCB_annotation %in% c("BACH2+", "BACH2_cycling"))
# # gc_obj_bach2 <- subset(gc_obj, L6_GCB_annotation %in% c("BACH2+"))
# 
# gc_obj$L6_GCB_annotation %>% table()
# 
# version <- "BACH2"
# gc_obj_bach2 <- subset(gc_obj, L6_GCB_annotation %in% c("BACH2+", "DZ", "LZ", "Pre_MBC", "PB"))
# 
# # version <- "BACH2_cycling"
# # gc_obj_bach2 <- subset(gc_obj, L6_GCB_annotation %in% c("BACH2_cycling", "DZ_cycling", "LZ_cycling", "Pre_MBC_cycling"))
# 
# gc_obj_bach2$L2_GCB_annotation %>% table()
# 
# # Split object on patient variable
# gc_obj_bach2[["RNA"]] <- split(gc_obj_bach2[["RNA"]], f = gc_obj_bach2[["Patient"]] %>% pull())
# 
# Layers(gc_obj_bach2[["RNA"]]) # Check that object is split
# DefaultAssay(gc_obj_bach2) <- "RNA"
# 
# # Seurat workflow 
# res <- 0.3
# gc_obj_bach2 <- NormalizeData(gc_obj_bach2, verbose = FALSE)
# gc_obj_bach2 <- FindVariableFeatures(gc_obj_bach2, verbose = FALSE)
# gc_obj_bach2 <- ScaleData(gc_obj_bach2, verbose = FALSE)
# gc_obj_bach2 <- RunPCA(gc_obj_bach2, verbose = FALSE)
# gc_obj_bach2 <- FindNeighbors(gc_obj_bach2, dims = 1:10, verbose = FALSE)
# gc_obj_bach2 <- FindClusters(gc_obj_bach2, resolution = res, verbose = FALSE, cluster.name = "bach2_unintegrated_clusters")
# gc_obj_bach2 <- RunUMAP(gc_obj_bach2, reduction = "pca", dims = 1:10, verbose = FALSE, reduction.name = "bach2_umap.unintegrated")
# 
# DefaultAssay(gc_obj_bach2)
# Reductions(gc_obj_bach2)
# gc_obj_bach2_integrated <- gc_obj_bach2
# 
# DefaultAssay(gc_obj_bach2_integrated) <- "RNA"
# Layers(gc_obj_bach2_integrated[["RNA"]])
# Idents(gc_obj_bach2_integrated) %>% unique()
# 
# gc_obj_bach2_integrated <- IntegrateLayers(
#   object = gc_obj_bach2_integrated, 
#   method = HarmonyIntegration,
#   orig.reduction = "pca", 
#   new.reduction = "bach2_RNA_harmony",
#   # group.by.vars = "patient",
#   assay = "RNA", 
#   verbose = FALSE
# )
# 
# gc_obj_bach2_integrated <- FindNeighbors(gc_obj_bach2_integrated, reduction = "bach2_RNA_harmony", dims = 1:30)
# gc_obj_bach2_integrated <- FindClusters(gc_obj_bach2_integrated, resolution = 0.3)
# gc_obj_bach2_integrated <- RunUMAP(gc_obj_bach2_integrated, reduction = "pca", dims = 1:10, verbose = FALSE, reduction.name = "bach2_umap.harmony")
# 
# # Plot
# DimPlot(gc_obj_bach2_integrated, reduction = "bach2_umap.harmony", group.by = "L6_GCB_annotation", split.by = "Patient", ncol = 5, cols = L3_GC_pretty_colors)
# # DimPlot(gc_obj_bach2_integrated, reduction = "bach2_umap.harmony", split.by = "Patient", ncol = 5)
# 
# # Split 
# gc_obj.list <- SplitObject(gc_obj_bach2_integrated, split.by = "Patient")
# 
# # Run NMF across a range of k
# geneNMF.programs <- multiNMF(gc_obj.list, assay="RNA", slot="data", k=2:7, nfeatures = 1000)
# 
# # Combine gene programs identified over multiple samples and numbers of k into 
# # metaprograms (MPs) / consensus programs that are robustly identified across NMF runs.
# nMP <- 6
# 
# geneNMF.metaprograms <- getMetaPrograms(
#   geneNMF.programs,
#   nMP=nMP,
#   weight.explained = 0.7,
#   max.genes=100
# )
# 
# # Heatmap
# anno_colors <- brewer.pal(n=nMP, name="Paired")
# names(anno_colors) <- names(geneNMF.metaprograms$metaprograms.genes)
# 
# ph <- plotMetaPrograms(geneNMF.metaprograms, annotation_colors = anno_colors)
# ph
# ggsave(glue("{outdir}/{version}_heatmap.png"), ph, width = 8, height = 8)
# 
# # Signature scores for gene programs
# mp.genes <- geneNMF.metaprograms$metaprograms.genes
# gc_obj_bach2_integrated <- UCell::AddModuleScore_UCell(gc_obj_bach2_integrated, features = mp.genes, assay="RNA", ncores=4, name = "")
# 
# VlnPlot(gc_obj_bach2_integrated, features=names(mp.genes),
#         pt.size = 0, ncol=5, group.by = "L6_GCB_annotation")
# 
# 
# for (category in c("H", "C5")){
#   
#   # category <- "C5"
#   
#   # Intepretation of gene programs by overrepresentation analysis
#   top_p <- lapply(geneNMF.metaprograms$metaprograms.genes, function(program) {
#     runGSEA(program, universe=rownames(gc_obj_bach2_integrated), category = category)
#   })
#   
#   top_p
#   
#   top_p_to_MP <- lapply(names(top_p), function(MP){
#     
#     # MP <- "MP2"
#     
#     top_p[[MP]] %>% 
#       select(pathway) %>% 
#       head(5) %>% 
#       pull() %>% 
#       paste0(collapse = "\n")
#     
#   }) %>% 
#     setNames(names(top_p))
#   
#   df_top_p_to_MP <- data.frame(
#     MP = names(top_p_to_MP), 
#     pathway = top_p_to_MP %>% unlist()
#   ) %>% 
#     mutate(
#       MP_top_p = glue("{MP}\n{pathway}")
#     )
#   
#   # Boxplot of population and MPs
#   df_plot <- gc_obj_bach2_integrated@meta.data %>% select(names(mp.genes), L6_GCB_annotation) %>% 
#     pivot_longer(cols = starts_with("MP"), names_to = "MP") %>% 
#     left_join(df_top_p_to_MP, by = "MP") 
#   
#   # Boxplot of population and MPs
#   df_plot %>% 
#     ggplot(aes(x = L6_GCB_annotation, y = value)) + 
#     geom_boxplot() + 
#     theme_bw() + 
#     facet_wrap(vars(MP_top_p)) +
#     labs(
#       title = glue("ORA category: {category}"),
#       y = "MP module score"
#       # subtitle = "Only focus on MP1"
#       # x = "Module"
#     ) 
#   
#   # ggsave(glue("{outdir}/BACH2_BACH2_cycling_MP{nMP}_ORA_{category}.png"), width = 13, height = 6)
#   ggsave(glue("{outdir}/{version}_MP{nMP}_ORA_{category}.png"), width = 13, height = 6)
#   
# }
# 
