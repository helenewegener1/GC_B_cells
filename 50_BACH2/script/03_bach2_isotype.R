library(glue)
library(tidyverse)
library(UpSetR)
library(grid)
library(qs2)
source("10_broad_annotation/script/color_palette.R")

# Following: https://alakazam.readthedocs.io/en/stable/vignettes/GeneUsage-Vignette/

# ------------------------------------------------------------------------------
# Load data
# ------------------------------------------------------------------------------

df_all <- readRDS("50_BACH2/out/resolve_LC_list_germlined_L1_L3.rds") 
# df_all <- readRDS("50_BACH2/out/df_all.rds")

df_all <- df_all %>% bind_rows()

# Define largest CRC clone
large_crc_clone <- df_all %>%
  filter(
    locus == "IGH", 
    patient_id == "HH119", L1_annotation == "GC_B_cells"
  ) %>% 
  count(clone_subgroup_id_90_similarity, sort = TRUE) %>% 
  head(1) %>% 
  pull(clone_subgroup_id_90_similarity)

# Create outdit
outdir <- glue("50_BACH2/plot/03_isotype")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

patients <- df_all$patient_id %>% unique()

GCB_meta <- readRDS("00_data/GCB_meta_GL_new.rds")

# ------------------------------------------------------------------------------
# Overview
# ------------------------------------------------------------------------------

df_all <- df_all %>% 
  filter(
    locus == "IGH", 
    clone_subgroup_id_90_similarity != large_crc_clone
  )

df_all_GC <- df_all %>% 
  filter(
    L1_annotation == "GC_B_cells"
  )
# table(df_all_GC$patient, df_all_GC$L3_GCB_annotation)

table(df_all_GC$c_call_grouped, df_all_GC$L1_L3_annotation)
table(df_all_GC$c_call_grouped, df_all_GC$L3_GCB_annotation)
table(df_all_GC$L3_GCB_annotation, useNA = "always")

# Plot table
df <- as.data.frame(
  table(
    c_call = df_all_GC$c_call_grouped,
    L3_annotation = df_all_GC$L3_GCB_annotation,
    Patient = df_all_GC$patient_id
  )
)

ggplot(df, aes(x = c_call, y = L3_annotation, fill = Freq)) +
  geom_tile(color = "white") +
  geom_text(aes(label = Freq), size = 5) +
  scale_fill_gradient(low = "white", high = "steelblue") +
  labs(
    x = "Isotype",
    y = "GC B cell subset",
    fill = "Cell count"
  ) +
  facet_wrap(vars(Patient)) +
  theme_bw(base_size = 14)

ggsave(glue("{outdir}/GC_subsets_isotype_heatmap.png"), width = 13, height = 7.5)


# ------------------------------------------------------------------------------
# L3 barplot
# ------------------------------------------------------------------------------

# Create outdir
outdir <- glue("50_BACH2/plot/03_slides")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

lapply(patients, function(HH){

  # HH <- "HH117"
  p <- patient_names[[HH]]

  # Prep plotting df
  df_plot <- GCB_meta %>%
    filter(
      patient_id == HH, !is.na(L3_GCB_annotation), 
      !(manual_ADT_ID %in% c("Doublet", "Negative"))
    ) %>%
    mutate(
      sample_clean_fol = case_when(
       !is.na(manual_ADT_ID) ~ paste(sample_clean, manual_ADT_ID, sep = "_"), 
       .default = (sample_clean)
      ), 
      sample_clean_fol_plot = sample_clean_fol %>% str_remove(glue("{HH}-")) %>%
        str_remove("SI-PP_") %>%
        str_remove("SI-PP-nonINF_")
    ) %>%
    filter(
      !is.na(sample_clean_fol_plot), 
    )
  
  df_plot$sample_clean_fol_plot %>% table()

  # Remove follicles that have less than 5 GC B cells
  fol_to_rm <- df_plot %>%
    count(sample_clean_fol_plot) %>%
    filter(n < 5) %>%
    pull(sample_clean_fol_plot)

  df_plot <- df_plot %>%
    filter(!(sample_clean_fol_plot %in% fol_to_rm))

  df_plot$sample_clean_fol_plot %>% table()

  # Order x-axis
  # Build site order: follicles numerically, then non-follicle sites
  all_sites <- unique(as.character(df_plot$sample_clean_fol_plot))

  fol_sites <- all_sites[str_detect(all_sites, "^Fol-")]
  fol_sites <- fol_sites[order(as.numeric(str_extract(fol_sites, "\\d+")))]

  non_fol_sites <- sort(setdiff(all_sites, fol_sites))

  site_levels <- c(fol_sites, non_fol_sites)

  # Order annotations
  annotation_levels <- c(
    "BACH2+", "BACH2_cycling", "LZ", "LZ_transitioning", "DZ_cycling", "DZ",
    "Pre_MBC_cycling", "Pre_MBC", "Pre_PB"
  )

  # N cells
  N_cells_per_site <- df_plot %>%
    count(sample_clean_fol_plot)

  # Plot
  df_plot %>%
    mutate(
      sample_clean_fol_plot = factor(sample_clean_fol_plot, levels = site_levels),
      L3_GCB_annotation = factor(L3_GCB_annotation, levels = annotation_levels)
    ) %>%
    ggplot(aes(x = sample_clean_fol_plot)) +
    geom_bar(aes(fill = L3_GCB_annotation), position = "fill") +
    geom_text(
      data = N_cells_per_site,
      aes(x = sample_clean_fol_plot, y = 1.02, label = n)
    ) +
    theme_bw() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      plot.title = element_text(face = "bold", size = 26, hjust = 0.5),
      axis.title = element_text(size = 20),
      axis.text = element_text(size = 16),
      legend.title = element_text(size = 20),
      legend.text = element_text(size = 16)
    ) +
    scale_y_continuous(labels = scales::percent) +
    scale_fill_manual(values = L3_GC_pretty_colors) +
    labs(
      title = glue("{HH} ({p}): GC B cells subsets across sites"),
      y = "Frequency",
      x = "Site",
      caption = "Number on top of bars are N GC B cells in given site."
    )

  if (HH == "HH119"){
    width <- 15.5
  } else {
    width <- 12
  }

  ggsave(glue("{outdir}/N_L3_{HH}.png"), width = width, height = 6, units = "in", dpi = 1000)


})

# ------------------------------------------------------------------------------
# N BACH2 barplot
# ------------------------------------------------------------------------------

# Prep plotting df
df_plot <- df_all_GC %>% 
  filter(
    L3_GCB_annotation %in% c("BACH2+", "BACH2_cycling")
  ) %>% 
  mutate(
    sample_clean_fol_plot = sample_clean_fol %>% str_remove("HH\\d+-") %>% str_remove("SI-PP_") %>% str_remove("SI-PP-nonINF_"), 
    patient_name = case_when(
      patient_id == "HH119" ~ glue("{patient_id} (CRC)"), 
      .default = glue("{patient_id} (CD)")
    )
  ) %>% 
  filter(
    !is.na(sample_clean_fol_plot)
  )

df_plot$patient_name %>% table()
df_plot$sample_clean_fol_plot %>% table()

# Remove follicles that have less than 5 GC B cells
fol_to_rm <- plot_df %>% 
  count(sample_clean_fol_plot) %>%
  filter(n < 0) %>% 
  pull(sample_clean_fol_plot)

plot_df <- plot_df %>% 
  filter(!(sample_clean_fol_plot %in% fol_to_rm)) 


# Order x-axis
# Build site order: follicles numerically, then non-follicle sites
all_sites <- unique(as.character(df_plot$sample_clean_fol_plot))

fol_sites <- all_sites[str_detect(all_sites, "^Fol-")]
fol_sites <- fol_sites[order(as.numeric(str_extract(fol_sites, "\\d+")))]

non_fol_sites <- sort(setdiff(all_sites, fol_sites))

site_levels <- c(fol_sites, non_fol_sites)

# Order annotations
annotation_levels <- c(
  "BACH2+", "BACH2_cycling"
)

# Plot
df_plot %>%   
  mutate(
    sample_clean_fol_plot = factor(sample_clean_fol_plot, levels = site_levels),
    L3_GCB_annotation = factor(L3_GCB_annotation, levels = annotation_levels)
  ) %>% 
  ggplot(aes(x = sample_clean_fol_plot, fill = L3_GCB_annotation)) + 
  geom_bar() + 
  facet_wrap(vars(patient_name), ncol = 2, scales = "free_x") + 
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    # plot.title = element_text(face = "bold", size = 26, hjust = 0.5),
    # axis.title = element_text(size = 20),
    # axis.text = element_text(size = 16),
    # legend.title = element_text(size = 20),
    # legend.text = element_text(size 1616)
    strip.text = element_text(size = 14)
  ) + 
  scale_fill_manual(values = L3_GC_pretty_colors) + 
  labs(
    title = "BACH2 subsets across sites", 
    y = "Cell count", 
    x = "Site"
  ) 

ggsave(glue("{outdir}/N_BACH2.png"), width = 12.5, height = 6.5, dpi = 1000)


# ------------------------------------------------------------------------------
# BCR availablity 
# ------------------------------------------------------------------------------

seu <- readRDS("30_seurat_integration/out/seurat_integrated_10PCs_annotated.rds")
# GCB_seu <- qs_read("00_data/GCB_cells_comb_wo_119pop_Oct_2026_annotated.qs2")
# 

# grep("MYC", rownames(GCB_seu), value = TRUE)
# FeaturePlot(GCB_seu, features = "MYC")
# VlnPlot(GCB_seu, features = "MYC", group.by = "L3_GCB_annotation")

# Prep cell_id
seu$cell_id <- colnames(seu) %>% str_remove("_\\d+")
seu$cell_id <- glue("{seu$sample}_{seu$cell_id}") %>% str_remove("_(Yellow|Green|Blue|Red)")

# Clean df_all
df_all_clean <- df_all %>%
  filter(locus == "IGH") %>%
  select(cell_id, clone_subgroup_id_90_similarity, c_call_grouped)

df_all_clean$cell_id <- df_all_clean$cell_id %>% str_remove("_(Yellow|Green|Blue|Red)")

# Clean GCB_meta
GCB_meta$cell_id <- rownames(GCB_meta) %>% str_remove("_\\d+")
GCB_meta$cell_id <- glue("{GCB_meta$Sample_name}_{GCB_meta$cell_id}") %>% str_remove("_(Yellow|Green|Blue|Red)")
GCB_meta_clean <- GCB_meta %>% select(cell_id, L3_GCB_annotation, patient_id)

# # Clean GCB_seu
# GCB_seu$cell_id <- colnames(GCB_seu) %>% str_remove("_\\d+")
# GCB_seu$cell_id <- glue("{GCB_seu$Sample_name}_{GCB_seu$cell_id}") %>% str_remove("_(Yellow|Green|Blue|Red)")
# GCB_seu_clean <- GCB_seu@meta.data

# Check
table(df_all_clean$cell_id %in% seu$cell_id)
table(GCB_meta_clean$cell_id %in% seu$cell_id)
# table(df_all_clean$cell_id %in% GCB_meta_clean$cell_id)
# table(GCB_seu_clean$cell_id %in% seu$cell_id)

# Join onto Seurat metadata, keeping barcode order
meta_add <- seu@meta.data %>%
  rownames_to_column("barcode") %>%
  select(barcode, cell_id) %>%
  left_join(df_all_clean, by = "cell_id") %>%
  left_join(GCB_meta_clean, by = "cell_id") %>%
  column_to_rownames("barcode") %>%
  select(-cell_id)
seu <- Seurat::AddMetaData(seu, metadata = meta_add)


# Plot BCR availability
df_plot <- seu@meta.data %>%
  mutate(
    has_bcr = ifelse(!is.na(clone_subgroup_id_90_similarity), TRUE, FALSE),
    L1_L3_annotation = case_when(
      !is.na(L3_GCB_annotation) ~ L3_GCB_annotation, 
      .default = L1_annotation
      )
    ) %>% 
  filter(
    L1_L3_annotation != "Tfh_cells",
    L1_L3_annotation != "GC_B_cells"
  )

# Order annotations
df_plot$L1_L3_annotation %>% table()
annotation_levels <- c(
  "BACH2+", "BACH2_cycling", "LZ", "LZ_transitioning", "DZ_cycling", "DZ", 
  "Pre_MBC_cycling", "Pre_MBC", "Pre_PB", "Naive_B_cells", "Memory_B_cells", "PCs", "Unconventional_B_cells"
)

# N cells
N_cells_per_annotation <- df_plot %>%
  count(L1_L3_annotation)

df_plot %>% 
  mutate(
    L1_L3_annotation = factor(L1_L3_annotation, levels = annotation_levels)
  ) %>% 
  ggplot(aes(x = L1_L3_annotation)) + 
  geom_bar(aes(fill = has_bcr), position = "fill") + 
  geom_text(
    data = N_cells_per_annotation,
    aes(x = L1_L3_annotation, y = 1.02, label = n)
  ) + 
  scale_y_continuous(labels = scales::percent) + 
  scale_fill_manual(values = c("grey", "forestgreen")) + 
  theme_bw() + 
  labs(
    title = "BCR data across cell types",
    y = "Frequency", 
    x = "Cell type", 
    fill = "Has BCR", 
    caption = "Numbers on top of bars specify the total cell count for each cell type."
  ) + 
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

ggsave(glue("{outdir}/bcr_avail.png"), width = 11, height = 5)

# ------------------------------------------------------------------------------
# Clone size 
# ------------------------------------------------------------------------------

annotation_levels <- c(
  "BACH2+", "BACH2_cycling", "LZ", "LZ_transitioning", "DZ_cycling", "DZ", 
  "Pre_MBC_cycling", "Pre_MBC", "Pre_PB", "Naive_B_cells", "Memory_B_cells", "PCs", "Unconventional_B_cells"
)

df_plot_clone <- df_plot %>%
  filter(
    !is.na(clone_subgroup_id_90_similarity)
    # L1_annotation == "GC_B_cells"
  ) %>% 
  group_by(clone_subgroup_id_90_similarity, patient) %>%
  mutate(
    clone_size = n(),
    clone_size_group = case_when(
      clone_size == 1 ~ "Singleton (1)",
      between(clone_size, 2, 5) ~ "Small (2-5)",
      between(clone_size, 6, 20) ~ "Medium (6-20)",
      between(clone_size, 21, 50) ~ "Large (21-50)",
      between(clone_size, 51, 100) ~ "Very large (51-100)",
      clone_size > 100 ~ "Huge (>100)"
    ),
    clone_size_group = factor(
      clone_size_group,
      levels = c("Singleton (1)", "Small (2-5)", "Medium (6-20)", "Large (21-50)", "Very large (51-100)", "Huge (>100)")
    ),
    L1_L3_annotation = factor(L1_L3_annotation, levels = annotation_levels)
  ) %>%
  ungroup()
 

# Plot
# df_plot_clone %>%
#   count(patient, clone_subgroup_id_90_similarity, clone_size_group, L1_L3_annotation, sort = TRUE) %>%
#   # filter(
#   #   L1_L3_annotation %in% c("BACH2+", "BACH2_cycling")
#   # ) %>%
#   ggplot(aes(x = n, y = clone_size_group, color = L1_L3_annotation)) +
#   facet_wrap(vars(L1_L3_annotation)) + 
#   geom_jitter(alpha = 0.8, height = 0.2) +
#   scale_color_manual(values = L3_GC_pretty_colors) +
#   theme_bw()
#   # scale_x_log10()

# N cells
N_cells_per_annotation <- df_plot_clone %>%
  count(L1_L3_annotation)

# Barplot
blues_6 <- c("#EFF3FF", "#C6DBEF", "#9ECAE1", "#6BAED6", "#3182BD", "#08519C")
df_plot_clone %>% 
  ggplot(aes(x = L1_L3_annotation)) + 
  geom_bar(aes(fill = clone_size_group), position = "fill") + 
  geom_text(
    data = N_cells_per_annotation,
    aes(x = L1_L3_annotation, y = 1.02, label = n)
  ) + 
  scale_fill_manual(values = blues_6) + 
  scale_y_continuous(labels = scales::percent) + 
  theme_bw() + 
  labs(
    title = "Clone size across cell types", 
    y = "Frequency", 
    x = "Cell type", 
    fill = "Clone size",
    caption = "Numbers on top of bars specify the cell count with BCR for each cell type."
  ) + 
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

# ggsave(glue("{outdir}/clone_size.png"), width = 11, height = 5)
ggsave(glue("{outdir}/clone_size.png"), width = 11, height = 5)

# ------------------------------------------------------------------------------
# Isotype
# ------------------------------------------------------------------------------

annotation_levels <- c(
  "BACH2+", "BACH2_cycling", "LZ", "LZ_transitioning", "DZ_cycling", "DZ", 
  "Pre_MBC_cycling", "Pre_MBC", "Pre_PB", "Naive_B_cells", "Memory_B_cells", "PCs", "Unconventional_B_cells"
)

N_cells_per_annotation <- df_plot %>%
  filter(
    !is.na(clone_subgroup_id_90_similarity)
  ) %>% 
  count(L1_L3_annotation)

df_plot %>% 
  filter(
    !is.na(clone_subgroup_id_90_similarity)
  ) %>% 
  mutate(
    L1_L3_annotation = factor(L1_L3_annotation, levels = annotation_levels)
  ) %>% 
  ggplot(aes(x = L1_L3_annotation)) + 
  geom_bar(aes(fill = c_call_grouped), position = "fill") + 
  geom_text(
    data = N_cells_per_annotation,
    aes(x = L1_L3_annotation, y = 1.02, label = n)
  ) + 
  scale_fill_manual(values = isotype_grouped_colors_custom) + 
  scale_y_continuous(labels = scales::percent) + 
  theme_bw() + 
  labs(
    title = "Isotype across cell types", 
    y = "Frequency", 
    x = "Cell type", 
    fill = "Isotype",
    caption = "Numbers on top of bars specify the cell count with BCR for each cell type."
  ) + 
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

ggsave(glue("{outdir}/isotype.png"), width = 11, height = 5)







# CHECK GINA CODE 
## Downsampling based on counts
# filter out PBs and isolate only BCR-positive cells
bcr_positive_cells <- GCB_seu_clean %>%
  # filter(!grepl("PB", L3_GCB_annotation)) %>%
  filter(!is.na(clone_subgroup_id_90_similarity)) %>%
  mutate(L3_GCB_annotation = droplevels(factor(L3_GCB_annotation))) #%>%
  # select(L3_GCB_annotation, clone_subgroup_id_90_similarity, Patient)

bcr_positive_cells$cell_id <- rownames(bcr_positive_cells)
bcr_positive_cells$cell_id <- glue("{bcr_positive_cells$Sample_name}_{bcr_positive_cells$cell_id}")

GCB_meta_2 <- GCB_meta %>% filter(!is.na(clone_subgroup_id_90_similarity))

nrow(bcr_positive_cells)
nrow(GCB_meta_2)

table(bcr_positive_cells$L3_GCB_annotation)
table(GCB_meta_2$L3_GCB_annotation)


GCB_meta$cell_id 

bcr_positive_cells %>% 
  ggplot(aes(x = L3_GCB_annotation)) + 
  geom_bar()

GCB_seu_clean$patient_id %>% table(useNA = "always")
GCB_seu_clean$Patient %>% table(useNA = "always")
table(GCB_seu_clean$Patient, GCB_seu_clean$L3_GCB_annotation)
table(GCB_seu_clean$Patient, GCB_seu_clean$clone_subgroup_id_90_similarity)

table(bcr_positive_cells$L3_GCB_annotation, bcr_positive_cells$Patient, useNA = "always")
table(bcr_positive_cells$L3_GCB_annotation)

bcr_positive_cells %>% filter(clone_subgroup_id_90_similarity != "21854_1") %>% count(L3_GCB_annotation)



# deetermine the target number of cells based on the smallest cluster
bcr_counts_per_cluster <- bcr_positive_cells %>%
  count(L3_GCB_annotation, name = "BCR_Count")

target_cell_count <- min(bcr_counts_per_cluster$BCR_Count)

# define the function for a single downsampling iteration
run_downsampling_iteration <- function(iteration_seed) {
  set.seed(iteration_seed)
  
  downsampled_cells <- bcr_positive_cells %>%
    mutate(random_roll = runif(n())) %>%
    group_by(L3_GCB_annotation) %>%
    slice_min(order_by = random_roll, n = target_cell_count) %>%
    ungroup() %>%
    mutate(patient_clone_id = paste(Patient, clone_subgroup_id_90_similarity, sep = "_"))
  
  # calculate global expansion for this specific downsampled run
  downsampled_cells %>%
    group_by(patient_clone_id) %>%
    mutate(GlobalCellsInClone = n()) %>%
    ungroup() %>%
    mutate(ExpansionClass = case_when(
      GlobalCellsInClone == 1 ~ "Singleton (1)",
      GlobalCellsInClone %in% 2:5 ~ "Small (2-5)",
      GlobalCellsInClone %in% 6:20 ~ "Medium (6-20)",
      GlobalCellsInClone %in% 21:50 ~ "Large (21-50)",
      GlobalCellsInClone > 50 ~ "Very large (>50)"
    )) %>%
    mutate(ExpansionClass = factor(ExpansionClass,
                                   levels = c("Singleton (1)", "Small (2-5)", "Medium (6-20)", "Large (21-50)", "Very large (>50)"))) %>%
    group_by(L3_GCB_annotation, ExpansionClass) %>%
    summarise(CellCount = n(), .groups = "drop") %>%
    # ensure missing categories in a specific run are recorded as 0
    complete(L3_GCB_annotation, ExpansionClass, fill = list(CellCount = 0))
}

# run the downsampling iterations
n_iterations <- 1000
all_iterations_data <- map_dfr(1:n_iterations, run_downsampling_iteration)

# calculate robust means across all iterations
averaged_downsampled_results <- all_iterations_data %>%
  group_by(L3_GCB_annotation, ExpansionClass) %>%
  summarise(Mean_Cells = mean(CellCount), .groups = "drop")

# calculate stable cluster totals for the top of the bars
downsampled_cluster_totals <- averaged_downsampled_results %>%
  group_by(L3_GCB_annotation) %>%
  summarise(TotalCellsInCluster = round(sum(Mean_Cells)), .groups = "drop")

# plot the results
downsampled_expansion_plot <- ggplot(averaged_downsampled_results, aes(x = L3_GCB_annotation, y = Mean_Cells, fill = ExpansionClass)) +
  geom_bar(stat = "identity", position = "fill", color = "black", linewidth = 0.2) +
  geom_text(data = downsampled_cluster_totals,
            aes(x = L3_GCB_annotation, y = 1.02, label = TotalCellsInCluster, fill = NULL),
            size = 4.5, fontface = "bold", vjust = 0) +
  scale_y_continuous(labels = scales::percent) +
  scale_fill_brewer(palette = "Blues") +
  theme_classic() +
  labs(
    title = "Global clonal expansion across GC clusters",
    subtitle = paste0("Iterative downsampling based on counts (", n_iterations, " iterations)"),
    x = NULL,
    y = "Proportion of cells",
    fill = "Global clone size"
  ) +
  theme(
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 12, hjust = 0.5, margin = margin(b=15)),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 14, color = "black", face = "bold"),
    axis.text.y = element_text(size = 14, color = "black"),
    axis.title = element_text(size = 16),
    legend.title = element_text(size = 16),
    legend.text = element_text(size = 14)
  )

downsampled_expansion_plot
