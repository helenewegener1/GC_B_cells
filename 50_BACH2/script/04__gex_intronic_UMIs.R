library(rhdf5)
library(tidyverse)
library(Seurat)
library(glue)

# ------------------------------------------------------------------------------
# sample_molecule_info.hd file
# ------------------------------------------------------------------------------

base <- "05_run_cellranger/out_v9/"
samples <- list.files(base) %>% str_remove("^res_")

mol_files <- unlist(lapply(samples, function(sample) {
  OUTS_DIR <- glue("{base}/res_{sample}/outs/per_sample_outs")
  dirs     <- list.dirs(OUTS_DIR, recursive = FALSE, full.names = FALSE)
  
  # Same naming as in the Seurat loading script: sample, or sample_<OCM> when multiplexed
  list_names <- if (length(dirs) == 1 && dirs == glue("res_{sample}")) sample else glue("{sample}_{dirs}")
  
  setNames(glue("{OUTS_DIR}/{dirs}/count/sample_molecule_info.h5"), list_names)
}))

mol_files
all(file.exists(mol_files))

# Exonic (umi_type 1) and intronic (umi_type 0) molecules per cell barcode
umi_df <- bind_rows(lapply(mol_files, function(f) {
  
  # f <- "05_run_cellranger/out_v9//res_HH153-SI-PP-nonINF-MEM-AND-GC-AND-TFH-AND-PB-Pool2/outs/per_sample_outs/res_HH153-SI-PP-nonINF-MEM-AND-GC-AND-TFH-AND-PB-Pool2/count/sample_molecule_info.h5" 
  
  run    <- basename(dirname(dirname(dirname(dirname(dirname(f))))))   # res_...
  sample <- basename(dirname(dirname(f)))                              # per_sample_outs/<sample>
  
  bc   <- h5read(f, "barcodes")
  bidx <- h5read(f, "barcode_idx") + 1
  ut   <- h5read(f, "umi_type")
  gg   <- h5read(f, "gem_group")
  if (length(unique(gg)) > 1) warning("More than one gem group in ", f)
  
  # Same key format as for DropletQC
  run_clean   <- sub("^res_", "", run)
  sample_name <- if (sample %in% c("Red", "Blue", "Green", "Yellow")) paste0(run_clean, "_", sample) else run_clean
  
  data.frame(
    key      = paste(sample_name, paste0(bc, "-", gg[1]), sep = "_"),
    exonic   = tabulate(bidx[ut == 1], nbins = length(bc)),
    intronic = tabulate(bidx[ut == 0], nbins = length(bc))
  ) %>%
    filter(exonic + intronic > 0)
  
}))

saveRDS(umi_df, "50_BACH2/out/04_umi_df.rds")
# umi_df <- readRDS("50_BACH2/out/04_umi_df.rds")
# 
# # Replace the estimates with the exact counts
# md <- md %>%
#   select(-any_of(c("exonic", "intronic"))) %>%
#   left_join(umi_df, by = "key") %>%
#   mutate(nf_umi = intronic / (exonic + intronic))
# 
# sum(is.na(md$exonic))                       # should be 0; otherwise the key does not match
# sum(md$exonic == 0 | md$intronic == 0, na.rm = TRUE)   # cells dropped on the log scale
# 
# # Plot
# nf_lines <- data.frame(nf = c(0.1, 0.25, 0.5)) %>%
#   mutate(intercept = log10(nf / (1 - nf)))
# 
# md_plot <- md %>% filter(exonic > 0, intronic > 0)
# 
# ggplot(md_plot, aes(exonic, intronic)) +
#   geom_point(data = select(md_plot, -L1_L3_annotation), colour = "grey85", size = 0.1) +
#   geom_point(aes(colour = L1_L3_annotation), size = 0.2, alpha = 0.4) +
#   geom_abline(data = nf_lines, aes(slope = 1, intercept = intercept),
#               linetype = "dashed", linewidth = 0.3) +
#   facet_wrap(vars(L1_L3_annotation)) +
#   scale_x_log10() +
#   scale_y_log10() +
#   scale_colour_manual(values = L1_L3_colors) +
#   labs(x = "Exonic UMIs", y = "Intronic UMIs",
#        title = "Exonic vs intronic RNA per cell type",
#        subtitle = "Grey: all cells; dashed lines: nuclear fraction (UMI-based) 0.1, 0.25, 0.5") +
#   theme_bw() +
#   theme(legend.position = "none")
