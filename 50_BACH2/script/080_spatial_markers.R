# Markers by Claude 

b_markers <- list(
  B_pan        = c("CD19", "MS4A1", "CD79A", "CD79B", "PAX5", "CD22", "BANK1"),
  B_naive      = c("IGHD", "TCL1A", "FCER2", "IL4R", "IGHM"),
  B_memory     = c("CD27", "TNFRSF13B", "CD80", "FCRL4"),
  GC_B         = c("BCL6", "AICDA", "RGS13", "MME", "LMO2", "S1PR2", "MEF2B",
                   "GCSAM", "SERPINA9", "ELL3"),
  GC_darkzone  = c("CXCR4", "AICDA", "MKI67", "TOP2A", "FOXP1"),
  GC_lightzone = c("CD83", "CD86", "BCL2A1", "NFKBIA", "MYC"),
  BACH2 = c("BACH2"), 
  Plasma       = c("PRDM1", "XBP1", "SDC1", "JCHAIN", "MZB1", "TNFRSF17")
)

t_markers <- list(
  T_pan     = c("CD3E", "CD3D", "CD3G", "CD2", "CD7", "TRAC"),
  CD4       = c("CD4", "IL7R"),
  CD8       = c("CD8A", "CD8B"),
  T_naive   = c("CCR7", "SELL", "LEF1", "TCF7"),
  Tfh       = c("CXCR5", "PDCD1", "ICOS", "BCL6", "CXCL13", "IL21", "TOX2", "MAF"),
  Treg      = c("FOXP3", "IL2RA", "CTLA4", "IKZF2"),
  Th1       = c("TBX21", "IFNG", "CXCR3"),
  Th17      = c("RORC", "IL17A", "IL22", "CCR6"),
  Cytotoxic = c("GZMB", "GZMK", "PRF1", "NKG7", "GNLY"),
  Resident  = c("ITGAE", "CD69", "CXCR6"),
  gd_T      = c("TRDC", "TRGC1", "TRGC2"),
  MAIT      = c("SLC4A10", "KLRB1", "ZBTB16")
)

dc_markers <- list(
  cDC1    = c("CLEC9A", "XCR1", "BATF3", "IRF8", "CADM1"),
  cDC2    = c("CD1C", "FCER1A", "CLEC10A", "CD1E", "IRF4", "SIRPA"),
  pDC     = c("LILRA4", "CLEC4C", "IL3RA", "TCF4", "IRF7"),
  mregDC  = c("CCR7", "LAMP3", "FSCN1", "CCL19", "CD274", "IDO1")   # mature/migratory DCs
)

myeloid_markers <- list(
  Macrophage   = c("CD68", "CD163", "C1QA", "C1QB", "MRC1", "APOE"),
  TBM          = c("MERTK", "CD36", "C1QA", "CD68"),                # tingible body macrophages (in the GC)
  Monocyte     = c("CD14", "FCGR3A", "S100A8", "S100A9", "VCAN"),
  Neutrophil   = c("CSF3R", "FCGR3B", "CXCR2"),
  Mast         = c("TPSAB1", "CPA3", "KIT", "MS4A2")
)

innate_lymphoid <- list(
  NK   = c("NCAM1", "KLRD1", "NKG7", "GNLY", "KLRF1"),
  ILC3 = c("RORC", "KIT", "IL7R", "IL22", "IL23R", "NCR2"),
  ILC2 = c("GATA3", "PTGDR2", "IL1RL1")
)

structural <- list(
  FDC        = c("CR2", "FDCSP", "CXCL13", "VCAM1", "CLU"),
  FRC        = c("CCL19", "CCL21", "PDPN", "PDGFRB"),               # T cell zone stroma
  HEV        = c("CHST4", "MADCAM1", "ACKR1", "SELE"),
  Lymphatic  = c("PROX1", "LYVE1", "CCL21"),
  M_cell     = c("SPIB", "GP2", "TNFAIP2"),                         # follicle-associated epithelium
  FAE        = c("CCL20", "EPCAM"),
  Epithelium = c("EPCAM", "VIL1", "KRT20", "LGR5")
)

HLA <- list(
  HLA = c("HLA-DPB1", "HLA-DQB1", "HLA-DRA" )
)

marker_sets <- list(
  b_markers       = b_markers,
  t_markers       = t_markers,
  dc_markers      = dc_markers,
  myeloid_markers = myeloid_markers,
  innate_lymphoid = innate_lymphoid,
  structural      = structural,
  HLA = HLA
)



annotation_colors <- list(
  annotation_2_HW = c(
    "T_cells"                 = "#2AAAC8",
    # "Naive_Bcells"               = "#D4C420",
    # "Memory_Bcells"              = "#2AAAC8",
    "B_cells"                 = "forestgreen",
    "GC_B_cells"               = "#E08C20",
    "PCs"                     = "#C42030",
    "Epithelial_cells"        = "pink", 
    "other" = "grey"
  ),
  annotation_GC_1_HW = c(
    "DZ_cycling"= "#6A98C4",
    "DZ"= "#A9CDE0",
    "Pre_MBC_cycling" = "#A485C6",
    "LZ"= "#7BA270",
    "LZ_transitioning" = "#A3C293",
    "BACH2+"= "#E77F6D",
    "BACH2_cycling"= "#BA6052",
    "Pre_MBC"= "#5BA4A4",
    "Pre_PB"= "#745973",
    "transitioning" = "#A3C293"
  ),
  annotation_3_HW = c(
    "T_cells"                 = "#2AAAC8",
    # "Naive_Bcells"               = "#D4C420",
    # "Memory_Bcells"              = "#2AAAC8",
    "B_cells"                 = "#A3C293",
    "GC_B_cells"               = "#E08C20",
    "PCs"                     = "#C42030",
    "Epithelial_cells"        = "pink", 
    
    # "DZ_cycling"= "#6A98C4",
    "DZ"= "#E08C20",
    # "Pre_MBC_cycling" = "#A485C6",
    "LZ"= "forestgreen",
    # "LZ_transitioning" = "#A3C293",
    # "BACH2+"= "#E77F6D",
    # "BACH2_cycling"= "#BA6052",
    # "Pre_MBC"= "#5BA4A4",
    "Pre_PB"= "#745973",
    "transitioning" = "blue",
    
    "other" = "grey"
  )
)
