library(Biostrings) # writing fasta files 
# library(msa) # mulitple sequence alignment 
library(tidyverse)
library(glue)

# ------------------------------------------------------------------------------
# Load data
# ------------------------------------------------------------------------------

resolve_LC_list_germlined <- readRDS("45_immcantation/out/rds/06_resolve_LC_germlined.rds")

table(resolve_LC_list_germlined$HH117$locus, resolve_LC_list_germlined$HH117$sample_clean_fol)

patients <- names(resolve_LC_list_germlined)

# Not germline resolved
rds_files <- list.files("45_immcantation/out/rds")
resolve_LC_files <- grep("resolve_LC\\.", rds_files, value = TRUE)
patients <- lapply(resolve_LC_files, function(x) str_split_i(x, "_", 2)) %>% unlist()
patients

resolve_LC_list <- lapply(resolve_LC_files, function(x) readRDS(glue("45_immcantation/out/rds/{x}"))) %>% 
  setNames(patients)

# ------------------------------------------------------------------------------
# FASTA file writing
# ------------------------------------------------------------------------------

MILF_patients <- lapply(patients, function(HH){
  
  # HH <- "HH151"
  has_MILF <- grep("MILF", resolve_LC_list[[HH]]$sample_clean %>% unique())
  
  if (length(has_MILF) > 0){
    HH
  } 
  
}) %>% unlist()

n_clones <- 10

# Define top GC clone
top_GC_clones <- lapply(MILF_patients, function(HH) {
  
  # HH <- "HH11"
  
  # find clones that have GC cells in at least 2 different sample_ids
  # GC_clones <- resolve_LC_list_germlined[[HH]] %>%
  GC_clones <- resolve_LC_list[[HH]] %>%
    filter(
      locus == "IGH", 
      str_detect(sample_clean, "MILF")
    ) %>% 
    filter(L1_annotation == "GC_B_cells") %>%
    dplyr::count(clone_subgroup_id_90_similarity, sort = TRUE) %>% 
    head(n_clones) %>% 
    pull(clone_subgroup_id_90_similarity)
  
}) %>% setNames(MILF_patients)

# remove large CRC clone
top_GC_clones$HH119 <- top_GC_clones$HH119[2:10]

clone_nrs <- 1:n_clones

# prep seq name dir 
seq_dir <- list()
seq_cell_id_dir <- list()

for (HH in patients){
  
  # HH <- "HH117"
  HH_spec_clones_vj <- resolve_LC_list_germlined[[HH]]
  
  for (clone_nr in clone_nrs){
    
    # Get top "clone_nr" clone from given sample
    # clone_nr <- 3

    # rank those clones by total size (all cell types) and take top 10
    clone <- top_GC_clones[[HH]][[clone_nr]]
    
    # Extract sequences of clone, each's abundance and the germline sequence (GL)
    seqs <- HH_spec_clones_vj %>% filter(clone_subgroup_id_90_similarity == clone & locus == "IGH") %>% pull(sequence_alignment)
    seqs_cell_id <- HH_spec_clones_vj %>% filter(clone_subgroup_id_90_similarity == clone & locus == "IGH") %>% pull(cell_id)
    GL <- HH_spec_clones_vj %>% filter(clone_subgroup_id_90_similarity == clone & locus == "IGH") %>% 
      dplyr::count(germline_alignment_d_mask, sort = TRUE) %>% pull(germline_alignment_d_mask)
    
    # PHYLIP format no longer allows dots in sequence (ValueError when running gctree duplicate)
    seqs <- seqs %>% str_replace_all("\\.", "-")
    GL <- GL %>% str_replace_all("\\.", "-")
    GL <- GL %>% str_replace_all("N", "-")
    
    # Make sure there's only one germline sequence
    length(GL) == 1
    
    # Check length of seqeunce to make sure that they are aligned
    map(seqs, nchar) %>% unique()
    nchar(GL)
    
    # Convert sequence into fasta format and name each sequence by their abundance
    seqs_fasta <- DNAStringSet(seqs)
    names(seqs_fasta) <- paste0("sequence_", 1:length(seqs_fasta))
    
    # Export seq_dir
    seq_dir_tmp <- seqs
    seq_dir_tmp <- seq_dir_tmp %>% str_replace_all("-", "\\.")
    names(seq_dir_tmp) <- names(seqs_fasta)
    seq_dir[[glue("{HH}_clone_nr_{clone_nr}_clone_{clone}")]] <- seq_dir_tmp
    
    # Export seq name to cell_id map 
    names(seqs_cell_id) <- names(seqs_fasta)
    seq_cell_id_dir[[glue("{HH}_clone_nr_{clone_nr}_clone_{clone}")]] <- seqs_cell_id
    
    # Convert germline sequence into fasta format and name the sequence "GL"
    GL_fasta <- DNAStringSet(GL)
    names(GL_fasta) <- "GL"
    
    # Add germline to rest 
    final_fasta <- c(seqs_fasta, GL_fasta)
    
    # Align sequence - Skip this since sequences are already aligned
    ## Run alignment (ClustalW, ClustalOmega, or MUSCLE available)
    # alignment <- msa(final_fasta, method = "ClustalOmega")
    ## Convert to DNAStringSet for downstream use
    # alignment_dna <- as(alignment, "DNAStringSet")
    
    # Export as FASTA file
    outdir <- glue("48_GCtree/MILFs/fasta/")
    dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
    writeXStringSet(final_fasta, filepath = glue("{outdir}/{HH}_clone_nr_{clone_nr}_clone_{clone}.fasta"))

    
  }
  
}


saveRDS(seq_dir, "48_GCtree/MILFs/out/rds/seq_dir.rds")
saveRDS(seq_cell_id_dir, "48_GCtree/MILFs/out/rds/seq_cell_id_dir.rds")





