#!/bin/Rscript
#Usage: Rscript copykat_cna_testing.R 
#Mixture: Different ratios of PC3 cells and spikein mixturs
#Description: R script to run copyKAT on PC3 cells + spikein to test optimal sample ratio
#Docker: dsaha0295/copykat:latest

library(Seurat)
library(copykat)
library(tidyverse)
library(SeuratDisk)
set.seed(123)

cat("Loading pc3 data\n")
proj_wd <- "/storage1/fs1/christophermaher/Active/maherlab/saha.d/projects/prostate_ploidy/"

#Load seuart object with PC3 line data
pc3 <- LoadH5Seurat(paste0(proj_wd, "data/cellline/PC3_Amendlab.h5Seurat"),
                    assays = list(RNA = "counts"), reductions = FALSE, graphs = FALSE, images = FALSE, neighbors = FALSE)
pc3$barcode <- row.names(pc3@meta.data)


#Load spikein form benign prostate
spikein_full <- readRDS(file = paste0(proj_wd, "data/spikein/dge_E.rds"))
spikein_full <- subset(spikein_full, subset = malignancy == "Non-Malignant" & ID == "LE")
spikein_full$barcode <- rownames(spikein_full@meta.data)

#Define the combinations of cell counts, assuming 4000 PC3 cells 
param_grid <- expand.grid(
  n_pc3 = c(1000),
  pc3_to_spikein_ratio = c(0.25, 0.5, 1, 1.5, 2, 2.5, 3, 3.5, 4) ,
  #pc3_to_spikein_ratio = c(1.5, 2, 2.5, 3, 3.5, 4) 
)
#Spike in count is 4000 * ratio
param_grid$n_spikein <- round(4 * param_grid$n_pc3 * param_grid$pc3_to_spikein_ratio)

#For downsampling experiments
#Define treatment prefixes
treatment_prefixes <- c("c")   # "c" for cisplatin, "d" for docetaxel

for (prefix in treatment_prefixes) {
  cat(paste0("\nProcessing ", prefix, " treatments\n"))
  
  for (i in seq_len(nrow(param_grid))) {
    n_sp <- param_grid$n_spikein[i]
    n_pc <- param_grid$n_pc3[i]
    
    cat(sprintf("\n--- Combination %d/%d: %d spike-in cells vs %d PC3 cells/timepoint ---\n", 
                i, nrow(param_grid), n_sp, n_pc))
    
    #Spike in downsample w or wo replace
    n_avail <- length(spikein_full$barcode)
    use_replace <- n_sp > n_avail
    
    #Sampling w replacement if num of cells is greater than that available in object
    if (use_replace) {
      cat(sprintf("Resampling spike-in with replacement (%d requested > %d available)\n", n_sp, n_avail))
      sampled_idx <- sample(seq_len(n_avail), size = n_sp, replace = TRUE)
      
      #Create new obj with sampling with replacement, make unique cell ids
      sp_counts <- LayerData(spikein_full, assay = "RNA", layer = "counts")[, sampled_idx, drop = FALSE]
      colnames(sp_counts) <- make.unique(colnames(sp_counts))
      spikein_sub <- CreateSeuratObject(counts = sp_counts)
    } else {
      #Downsample if no sampling with replacement 
      subset_barcodes <- sample(spikein_full$barcode, size = n_sp, replace = FALSE)
      spikein_sub <- subset(spikein_full, cells = subset_barcodes)
    }
    #Downsample per timepoint with 1000 per timepoint to yield 4000 total PC3 cells
    pc3_subset_list <- list()
    for (tp in c("PC3", paste0(prefix, c("1", "5", "10")))) {
      cells_tp <- WhichCells(pc3, expression = Notation == tp)
      sampled <- sample(cells_tp, size = min(n_pc, length(cells_tp)))
      pc3_subset_list[[tp]] <- subset(pc3, cells = sampled)
    }
    
    #Merge Seurat objects
    cat("Merging data objects\n")
    sc_combine <- merge(
      pc3_subset_list[[1]],
      y = c(pc3_subset_list[[2]], pc3_subset_list[[3]], pc3_subset_list[[4]], spikein_sub),
      add.cell.ids = c("untreated", paste0(prefix, "1"), paste0(prefix, "5"), paste0(prefix, "10"), "spikein")
    )
    
    #Combine seurat objects
    sc_combine <- JoinLayers(sc_combine)
    exp.rawdata <- as.matrix(LayerData(sc_combine, assay = "RNA", layer = "counts"))
    
    #Run CopyKAT
    run_name <- paste0("pc3_", prefix, "_sp", n_sp, "_pc", n_pc)
    
    copykat.res <- copykat(
      rawmat = exp.rawdata,
      id.type = "S",
      sam.name = run_name,
      distance = "pearson",
      genome = "hg20",
          output.seg = FALSE,
          n.cores = 8)


    #Save output files and R object results
    saveRDS(copykat.res, file = paste0(run_name, "_copykat_res.rds"))
  }
}