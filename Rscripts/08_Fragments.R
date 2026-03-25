# Run script as batch job
library(renv)
setwd("/ix1/ialdiri/Abdullah/SingleCell/Sox2_cKO_Multiome")
renv::load()

library(Seurat)
library(Signac)
library(harmony)
library(dittoSeq)
library(EnsDb.Mmusculus.v79)
library(BSgenome.Mmusculus.UCSC.mm10)
library(dplyr) # %>% operator
library(stringr)
library(tidyr)
library(openxlsx)
library(gridExtra)
library(qs)
library(writexl)
# library(SeuratExtend)
set.seed(1234) 
library(future)
options(future.globals.maxSize = 63 * 1024^3)

# merged <- qread("./data/RObjects/1-15_LinkPeaks.qs")
merged <- qread("./data/RObjects/1-29_LinkPeaks.qs")

DefaultAssay(merged)
DefaultAssay(merged) <- "ATAC"
Idents(merged) <- merged$joint_cell_type

#* Export fragments by cluster - convert to bigWigs after to plot on IGV
WT1_frags <- merged@assays[["ATAC"]]@fragments[[1]]@path
KO1_frags <- merged@assays[["ATAC"]]@fragments[[2]]@path
WT2_frags <- merged@assays[["ATAC"]]@fragments[[3]]@path
KO2_frags <- merged@assays[["ATAC"]]@fragments[[4]]@path
samples <- c("WT1", "WT2", "KO1", "KO2")

system("mkdir -p output/1-13-26/Joint/ATAC_Downstream/Tracks/Cluster_Fragments")
prev_time <- Sys.time()

for (cl in levels(merged)){
  message("Processing cluster: ", cl)
  barcodes <- WhichCells(merged, idents = cl)
  
  for (s in samples) {
    barcodes_sub <- grep(s, barcodes, value = T)
    barcodes_sub <- gsub(paste0(s,"_"), "", barcodes_sub)
    FilterCells(
      fragments = get(paste0(s,"_frags")), # get() parses string to object name?
      cells = barcodes_sub,
      outfile = paste0("./output/1-13-26/Joint/ATAC_Downstream/Tracks/Cluster_Fragments/", cl, "_", s,"frags.tsv.gz")
    )
    message(s," Frags completed: ", cl)
  }
  message("All samples for cluster", cl, " complete")
  
}
nested for loop to loof over every sample, reduce code size
for (cl in levels(merged)){
  message("Processing cluster: ", cl)
  barcodes <- WhichCells(merged, idents = cl)
  
  # WT1
  barcodes_sub <- grep("WT1", barcodes, value = T)
  barcodes_sub <- gsub("WT1_", "", barcodes_sub)
  FilterCells(
    fragments = WT1_frags,
    cells = barcodes_sub,
    outfile = paste0("./output/1-13-26/Joint/ATAC_Downstream/Tracks/Cluster_Fragments/", cl, "_WT1frags.tsv.gz")
  )
  message("WT1 Frags completed: ", cl)
  
  # WT2
  barcodes_sub <- grep("WT2", barcodes, value = T)
  barcodes_sub <- gsub("WT2_", "", barcodes_sub)
  FilterCells(
    fragments = WT2_frags,
    cells = barcodes_sub,
    outfile = paste0("./output/1-13-26/Joint/ATAC_Downstream/Tracks/Cluster_Fragments/", cl, "_WT2frags.tsv.gz")
  )
  message("WT2 Frags completed: ", cl)
  
  # KO1
  barcodes_sub <- grep("KO1", barcodes, value = T)
  barcodes_sub <- gsub("KO1_", "", barcodes_sub)
  FilterCells(
    fragments = KO1_frags,
    cells = barcodes_sub,
    outfile = paste0("./output/1-13-26/Joint/ATAC_Downstream/Tracks/Cluster_Fragments/", cl, "_KO1frags.tsv.gz")
  )
  message("KO1 Frags completed: ", cl)
  
  # KO2
  barcodes_sub <- grep("KO2", barcodes, value = T)
  barcodes_sub <- gsub("KO2_", "", barcodes_sub)
  FilterCells(
    fragments = KO2_frags,
    cells = barcodes_sub,
    outfile = paste0("./output/1-13-26/Joint/ATAC_Downstream/Tracks/Cluster_Fragments/", cl, "_KO2frags.tsv.gz")
  )
  message("KO2 Frags completed: ", cl)
  
}

#! Use frags_to_bw.sh script to convert to bw files