# Load Libraries
library(Seurat)
library(Signac)
library(harmony)
library(dittoSeq)
library(dplyr)
set.seed(1234) 
# Load Data
merged <- readRDS(file = "./data/RObjects/12-17_PreProcessed.rds")

merged$sample_id <- factor(merged$sample_id, levels = c("WT1","WT2", "KO1", "KO2")) # WT shows up first
ncol(merged) # 33265 - raw
table(merged$sample_id)
# WT1  WT2  KO1  KO2 
# 8888 7555 9030 6792 

system("mkdir -p ./output/12-16-25/QC_plots")
pdf("./output/12-16-25/QC_plots/Vln_QC_merged.pdf", width = 12, height = 4)
VlnPlot(merged,
        features = c("nFeature_RNA",
                     "nFeature_ATAC",
                     "percent.mt",
                     "TSS.enrichment",
                     "nucleosome_signal"),
        ncol = 5,
        pt.size = 0,
        group.by = "sample_id")
dev.off()

quantile(merged[["nFeature_RNA"]]$nFeature_RNA, probs = 0.01)
# Subset Cells
merged <- subset(merged,
                 subset =
                   nFeature_RNA > 1000 & nFeature_RNA < 7500 &
                   percent.mt < 10 &
                   nFeature_ATAC > 1000 & nFeature_ATAC < 30000 &
                   TSS.enrichment > 1 &
                   nucleosome_signal < 2
)
# Number of cells after filtering 
ncol(merged) # 27853
table(merged$condition)
table(merged$sample_id)
# WT1  WT2  KO1  KO2 
# 7665 6517 7763 5908 

saveRDS(merged, file = "./data/RObjects/12-17_Sox2_Multiome_QC_filt.rds")









