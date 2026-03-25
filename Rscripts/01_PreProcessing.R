# Load required libraries
library(hdf5r)
library(Seurat)
library(Signac)
library(harmony)
library(EnsDb.Mmusculus.v79)
library(BSgenome.Mmusculus.UCSC.mm10)
library(dplyr)
library(stringr)
library(gridExtra)
library(future)
library(qs)
set.seed(1234) # Set seed for Harmony
options(future.globals.maxSize = 160 * 1024 ^ 3) 
source("./library/utils.R") # Helper functions

# # Add annotation data for ATAC
annotations <- GetGRangesFromEnsDb(ensdb = EnsDb.Mmusculus.v79)
# Change to UCSC format (mm10)
ucsc.levels <- stringr::str_replace(string=paste("chr",seqlevels(annotations),sep=""), pattern="chrMT", replacement="chrM")
seqlevels(annotations) <- ucsc.levels
genome(annotations) <- "mm10"

# Create Seurat Objects - helper function from library/utils.R
WT1 <- Create_Multiome_Object(h5_path = "./data/CellRanger-arc/WT1/outs/filtered_feature_bc_matrix.h5", 
							  fragment_path = "./data/CellRanger-arc/WT1/outs/atac_fragments.tsv.gz",
							  sample_id = "WT1",
							  condition = "WT", 
							  annotations = annotations
							)
KO1 <- Create_Multiome_Object(h5_path = "./data/CellRanger-arc/KO1/outs/filtered_feature_bc_matrix.h5",
							  fragment_path = "./data/CellRanger-arc/KO1/outs/atac_fragments.tsv.gz",
							  sample_id = "KO1",
							  condition = "Sox2 cKO", 
							  annotations = annotations
							)
WT2 <- Create_Multiome_Object(h5_path = "./data/CellRanger-arc/WT2/outs/filtered_feature_bc_matrix.h5",
							  fragment_path = "./data/CellRanger-arc/WT2/outs/atac_fragments.tsv.gz",
							  sample_id = "WT2",
							  condition = "WT", 
							  annotations = annotations
							)
KO2 <- Create_Multiome_Object(h5_path = "./data/CellRanger-arc/KO2/outs/filtered_feature_bc_matrix.h5",
							  fragment_path = "./data/CellRanger-arc/KO2/outs/atac_fragments.tsv.gz",
							  sample_id = "KO2",
							  condition = "Sox2 cKO", 
							  annotations = annotations
							)

WT1$batch <- "Batch1"
KO1$batch <- "Batch1"
WT2$batch <- "Batch2"
KO2$batch <- "Batch2"

merged <- merge(x = WT1, y = c(KO1, WT2, KO2), add.cell.ids = c("WT1", "KO1", "WT2", "KO2"))
rm(WT1,KO1,WT2,KO2)
merged$condition <- factor(merged$condition, levels = c("WT", "Sox2 cKO")) # WT shows up first

peaks <- CallPeaks(merged,
                   assay="ATAC",
                   group.by="sample_id",
                   macs2.path="/ihome/ialdiri/ahk42/miniconda3/envs/macs3/bin/macs3", # v3.0.3
                   effective.genome.size = 2650000000,
                   format = "BED",
                   additional.args = "--pvalue 1e-5"
                   )

system("mkdir -p data/RObjects/peaks")
saveRDS(peaks, "./data/RObjects/peaks/12-16_m3_peaks.rds")

plan("multisession", workers = 16)
counts_atac <- FeatureMatrix(merged@assays$ATAC@fragments,
                             features = peaks,
                             cells = colnames(merged))
plan("sequential")

merged[['ATAC']] <- CreateChromatinAssay(counts_atac,
                                         fragments = merged@assays$ATAC@fragments,
                                         annotation = merged@assays$ATAC@annotation,
                                         genome = 'mm10')

# Code snippet from https://github.com/quadbio/scMultiome_analysis_vignette/blob/main/Tutorial.md
chrs <- standardChromosomes(BSgenome.Mmusculus.UCSC.mm10)
idx_standard_chroms <- which(as.character(seqnames(granges(merged[["ATAC"]]))) %in% chrs)
merged[["ATAC"]] <- subset(merged[["ATAC"]],
                            features = rownames(merged[["ATAC"]])[idx_standard_chroms])
seqlevels(merged[["ATAC"]]@ranges) <- intersect(seqlevels(granges(merged[["ATAC"]])),
                                                unique(seqnames(granges(merged[["ATAC"]]))))

# Add/compute QC metrics and store in metadata
merged <- PercentageFeatureSet(merged, 
                               pattern = "^mt", 
                               col.name = "percent.mt", 
                               assay = "RNA")
merged <- NucleosomeSignal(merged, assay = "ATAC")
merged <- TSSEnrichment(merged, assay = "ATAC") 

saveRDS(merged, file = "./data/RObjects/12-17_PreProcessed.rds")













