# Load required libraries
library(renv)
# Run script on as batch job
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
library(openxlsx)
library(gridExtra)
library(qs)
set.seed(1234) 

library(future)
options(future.globals.maxSize = 63 * 1024^3)


merged <- qread("./data/RObjects/1-29_Pseudotime.qs")

DefaultAssay(merged)
DefaultAssay(merged) <- "ATAC"
Idents(merged) <- merged$joint_cell_type

#! Computationally Heavy Tasks - Run in Parallel
#* Link Peaks
# Parallel Setup
plan("multicore", workers = 5)
future::availableCores()
plan()

DefaultAssay(merged) <- "ATAC"
Idents(merged) <- merged$joint_cell_type
merged <- RegionStats(merged, genome = BSgenome.Mmusculus.UCSC.mm10)

merged <- LinkPeaks(merged,
                    peak.assay = "ATAC",
                    expression.assay = "SCT",
                    genes.use = NULL
                    )

plan("sequential")

# Export Links in longrange format and bedpe format
links <- as.data.frame(Links(merged))
links <- links[,c(-4:-7,-10)]
links <- links %>%
  mutate(zscore = 55)

links <- links %>%
  mutate(peak = str_replace(peak, "^([^-]+)-", "\\1:"))

links <- links %>%
  mutate(peak = paste0(peak, ",", round(zscore))) %>%
  select(-zscore)

write.table(links, file = "./output/1-13-26/Joint/ATAC_Downstream/scLinks.longrange55.txt", quote = FALSE, sep = "\t", row.names = FALSE, col.names = FALSE)


## bedpe
DefaultAssay(merged) <- "ATAC"
links_df <- as.data.frame(Links(merged))

bedpe_df <- links_df %>%
  transmute(
    chr1   = as.character(seqnames),
    start1 = start,
    end1   = start+1,
    chr2   = as.character(seqnames),
    start2 = end,
    end2   = end+1,
    score  = round(zscore)  # optional: scale score to IGV convention
  )

write.table(
  bedpe_df,
  file = "./output/1-13-26/Joint/ATAC_Downstream/scLinks.bedpe",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)

peaks_gr <- granges(merged[["ATAC"]])
peaks_df <- as.data.frame(peaks_gr)[, 1:3]

write.table(
  peaks_df,
  file = "./output/1-13-26/Joint/ATAC_Downstream/scPeaks.bed",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)

qsave(merged, file = "./data/RObjects/1-29_LinkPeaks.qs", preset = "fast")