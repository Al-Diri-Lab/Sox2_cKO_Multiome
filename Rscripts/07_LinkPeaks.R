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
    name = gene,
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

# curated list of V/D genes from Visium 
  dorsal_genes <- c("Tbx5","Nr2f2","Bambi","Efnb2","Aldh1a1","Jag1","Crabp1","Sox9","Tbx2","Tbx3","Unc5b","Id4","Id2","Fstl4","Gli1","Id1","Id3","Plxnc1","Thsd7a","Pcdh19")
  ventral_genes  <-  c("Vax2","Vax1","Smoc1","Aldh1a3","Nr2f1","Bmp7","Bmpr1b","Tenm3","Ror2","Ephb1","Flrt2","Flrt1","Stra6","Lrp2","Ptn","Tbx20","Zic1","Efna5","Rdh10")
  
# VD_genes <- c(dorsal_genes, ventral_genes)
  
# filter V/D peaks
links_bed <- bedpe_df[,c(1:3,7)]
links_ventral <- bedpe_df[bedpe_df$name %in% ventral_genes, ][,c(1:3,7)]
links_dorsal <- bedpe_df[bedpe_df$name %in% dorsal_genes, ][,c(1:3,7)]

write.table(
  links_ventral,
  file = "./output/1-13-26/Joint/ATAC_Downstream/ventral_links.bed",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)

write.table(
  links_dorsal,
  file = "./output/1-13-26/Joint/ATAC_Downstream/dorsal_links.bed",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)

# bedtools intersect -wo -a scPeaks.bed -b dorsal_links.bed | cut -f1-3,7 > dorsal_links_scPeaks.bed
# bedtools intersect -wo -a scPeaks.bed -b ventral_links.bed | cut -f1-3,7 > ventral_links_scPeaks.bed

# bedtools intersect -u -a dorsal_links_scPeaks.bed -b /ix1/ialdiri/Abdullah/SingleCell/Sox2_cKO_Multiome/data/peaks/SOX2_consensus.bed > dorsal_SOX2_occ_scPeaks.bed
# bedtools intersect -u -a ventral_links_scPeaks.bed -b /ix1/ialdiri/Abdullah/SingleCell/Sox2_cKO_Multiome/data/peaks/SOX2_consensus.bed > ventral_SOX2_occ_scPeaks.bed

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