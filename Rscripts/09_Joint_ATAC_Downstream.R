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
library(SeuratExtend)
set.seed(1234) 
library(future)
options(future.globals.maxSize = 63 * 1024^3)
# setwd("/ix1/ialdiri/Abdullah/SingleCell/Sox2_cKO_Multiome")

# merged <- qread("./data/RObjects/1-29_LinkPeaks.qs")
merged <- qread("./data/RObjects/2-25_AddChromatinModule.qs") # newest version
# qsave(merged, "./data/RObjects/4-7_Multiome.qs", preset = "high")

# Calculate FRIP Score
frags <- Fragments(merged)
frag_counts <- list()
samples <- c("WT1", "KO1", "WT2", "KO2")

for (f in seq_along(frags)) {
  frag_counts[[f]] <- CountFragments(
    fragments = merged@assays[["ATAC"]]@fragments[[f]]@path,
    cells = merged@assays[["ATAC"]]@fragments[[f]]@cells
  )
  
  rownames(frag_counts[[f]]) <- paste0(samples[f],"_",frag_counts[[f]]$CB) # add sample names to barcodes, as thats how they are stored in the object
}
total_fragments <- bind_rows(frag_counts)
merged$fragments <- total_fragments[colnames(merged), "frequency_count"]


merged <- FRiP(merged, 
               assay = "ATAC", 
               total.fragments = "fragments", 
               col.name = "FRiP"
)

Idents(merged) <- merged$JCT_condition
Open_RPC_WT <- AccessiblePeaks(merged, idents = "RPCs_WT")
length(Open_RPC_WT) # 152938

Open_RPC_KO <- AccessiblePeaks(merged, idents = "RPCs_cKO")
RPC_KO_lost <- as.data.frame(StringToGRanges(setdiff(Open_RPC_WT, Open_RPC_KO)))

write.table(RPC_KO_lost[,1:3], "./output/1-13-26/Joint/ATAC_Downstream/RPC_lost.bed", quote = F, row.names = F, col.names = F)

## QC Metrics: ATAC
median(merged$nCount_ATAC)
# 12644
median(merged$TSS.enrichment)
# 7.256977
median(merged$nucleosome_signal)
# 0.7715809

median(merged$FRiP, na.rm = T)
# 0.6532902

# * Add motif data
library(motifmatchr)
library(JASPAR2024)
library(TFBSTools)
library(RSQLite)
DefaultAssay(merged) <- "ATAC"

jaspar <- JASPAR2024()
sq24 <- RSQLite::dbConnect(RSQLite::SQLite(), db(jaspar))
motifs24 <- TFBSTools::getMatrixSet(sq24, list(tax_group = "vertebrates", all_versions = FALSE))
dbDisconnect(sq24)

merged <- AddMotifs(merged, genome = BSgenome.Mmusculus.UCSC.mm10, pfm = motifs24)

system("mkdir -p output/1-13-26/Joint/ATAC_Downstream/DARs")
#* Call LR DARs
plan("multisession", workers = 4)
options(future.globals.maxSize = 63 * 1024^3)
future::availableCores()
plan()

DARs <- FindAllMarkers(merged,
                       assay = "ATAC",
                       only.pos = TRUE,
                       test.use = 'LR',
                       latent.vars = 'nCount_ATAC',
                       min.pct = 0.01, # filtered to 0.05
                       logfc.threshold = 0.25 # filtered to 1
)
plan("sequential") # cluster 1_cmz 1:29

DARs <- DARs[,-1]
colnames(DARs)[6] <- "peak"
DARs <- DARs %>%
  separate(peak, into = c("chr", "start", "end"), sep = "-", remove = FALSE) %>%
  relocate(chr, start, end, .before = avg_log2FC)

write.csv(DARs, file =  "./output/1-13-26/Joint/ATAC_Downstream/DARs/2-1_DARs_LR.csv", row.names = FALSE, quote = F)

DARs_sig <- filter(DARs, DARs$pct.1 > 0.05 & DARs$p_val_adj < 0.05 & DARs$avg_log2FC > 1.0)
write.csv(DARs_sig, file =  "./output/1-13-26/Joint/ATAC_Downstream/DARs/2-1_DARs_sig_LR.csv", row.names = FALSE, quote = F)

# ko vs wt per cell type:
# run sequential (parallel doesnt work for FindMarkers for some reason)
Idents(merged) <- merged$JCT_condition
de_list <- lapply(levels(merged$joint_cell_type), function(cl) {
  message(paste0("Computing DARs for ", cl))
  mk <- FindMarkers(merged,
                    ident.1 = paste0(cl,"_cKO"),
                    ident.2 = paste0(cl,"_WT"), 
                    verbose = T,
                    assay = "ATAC",
                    test.use = 'LR',
                    latent.vars = 'nCount_ATAC',
                    min.pct = 0.05, # filtered to 0.05
                    logfc.threshold = 0.25 # filtered to 1
                    
  )
  mk <- mk[mk$p_val_adj < 0.05, ]
  mk$cluster <- cl
  mk$peak <- rownames(mk)
  mk
})

de_tbl <- do.call(rbind, de_list)
names(de_list) <- levels(merged$joint_cell_type)
write_xlsx(x = de_list, path = "./output/1-13-26/Joint/ATAC_Downstream/DARs/2-1_cluster_DARs_KOvsWT.xlsx")


DefaultAssay(merged) <- "ATAC"
#* chromVAR
merged <- RunChromVAR(
  object = merged,
  genome = BSgenome.Mmusculus.UCSC.mm10
)

# qsave(merged, file = "./data/RObjects/2-3_chromvar.qs", preset = "fast")
merged <- qread("./data/RObjects/2-3_chromvar.qs")

#* chromVAR activity and Footprinting of Marker Motifs
DefaultAssay(merged) <- "ATAC"
motif_names <- c("CTCF", # ctrl
                 "RAX","PAX6", "VSX2", # CMZ/RPCs
                 "SOX2", # RPCs
                 "ATOH7", # Neurogenic
                 "Crx", # Cones
                 "Ptf1A", "MEIS2", "PROX1", # Amacrine
                 "POU4F2", "Isl1", "EOMES" # RGCs
)
genes <- c("Ctcf", # ctrl
           "Rax","Pax6", "Vsx2", # CMZ/RPCs
           "Sox2", # RPCs
           "Atoh7", # Neurogenic
           "Crx", # Cones
           "Ptf1a", "Meis2", "Prox1", # Amacrine
           "Pou4f2", "Isl1", "Eomes" # RGCs
)

library(patchwork)
system("mkdir -p output/1-13-26/Joint/ATAC_Downstream/Motifs")

pdf("./output/1-13-26/Joint/ATAC_Downstream/Motifs/Motifs_split.pdf", width = 16, height = 8)
for (i in seq_along(motif_names)) {
  DefaultAssay(merged) <- "ATAC"
  motif_name <- motif_names[i]
  motif_id <- ConvertMotifID(merged, name = motif_name, assay = "ATAC")
  gene <- genes[i]
  
  DefaultAssay(merged) <- "chromvar"
  fp <- FeaturePlot(merged,
                    features = motif_id,
                    min.cutoff = 'q10',
                    max.cutoff = 'q90',
                    pt.size = 0.1,
                    reduction = "joint.umap",
                    split.by = "condition",
                    label = T, label.size = 4,
  ) + labs(title = paste0(motif_id, " - ", motif_name) )
  
  mp <- MotifPlot(merged,
                  assay = "ATAC",
                  motifs = motif_name
  )
  
  motif_vln <- VlnPlot(merged,
                       assay = "chromvar",
                       features = motif_id,
                       pt.size = 0,
                       split.by = "condition"
  ) +
    ylab("chromVAR Deviation") # + NoLegend()
  
  rna_vln <- VlnPlot(merged,
                     assay = "SCT",
                     features = gene,
                     pt.size = 0,
                     split.by = "condition"
  ) +
    ylab("RNA Expression") #+ NoLegend()
  
  print(fp | (mp / motif_vln / rna_vln) + plot_layout(heights = c(1, 2, 2)))
  DefaultAssay(merged) <- "ATAC"
  merged <- Footprint(
    object = merged,
    motif.name = motif_name,
    genome = BSgenome.Mmusculus.UCSC.mm10
  )
  
  print(fp)
  print(motif_vln | rna_vln)
  print(
    PlotFootprint(merged, features = motif_name, group.by = "condition", split.by = "joint_cell_type", label = F, show.expected = F) 
    
}

dev.off()

# Recall peaks by clusters and conditions
peaks <- CallPeaks(merged,
                   assay="ATAC",
                   group.by="JCT_condition",
                   macs2.path="/ihome/ialdiri/ahk42/miniconda3/envs/macs3/bin/macs3", # v3.0.3
                   effective.genome.size = 2650000000,
                   format = "BED",
                   additional.args = "--pvalue 1e-5"
)
saveRDS(peaks, "./data/RObjects/peaks/1-28_m3_peaks_cluster_condition.rds")


#* CoveragePlots of specific regions
genes <- c("Sox2", "Hes1", "Smarcc1", "Mybl1", "Myb", "Ano1", "Nrarp", "Ascl1", "Ascl1", "Cxcr4", "Neurog2")
upstream <- c(5000, 2500, 25000, 20000, 50000, 25000, 15000, 500000, 45000, 50000, 15000)
downstream <- c(2500, 5000, 25000, 5000, 10000, 25000, 5000, 25000, 10000, 50000, 15000)

bw <- list("SOX2 C&R"="/ix1/ialdiri/Abdullah/CR-ChIP/bamCovBW/SOX2/SOX2_S1_R1.bigWig")

pdf("./output/1-13-26/Joint/ATAC_Downstream/CoveragePlots_genes_links.pdf", width = 12, height = 8)
for (i in seq_along(genes)) {
  print(CoveragePlot(
    object = merged,
    region = genes[i],
    features = genes[i],
    ymax = "q95",
    group.by = "joint_cell_type",
    heights = c(10,0,1,0,2,1,0,3),
    show.bulk = F,
    bigwig = bw,
    extend.upstream = upstream[i],
    extend.downstream = downstream[i],
    expression.assay = "SCT"
  )
  )
}

dev.off()

# Find enriched motifs in top DARs (FinaAllMarkers DARs)
DARs <- read.csv("./output/1-13-26/Joint/ATAC_Downstream/DARs/2-1_DARs_sig_LR.csv")
DARs.sig <- DARs %>%
  filter(avg_log2FC > 1)
DARs.tbl <- split(DARs.sig, DARs.sig$cluster)

open_peaks <- AccessiblePeaks(merged)
enriched.motifs <- list()

for (cl in names(DARs.tbl)) {
 # match gc content in peak set (signac motif vignette)
 peaks_matched <- MatchRegionStats(meta.feature = merged[["ATAC"]]@meta.features[open_peaks,],
                                    query.feature = merged[["ATAC"]]@meta.features[DARs.tbl[[cl]][["peak"]],],
                                    n = 50000)

 enriched.motifs[[cl]] <- FindMotifs(merged,
                               features = DARs.tbl[[cl]][["peak"]],
                               background = peaks_matched
                                )
 enriched.motifs[[cl]]$cluster <- cl
}

enriched.motifs.sig <- lapply(enriched.motifs, function(x) x[x$p.adjust < 0.05, ])
write_xlsx(enriched.motifs.sig, "./output/1-13-26/Joint/ATAC_Downstream/Motifs/enriched_motifs_peaks_matched.xlsx")

enriched.motifs.sig.df <- bind_rows(enriched.motifs.sig, .id = "cluster")

motif_joinable <- enriched.motifs.sig.df %>% # LR DARs
  mutate(
    gene_clean = motif.name %>%
      str_remove("\\..*$") %>%   # remove everything after first dot
      str_to_lower() %>%         # make lowercase
      str_to_sentence()          # capitalize first letter only
  )
# Load in DEGs
DEGs <- read.csv('./output/1-13-26/Joint/RNA_Downstream/DEGs/joint_rna_cluster.markers.csv')

motifs_deg <- motif_joinable %>%
  inner_join(
    DEGs,
    by = c("gene_clean" = "gene", "cluster" = "cluster")
  )


t7_motifs <- motifs_deg %>%
  group_by(cluster) %>%
  top_n(7, avg_log2FC) %>%
  arrange(cluster, desc(fold.enrichment))

t5_motifs <- motifs_deg %>%
  arrange(cluster, desc(fold.enrichment)) %>%
  distinct(cluster, gene_clean, .keep_all = TRUE) %>%
  group_by(cluster) %>%
  top_n(5, fold.enrichment)

write.csv(t5_motifs, file = "./output/1-13-26/Joint/ATAC_Downstream/Motifs/t5_motifs_matched_rna.csv", quote = F, row.names = F)
t5_motifs_filt <- t5_motifs[,c(1,6,)]
write.csv(t5_motifs_filt, file = "./output/1-13-26/Joint/ATAC_Downstream/Motifs/t5_motifs_matched_rna_col_filt.csv", quote = F, row.names = F)

### chromvar motifs
DefaultAssay(merged) <- "chromvar"
motif.act <- FindAllMarkers(merged,
                            assay = "chromvar",
                            only.pos = TRUE,
                            mean.fxn = rowMeans,
                            fc.name = "avg_diff"
)


motif.act <- motif.act[motif.act$p_val_adj < 0.05, ]

colnames(motif.act)[7] <- "motif_id"
motif.act$gene <- ConvertMotifID(merged, id = motif.act$motif_id)
motif.act$gene <- str_to_title(motif.act$gene)

motif.act.sig <- motif.act %>%
  filter(avg_diff > .5) %>%
  group_by(cluster) %>%
  arrange(cluster, desc(avg_diff))

write.csv(motif.act.sig, "./output/1-13-26/Joint/ATAC_Downstream/Motifs/chromvar_motifs.csv", quote = F, row.names = F)
motif.act.sig <- read.csv("./output/1-13-26/Joint/ATAC_Downstream/Motifs/chromvar_motifs.csv")

# Merge with DEGs to also account for rna expression
DEGs <- read.csv('./output/1-13-26/Joint/RNA_Downstream/DEGs/joint_rna_cluster.markers.csv')
motif.rna <- left_join(x = motif.act.sig,
                       y = DEGs,
                       by = c("gene" = "gene", "cluster" = "cluster")
) 
motif.rna.na <- na.omit(motif.rna) 

motif.rna.na.cluster <- motif.rna.na %>%
  group_by(cluster) 
motif.rna.na.cluster <- motif.rna.na.cluster[,c(2,5:8,10:11,14)]
write.csv(motif.rna.na.cluster, "./output/1-13-26/Joint/ATAC_Downstream/Motifs/chromvar_motifs_rna_matched.csv", quote = F, row.names = F)

motif.rna.na.cluster$gene <- sub("\\.[0-9]+$", "", motif.rna.na.cluster$gene) # fix duplicate gene names

Idents(merged) <- merged$joint_cell_type

pdf("./output/1-13-26/Joint/ATAC_Downstream/Motifs/motif_rna_plots.pdf", width = 12, height = 12)
for (i in seq_len(nrow(motif.rna.na.cluster))) {
  DefaultAssay(merged) <- "SCT"
  rna_fp <- FeaturePlot(merged, 
                        features = motif.rna.na.cluster$gene[i], 
                        reduction = "joint.umap", 
                        label = T, repel = T
  )
  rna_vln <- VlnPlot(merged, 
                     features = motif.rna.na.cluster$gene[i], 
                     split.by = "condition", 
                     pt.size = 0
  )
  DefaultAssay(merged) <- "chromvar"
  motif_fp <- FeaturePlot(merged, 
                          features = motif.rna.na.cluster$motif_id[i],
                          reduction = "joint.umap", 
                          label = T, repel = T, 
                          min.cutoff = 'q10',
                          max.cutoff = 'q90'
  )
  motif_vln <- VlnPlot(merged, 
                       features = motif.rna.na.cluster$motif_id[i], 
                       split.by = "condition", 
                       pt.size = 0
  )
  
  print( (rna_fp | rna_vln) / (motif_fp | motif_vln))
}
dev.off()

### Find which motifs are lost/enriched upon the ko
DefaultAssay(merged) <- "chromvar"
Idents(merged) <- merged$JCT_condition
de_list <- lapply(levels(merged$joint_cell_type), function(cl) {
  mk <- FindMarkers(merged,
                    ident.1 = paste0(cl,"_cKO"),
                    ident.2 = paste0(cl,"_WT"), 
                    verbose = T,
                    assay = "chromvar",
                    mean.fxn = rowMeans,
                    fc.name = "avg_diff"
                    
  )
  mk <- mk[mk$p_val_adj < 0.05, ]
  mk$cluster <- cl
  mk$gene <- rownames(mk)
  mk
})

de_tbl <- do.call(rbind, de_list)
names(de_list) <- levels(merged$joint_cell_type)
write_xlsx(x = de_list, path = "./output/1-13-26/Joint/ATAC_Downstream/Motifs/enriched_motifs_clusters_KOvsWT.xlsx")


## Annotation PLot
library(ChIPseeker)
library(TxDb.Mmusculus.UCSC.mm10.knownGene)

DefaultAssay(merged) <- "ATAC"
# anno <- Annotation(merged)

# filtered out scaffolds
# peak.paths <- list.files("./output/1-13-26/Joint/ATAC_Downstream/cluster_peaks", pattern = ".primary.narrowPeak", full.names = T)
freq <- list()
Idents(merged) <- merged$JCT_condition

# for (peaks in peak.paths) {
for (cl in levels(merged$JCT_condition)) {
  # name <- sub("_peaks.narrowPeak$", "", basename(peaks) )
  # df.peaks <- read.table(peaks)
  # df.peaks <- df.peaks[,1:3]
  # colnames(df.peaks) <- c("chr", "start", "end")
  # gr <- makeGRangesFromDataFrame(df.peaks)
  gr <- StringToGRanges(AccessiblePeaks(merged, 
                                        idents = cl,
                                        min.cells = 35
  )
  )
  
  
  anno <- as.data.frame(annotatePeak(gr, tssRegion=c(-1000, 1000), TxDb = TxDb.Mmusculus.UCSC.mm10.knownGene) )
  anno$anno_simple <- sub("\\s*\\(.*$", "", anno$annotation)
  
  # anno$anno_simple[anno$anno_simple == "Downstream"] <- "Distal Intergenic"
  #anno$anno_simple[anno$anno_simple == "5' UTR"] <- "Exon"
  
  
  freq[[cl]] <- table(anno$anno_simple)
}

counts <- list()
for (cl in names(freq)) {
  c <- as.data.frame(freq[[cl]])
  colnames(c) <- c("type", "n")
  c$cluster <- cl
  counts[[cl]] <- c
}

counts_df <- do.call(rbind, counts)
# counts_df$cluster <- sub("KO", "cKO", counts_df$cluster) # from old naming scheme
# counts_df$cluster <- sub("_peaks.primary.narrowPeak", "", counts_df$cluster) # from old naming scheme
counts_df$cluster <- factor(counts_df$cluster, levels = levels(merged$JCT_condition))

# Check which 2 cats are not visible on the plot
counts_df_wide <- counts_df %>%
  pivot_wider(
    names_from = type,
    values_from = n)

library(scales)

#pdf("./output/1-13-26/Joint/ATAC_Downstream/3-16_Annotation_Bar_Graph_chipseeker.pdf", width = 16, height = 10)
pdf("./output/1-13-26/Joint/ATAC_Downstream/3-19_Annotation_Bar_Graph_AP_35.df", width = 16, height = 10)
ggplot(counts_df, aes(x = cluster, y = n, fill = type)) +
  geom_col() +
  scale_y_continuous(
    labels = label_number(scale = 1e-3),
    name = expression("# of peaks ("*10^3*")")
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(size = 16, angle = 45, hjust = 1),
    axis.title.x = element_text(size = 24,  face = "bold"),
    axis.title.y = element_text(size = 24, face = "bold"), 
    axis.text.y = element_text(size = 16), 
    
    legend.text = element_text(size = 12), 
    legend.title = element_text(size = 16, face = "bold")
  ) + scale_fill_viridis_d(option = "D")
dev.off()


### Create aggregate Sox2-bound atac region "feature"
#--------------- Bedtools commands -------------------------
# bedtools intersect -u -a scPeaks.bed -b SOX2_consensus.bed > SOX2_Occupied_scATAC.bed
# bedtools intersect -u -a scPeaks.bed -b  VSX2_peaks_9k_all.bed > VSX2_Occupied_scATAC_peaks.bed
# bedtools intersect -v -a VSX2_Occupied_scATAC.bed -b SOX2_Occupied_scATAC.bed > scATAC_VSX2_No_SOX2_peaks.bed
# bedtools intersect -v -a scPeaks.bed -b CTCF_E14.5_consensus_peaks.bed > scATAC_CTCF_peaks.bed
#-----------------------------------------------------------
DefaultAssay(merged) <- "ATAC"

s2.peaks <- read.table("./data/peaks/SOX2_Occupied_scATAC.bed", 
                       col.names = c("chr", "start", "end")
)
s2.peaks$peak <- paste0(s2.peaks$chr,"-",s2.peaks$start,"-",s2.peaks$end)

v2_u.peaks <- read.table("./data/peaks/scATAC_VSX2_No_SOX2_peaks.bed", 
                         col.names = c("chr", "start", "end")
)
v2_u.peaks$peak <- paste0(v2_u.peaks$chr,"-",v2_u.peaks$start,"-",v2_u.peaks$end)

merged <- AddChromatinModule(merged, 
                             features = list("SOX2-Bound-Regions" = s2.peaks$peak,
                                             "VSX2−Bound−Regions−No−SOX2" = v2_u.peaks$peak),
                             genome = BSgenome.Mmusculus.UCSC.mm10
)
## Split to wt and replot
merged <- SplitObject(merged, split.by = "condition")
merged <- merged[["WT"]]

pdf("./output/1-13-26/Joint/ATAC_Downstream/SOX2_Bound_Regions_Aggregate.pdf", width = 16, height = 8)
p1 <- FeaturePlot(merged, 
                  features = "SOX2-Bound-Regions",
                  reduction = "joint.umap",
                  label = F, 
                  max.cutoff = "q95", 
                  min.cutoff = "q5"
) + theme(legend.position = c(0.92, 0.1), 
          title = element_text(size = 25)) & NoAxes() 
p2 <- VlnPlot2(merged, 
               features = "SOX2-Bound-Regions",
               pt.alpha = 0.1, 
               cols = NULL, # null uses default seurat colors
               box = T, violin = T, 
               angle = 45,
               stat.method = "wilcox.test",
               comparisons = list(c(1,3), c(1,2), c(3,4), c(3,5), c(3,6), c(3,7), c(3,8)), 
               step.increase = 0.05
               
) & theme(axis.text.y.left = element_text(size = 12, face = "bold"), # exp lvls
          strip.text = element_text(size = 20, face = "bold"), # gene name: for no split
          legend.title = element_text(face = "bold"), 
          legend.text  = element_text(face = "bold"), 
          # strip.text.x  = element_text(size = 15, face = "bold"), # cluster labels: split,
          axis.text.x = element_text(size = 12, face = "bold") # cluster labels: no split
          
)
p3 <- FeaturePlot(merged,
                  features = "SOX2-Bound-Regions",
                  reduction = "joint.umap",
                  label = F,
                  split.by = "condition",
                  max.cutoff = "q95",
                  min.cutoff = "q5"
) + theme(legend.position = c(0.92, 0.1)) & NoAxes() &
  theme(title = element_text(size = 25),
        axis.title.y.right = element_text(size = 25)) # gene name on right

p4 <- VlnPlot2(merged,
               features = "SOX2-Bound-Regions",
               split.by = "condition",
               pt.alpha = 0.1,
               cols = NULL, # null uses default seurat colors
               box = T, violin = T,
               angle = 0,
               lab_fill = "condition",
               stat.method = "wilcox.test",
               comparisons = list(c(1,2)),
               hide.ns = F,
               label = "p.signif"

) & theme(axis.text.y.left = element_text(size = 12, face = "bold"), # exp lvls
          strip.text.y = element_text(size = 20, face = "bold"), # gene name
          legend.title = element_text(face = "bold"),
          legend.text  = element_text(face = "bold"),
          strip.text.x  = element_text(size = 15, face = "bold"), # cluster labels: split
)
print(p1 | p2)
print(p3)
print(p4)

dev.off()

pdf("./output/1-13-26/Joint/ATAC_Downstream/VSX2_Bound_No_SOX2_Regions_Aggregate_WT.pdf", width = 16, height = 8 )
p1 <- FeaturePlot(merged, 
                  features = "VSX2−Bound−Regions−No−SOX2",
                  reduction = "joint.umap",
                  label = F, 
                  max.cutoff = "q95", 
                  min.cutoff = "q5"
) + theme(legend.position = c(0.92, 0.1), 
          title = element_text(size = 25)) & NoAxes() 
p2 <- VlnPlot2(merged, 
               features = "VSX2−Bound−Regions−No−SOX2",
               pt.alpha = 0.1, 
               cols = NULL, # null uses default seurat colors
               box = T, violin = T, 
               angle = 45,
               stat.method = "wilcox.test",
               comparisons = list(c(1,3), c(1,2), c(3,4), c(3,5), c(3,6), c(3,7), c(3,8)), 
               step.increase = 0.05
               
) & theme(axis.text.y.left = element_text(size = 12, face = "bold"), # exp lvls
          strip.text = element_text(size = 20, face = "bold"), # gene name: for no split
          legend.title = element_text(face = "bold"), 
          legend.text  = element_text(face = "bold"), 
          # strip.text.x  = element_text(size = 15, face = "bold"), # cluster labels: split,
          axis.text.x = element_text(size = 12, face = "bold") # cluster labels: no split
          
)
p3 <- FeaturePlot(merged,
                  features = "VSX2−Bound−Regions−No−SOX2",
                  reduction = "joint.umap",
                  label = F,
                  split.by = "condition",
                  max.cutoff = "q95",
                  min.cutoff = "q5"
) + theme(legend.position = c(0.92, 0.1)) & NoAxes() &
  theme(title = element_text(size = 25),
        axis.title.y.right = element_text(size = 25)) # gene name on right

p4 <- VlnPlot2(merged,
               features = "VSX2−Bound−Regions−No−SOX2",
               split.by = "condition",
               pt.alpha = 0.1,
               cols = NULL, # null uses default seurat colors
               box = T, violin = T,
               angle = 0,
               lab_fill = "condition",
               stat.method = "wilcox.test",
               comparisons = list(c(1,2)),
               hide.ns = F,
               label = "p.signif"

) & theme(axis.text.y.left = element_text(size = 12, face = "bold"), # exp lvls
          strip.text.y = element_text(size = 20, face = "bold"), # gene name
          legend.title = element_text(face = "bold"),
          legend.text  = element_text(face = "bold"),
          strip.text.x  = element_text(size = 15, face = "bold"), # cluster labels: split
)
print(p1 | p2)
print(p3)
print(p4)
dev.off()

DefaultAssay(merged) <- "ATAC"


# qsave(merged, "./data/RObjects/2-25_AddChromatinModule.qs")
merged <- qread("./data/RObjects/2-25_AddChromatinModule.qs")
# Rerun w/ CTCF 

DefaultAssay(merged) <- "ATAC"

ctcf.peaks <- read.table("./data/peaks/scATAC_CTCF_peaks.bed", 
                         col.names = c("chr", "start", "end")
)
ctcf.peaks$peak <- paste0(ctcf.peaks$chr,"-",ctcf.peaks$start,"-",ctcf.peaks$end)

merged <- AddChromatinModule(merged, 
                             features = list("CTCF-Bound-Regions" = ctcf.peaks$peak),
                             genome = BSgenome.Mmusculus.UCSC.mm10
)

pdf("./output/1-13-26/Joint/ATAC_Downstream/CTCF_Bound_Regions_Aggregate.pdf", width = 16, height = 8)
p1 <- FeaturePlot(merged, 
                  features = "CTCF-Bound-Regions",
                  reduction = "joint.umap",
                  label = F, 
                  max.cutoff = "q95", 
                  min.cutoff = "q5"
) + theme(legend.position = c(0.92, 0.1), 
          title = element_text(size = 25)) & NoAxes() 
p2 <- VlnPlot2(merged, 
               features = "CTCF-Bound-Regions",
               pt.alpha = 0.1, 
               cols = NULL, # null uses default seurat colors
               box = T, violin = T, 
               angle = 45,
               stat.method = "wilcox.test",
               comparisons = list(c(1,3), c(1,2), c(3,4), c(3,5), c(3,6), c(3,7), c(3,8)), 
               step.increase = 0.05
               
) & theme(axis.text.y.left = element_text(size = 12, face = "bold"), # exp lvls
          strip.text = element_text(size = 20, face = "bold"), # gene name: for no split
          legend.title = element_text(face = "bold"), 
          legend.text  = element_text(face = "bold"), 
          # strip.text.x  = element_text(size = 15, face = "bold"), # cluster labels: split,
          axis.text.x = element_text(size = 12, face = "bold") # cluster labels: no split
          
)
p3 <- FeaturePlot(merged,
                  features = "CTCF-Bound-Regions",
                  reduction = "joint.umap",
                  label = F,
                  split.by = "condition",
                  max.cutoff = "q95",
                  min.cutoff = "q5"
) + theme(legend.position = c(0.92, 0.1)) & NoAxes() &
  theme(title = element_text(size = 25),
        axis.title.y.right = element_text(size = 25)) # gene name on right

p4 <- VlnPlot2(merged,
               features = "CTCF-Bound-Regions",
               split.by = "condition",
               pt.alpha = 0.1,
               cols = NULL, # null uses default seurat colors
               box = T, violin = T,
               angle = 0,
               lab_fill = "condition",
               stat.method = "wilcox.test",
               comparisons = list(c(1,2)),
               hide.ns = F,
               label = "p.signif"
               
) & theme(axis.text.y.left = element_text(size = 12, face = "bold"), # exp lvls
          strip.text.y = element_text(size = 20, face = "bold"), # gene name
          legend.title = element_text(face = "bold"),
          legend.text  = element_text(face = "bold"),
          strip.text.x  = element_text(size = 15, face = "bold"), # cluster labels: split
)
print(p1 | p2)
print(p3)
print(p4)
dev.off()





#* CoveragePlots of specific regions
genes <- c("Mybl1","Ascl1")
upstream <- c(20000, 45000)
downstream <- c(5000, 10000)

bw <- list("SOX2 C&R"="/ix1/ialdiri/Abdullah/CR-ChIP/bamCovBW/SOX2/SOX2_S1_R1.bigWig")
DefaultAssay(merged) <- "SCT"
Idents(merged) <- merged$JCT_condition
idents.sub <- c("CMZ_Like_1_WT", "CMZ_Like_1_cKO",
                "CMZ_Like_2_WT", "CMZ_Like_2_cKO",
                "RPCs_WT", "RPCs_cKO"
                )


DefaultAssay(merged) <- "ATAC"
pdf("./output/1-13-26/Joint/ATAC_Downstream/CoveragePlots/3-26_cvp.pdf", width = 12, height = 8)
for (i in seq_along(genes)) {
  print(CoveragePlot(
    object = merged,
    region = genes[i],
    features = genes[i],
    ymax = "q95",
    group.by = "JCT_condition",
    idents = idents.sub,
    heights = c(10,0,1,0,2,1,0,3),
    show.bulk = F,
    bigwig = bw,
    extend.upstream = upstream[i],
    extend.downstream = downstream[i],
    expression.assay = "SCT"
  )
  )
}
dev.off()












