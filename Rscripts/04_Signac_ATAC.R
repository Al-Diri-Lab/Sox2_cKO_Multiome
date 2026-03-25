library(Seurat)
library(Signac)
library(harmony)
library(dittoSeq)
library(dplyr)
library(openxlsx)
library(gridExtra)
library(qs)
library(stringr)
set.seed(1234) 

merged <- qread("./data/RObjects/1-13_RNA_removed_RH_1-30.qs")

system("mkdir -p output/1-13-26/ATAC")
# Normalize
DefaultAssay(merged) <- "ATAC"
merged <- FindTopFeatures(merged, min.cutoff = 'q0')  
merged <- RunTFIDF(merged, method = 1) 
merged <- RunSVD(merged, n = 50) 

p1 <- ElbowPlot(merged, ndims = 50, reduction="lsi")
p2 <- DepthCor(merged, n = 50)
pdf("./output/1-13-26/ATAC/Elbow_DepthCor.pdf", width = 12, height = 8)
p1
p2
dev.off()

# Initial ATAC clustering
merged <- RunUMAP(merged,
                  reduction = "lsi",
                  dims = 2:40,
                  reduction.name = "atac.umap",
                  reduction.key = "atacUMAP_")
pdf("./output/1-13-26/ATAC/UMAP_ATAC_batch.pdf", width = 8, height = 8)
DimPlot(merged, group.by = "condition", reduction = "atac.umap") 
DimPlot(merged, group.by = "sample_id", reduction = "atac.umap") 
dev.off()

pdf("./output/1-13-26/ATAC/UMAP_ATAC_batch_split.pdf", width = 12, height = 8)
DimPlot(merged, group.by = "condition", split.by = "condition", reduction = "atac.umap") 
DimPlot(merged, group.by = "sample_id", split.by = "sample_id", reduction = "atac.umap", ncol = 2) 
dev.off()


# Standard Harmony Int
merged <- RunHarmony(merged,
                     assay.use = "ATAC",
                     group.by.vars = "sample_id", 
                     dims.use = 2:30,
                     reduction = "lsi",
                     reduction.save = "harmony_ATAC",
                     project.dim = FALSE,
                     plot_convergence = FALSE)


merged <- RunUMAP(merged,
                  assay = "ATAC",
                  reduction = "harmony_ATAC",
                  dims = 1:ncol(Embeddings(merged,"harmony_ATAC")),
                  reduction.name = "atac.harmony.umap",
                  reduction.key = "atacHarmonyUMAP_")

# Plot integration 
pdf("./output/1-13-26/ATAC/UMAP_ATAC_Harmony.pdf", width = 8, height = 8)
DimPlot(merged, group.by = "condition", reduction = "atac.harmony.umap")
DimPlot(merged, group.by = "sample_id", reduction = "atac.harmony.umap")
dev.off()

pdf("./output/1-13-26/ATAC/UMAP_ATAC_Harmony_split.pdf", width = 12, height = 8)
DimPlot(merged, group.by = "condition", split.by = "condition", reduction = "atac.harmony.umap")
DimPlot(merged, group.by = "sample_id", split.by = "sample_id", reduction = "atac.harmony.umap")
dev.off()

# Cluster ATAC data
merged <- FindNeighbors(merged, 
                        1:ncol(Embeddings(merged,"harmony_ATAC")), 
                        reduction = "harmony_ATAC")
merged <- FindClusters(merged, 
                       resolution = 0.2, 
                       graph.name = "ATAC_snn")
merged$harmony_clusters_atac <- Idents(merged)  

# Plot integration with clusters
pdf("./output/1-13-26/ATAC/UMAP_ATAC_Harmony_clusters.pdf", width = 8, height = 8)
DimPlot(merged, group.by = "harmony_clusters_atac", reduction = "atac.harmony.umap", label = TRUE)
dev.off()

pdf("./output/1-13-26/ATAC/UMAP_ATAC_Harmony_clusters_split.pdf", width = 12, height = 8)
DimPlot(merged, group.by = "harmony_clusters_atac", split.by = "condition", reduction = "atac.harmony.umap", label = TRUE)
DimPlot(merged, group.by = "harmony_clusters_atac", split.by = "sample_id", reduction = "atac.harmony.umap", label = TRUE)
dev.off()

qsave(merged, file = "./data/RObjects/1-13_ATAC_dims30.qs", preset = "fast")



