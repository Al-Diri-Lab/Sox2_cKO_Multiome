# Load Libraries
library(Seurat)
library(Signac)
library(harmony)
library(dittoSeq)
library(dplyr)
library(openxlsx)
library(gridExtra)
library(qs)
set.seed(1234) 

# Load Data
merged <- readRDS(file = "./data/RObjects/12-17_Sox2_Multiome_QC_filt.rds")
DefaultAssay(merged) <- "RNA"


# Normal normalization workflow
merged <- NormalizeData(merged) %>%
  FindVariableFeatures(nfeatures = 3000) %>%
  ScaleData() %>%
  RunPCA(npcs = 50)

system("mkdir -p output/1-13-26/RNA/filtered/UMAPs")

pdf("./output/1-13-26/RNA/filtered/ElbowPlot.pdf")
ElbowPlot(merged, ndims = 50) # Start with 20 dims?
dev.off()

merged <- RunUMAP(merged,
                  reduction = "pca",
                  assay = "RNA",
                  dims = 1:50,
                  reduction.name = "rna.umap",
                  reduction.key = "rnaUMAP_"
) %>%
  FindNeighbors(dims = 1:50,
                reduction = "pca") %>%
  FindClusters(resolution = 0.2)

pdf("./output/1-13-26/RNA/filtered/UMAPs/UMAP_RNA_batch.pdf", width = 8, height = 8)
DimPlot(merged, group.by = "seurat_clusters", reduction = "rna.umap", label = T)
DimPlot(merged, group.by = "condition", reduction = "rna.umap")
DimPlot(merged, group.by = "sample_id", reduction = "rna.umap")
dev.off()

pdf("./output/1-13-26/RNA/filtered/UMAPs/UMAP_RNA_batch_split.pdf", width = 12, height = 10)
DimPlot(merged, split.by = "condition", group.by = "condition", reduction = "rna.umap")
DimPlot(merged, split.by = "sample_id", group.by = "sample_id", reduction = "rna.umap", ncol = 2)
dev.off()

merged <- RunHarmony(merged,
                     group.by.vars = "sample_id",
                     dims.use = 1:50,
                     reduction = "pca",
                     assay.use = "RNA",
                     project.dim = FALSE,
                     reduction.save = "harmony_RNA")
merged <- RunUMAP(merged,
                  reduction = "harmony_RNA",
                  assay = "RNA",
                  dims = 1:50,
                  reduction.name = "rna.harmony.umap")%>%
    FindNeighbors(dims = 1:50,
                  reduction = "harmony_RNA") %>%
    FindClusters(resolution = 0.2)

pdf("./output/1-13-26/RNA/filtered/UMAPs/UMAP_RNA_Harmony.pdf", width = 8, height = 8)
DimPlot(merged, reduction = "rna.harmony.umap", group.by = "seurat_clusters", label = T)
DimPlot(merged, group.by = "condition", reduction = "rna.harmony.umap")
DimPlot(merged, group.by = "sample_id", reduction = "rna.harmony.umap")
dev.off()

pdf("./output/1-13-26/RNA/filtered/UMAPs/UMAP_RNA_Harmony_split.pdf", width = 12, height = 8)
DimPlot(merged, split.by = "condition", group.by = "condition", reduction = "rna.harmony.umap")
DimPlot(merged, split.by = "sample_id", group.by = "sample_id", reduction = "rna.harmony.umap", ncol = 2)
dev.off()

### SCT 
merged <- SCTransform(merged,
                      method = "glmGamPoi",
                      vars.to.regress = "percent.mt",
) %>%
  RunPCA(reduction.name = "pca", npcs = 50)

system("mkdir -p output/1-13-26/SCT/filtered") 
pdf("./output/1-13-26/SCT/filtered/ElbowPlot.pdf")
ElbowPlot(object = merged, ndims = 50)
dev.off()

# Use all 50 dims pre subset
merged <- RunUMAP(merged, 
                  reduction = "pca",
                  assay = "SCT",
                  dims = 1:50, 
                  reduction.name = "sct.umap", 
                  reduction.key = "sctUMAP_") %>%
  FindNeighbors(dims = 1:50, 
                reduction = "pca") %>%
  FindClusters(resolution = 0.2)

# Plot SCT batch UMAPs
system("mkdir -p output/1-13-26/SCT/filtered/UMAPs") 
pdf("./output/1-13-26/SCT/filtered/UMAPs/UMAP_SCT_batch.pdf", width = 8, height = 8)
DimPlot(merged, reduction = "sct.umap", group.by = "seurat_clusters", label = T)
DimPlot(merged, group.by = "condition", reduction = "sct.umap")
DimPlot(merged, group.by = "sample_id", reduction = "sct.umap")
dev.off()

pdf("./output/1-13-26/SCT/filtered/UMAPs/UMAP_SCT_batch_split.pdf", width = 12, height = 8)
DimPlot(merged, split.by = "condition", reduction = "sct.umap")
DimPlot(merged, split.by = "sample_id", reduction = "sct.umap", ncol = 2)
dev.off()

# Harmony Int - Normal Harmony API
merged <- RunHarmony(merged,
                     group.by.vars = "sample_id",
                     dims.use = 1:50,
                     reduction = "pca",
                     assay.use = "SCT",
                     project.dim = FALSE,
                     reduction.save = "harmony_SCT")
merged <- RunUMAP(merged,
                  reduction = "harmony_SCT",
                  assay = "SCT",
                  dims = 1:50,
                  reduction.name = "sct.harmony.umap",
                  reduction.key = "sctHarmonyUMAP_") %>%
    FindNeighbors(dims = 1:50,
                  reduction = "harmony_SCT") %>%
    FindClusters(resolution = 0.2)

pdf("./output/1-13-26/SCT/filtered/UMAPs/UMAP_SCT_Harmony.pdf", width = 8, height = 8)
DimPlot(merged, reduction = "sct.harmony.umap", group.by = "seurat_clusters", label = T)
DimPlot(merged, group.by = "condition", reduction = "sct.harmony.umap")
DimPlot(merged, group.by = "sample_id", reduction = "sct.harmony.umap")
dev.off()

pdf("./output/1-13-26/SCT/filtered/UMAPs/UMAP_SCT_Harmony_split.pdf", width = 12, height = 8)
DimPlot(merged, split.by = "condition", reduction = "sct.harmony.umap")
DimPlot(merged, split.by = "sample_id", reduction = "sct.harmony.umap", ncol = 2)
dev.off()

merged$sct_harmony_clusters <- Idents(merged)  

# Cluster Annotation
source("library/ScoreClusters.R") # Annotation Function
# seurat obj, reduction, idents, path
ScoreClusters(merged, 
              filename ="./output/1-13-26/SCT/filtered/cluster_scores.pdf",
              reduction_method = "sct.harmony.umap",
              clusters = "sct_harmony_clusters"
)

merged <- RenameIdents(merged,
                       "11" = "Remove",
                       "12" = "Remove",
                       "9" = "Remove",
                       "10" = "Remove"
) 

merged$cell_type <- Idents(merged)

pdf("./output/1-13-26/SCT/filtered/UMAPs/UMAP_SCT_Harmony_clusters_remove.pdf", width = 8, height = 8)
DimPlot(merged, group.by = "cell_type", reduction = "sct.harmony.umap", label = T, repel = T, label.box = T)
dev.off()

# qsave(merged, file = "./data/RObjects/1-13_RNA_filtered.qs", preset = "fast")
merged <- qread("./data/RObjects/1-13_RNA_filtered.qs")

merged <- subset(merged, cell_type != 'Remove')
#! Rerun SCT workflow with subset

DefaultAssay(merged) <- "RNA"
merged <- SCTransform(merged,
                      method = "glmGamPoi",
                      vars.to.regress = "percent.mt"
) %>% 
  RunPCA(reduction.name = "pca", npcs = 50)

system("mkdir -p ./output/1-13-26/SCT/removed")

pdf("./output/1-13-26/SCT/removed/ElbowPlot.pdf")
ElbowPlot(object = merged, ndims = 50)
dev.off()

merged <- RunUMAP(merged, 
                  reduction = "pca",
                  assay = "SCT",
                  dims = 1:30, 
                  reduction.name = "sct.umap", 
                  reduction.key = "sctUMAP_") %>%
  FindNeighbors(dims = 1:30, 
                reduction = "pca") %>%
  FindClusters(resolution = 0.2)

# New dir for plots with remaining cells
system("mkdir -p ./output/1-13-26/SCT/removed/UMAPs")

pdf("./output/1-13-26/SCT/removed/UMAPs/UMAP_SCT_batch.pdf", width = 8, height = 8)
DimPlot(merged, group.by = "seurat_clusters", reduction = "sct.umap")
DimPlot(merged, group.by = "condition", reduction = "sct.umap")
DimPlot(merged, group.by = "sample_id", reduction = "sct.umap")
dev.off()

# Run Harmony Integration and Rerun UMAP
merged <- RunHarmony(merged,
                     group.by.vars = "sample_id",
                     # dims.use = 1:30,
                     reduction = "pca",
                     assay.use = "SCT",
                     project.dim = FALSE,
                     reduction.save = "harmony_SCT")

merged <- RunUMAP(merged,
                  reduction = "harmony_SCT",
                  assay = "SCT",
                  dims = 1:20,
                  reduction.name = "sct.harmony.umap",
                  reduction.key = "sctHarmonyUMAP_") %>%
    FindNeighbors(dims = 1:20,
                  reduction = "harmony_SCT") %>%
    FindClusters(resolution = 0.2)
DimPlot(merged, group.by = "sample_id", reduction = "sct.harmony.umap")

pdf("./output/1-13-26/SCT/removed/UMAPs/UMAP_SCT_Harmony.pdf", width = 8, height = 8)
DimPlot(merged, group.by = "seurat_clusters", reduction = "sct.harmony.umap", label = T)
DimPlot(merged, group.by = "condition", reduction = "sct.harmony.umap")
DimPlot(merged, group.by = "sample_id", reduction = "sct.harmony.umap")
dev.off()

pdf("./output/1-13-26/SCT/removed/UMAPs/UMAP_SCT_Harmony_split.pdf", width = 12, height = 8)
DimPlot(merged, group.by = "condition", split.by = "condition", reduction = "sct.harmony.umap")
DimPlot(merged, group.by = "sample_id",split.by = "sample_id", reduction = "sct.harmony.umap", ncol=2)
dev.off()
FeaturePlot(merged, features = "percent.mt",  reduction = "sct.harmony.umap", label = TRUE)


merged$sct_harmony_clusters <- Idents(merged)  

# Cluster Annotation
source("library/ScoreClusters.R") # Annotation Function
seurat obj, reduction, idents, path
ScoreClusters(merged,
              filename ="./output/1-13-26/SCT/removed/cluster_scores.pdf",
              reduction_method = "sct.harmony.umap",
              clusters = "sct_harmony_clusters"
)

qsave(merged, file = "./data/RObjects/1-13_RNA_removed_RH_1-30.qs", preset = "fast")
