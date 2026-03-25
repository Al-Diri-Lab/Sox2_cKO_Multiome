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
merged <- qread("./data/RObjects/1-13_ATAC_dims30.qs")
DefaultAssay(merged) <- "SCT"

# Generate Joint UMAP
merged <- FindMultiModalNeighbors(merged,
                                  reduction.list = list("harmony_SCT", "harmony_ATAC"),
                                  dims.list = list(1:ncol(Embeddings(merged,"harmony_SCT")),
                                                   1:ncol(Embeddings(merged,"harmony_ATAC"))),
                                  modality.weight.name = c("RNA.weight","ATAC.weight"),
                                  verbose = T)

merged <- RunUMAP(merged, 
                  assay = "SCT",
                  reduction.name = "joint.umap",
                  reduction.key = "jointUMAP_",
                  nn.name = "weighted.nn") %>%
  FindClusters(graph.name = "wsnn", 
               resolution = 0.2)

merged$harmony_joint <- Idents(merged)

# Plot UMAP
system("mkdir -p output/1-13-26/Joint/UMAPs")

pdf("./output/1-13-26/Joint/UMAPs/UMAP_Joint.pdf", width = 8, height = 8)
DimPlot(merged, group.by = "harmony_joint", reduction = "joint.umap", label = T, label.box = T, repel = T)
DimPlot(merged, group.by = "condition", reduction = "joint.umap")
DimPlot(merged, group.by = "sample_id", reduction = "joint.umap")
dev.off()

pdf("./output/1-13-26/Joint/UMAPs/UMAP_Joint_split.pdf", width = 12, height = 8)
DimPlot(merged, group.by = "harmony_joint", split.by = "condition", reduction = "joint.umap", label = T, label.box = T, repel = T)
DimPlot(merged, group.by = "harmony_joint", split.by = "sample_id", reduction = "joint.umap", label = T, repel = T, ncol = 2)
dev.off()

qsave(merged, file = "./data/RObjects/1-13_joint_preanno.qs", preset = "fast")

FeaturePlot(merged, features = "percent.mt",  reduction = "joint.umap", label = T)
# Annotate cells with markers and scores
merged <- PrepSCTFindMarkers(merged, assay = "SCT", verbose = TRUE)
cluster.markers <- FindAllMarkers(merged,
                                  assay = "SCT",
                                  group.by = "harmony_joint",
                                  only.pos = TRUE,
                                  min.pct = 0.05,
                                  logfc.threshold = 1.0
) %>%
  filter(p_val_adj < 0.05) %>%
  arrange(cluster, desc(avg_log2FC))

write.csv(cluster.markers, file = "./output/1-13-26/Joint/harmony_cluster_markers.csv", quote = F, row.names = F)
# Score joint clusters
DefaultAssay(merged) <- "SCT"
source("library/ScoreClusters.R") # Annotation Function
# seurat obj, reduction, idents, path
ScoreClusters(merged, 
              filename ="./output/1-13-26/Joint/cluster_scores.pdf",
              reduction_method = "joint.umap",
              clusters = "harmony_joint"
)


# Annotate Cells
merged <- RenameIdents(merged,
                       "0" = "RPCs",
                       "1" = "CMZ_Like_2",
                       "2" = "CMZ_Like_1",
                       "3" = "Late_RGCs",
                       "4" = "Neurogenic",
                       "5" = "Cones",
                       "6" = "Amacrine",
                       "7" = "Early_RGCs",
                       "8" = "Late_RGCs"
                       )

# Save as a factor for plotting
merged$joint_cell_type <- factor(Idents(merged), 
                                 levels = c(
                                   "CMZ_Like_1",
                                   "CMZ_Like_2",
                                   "RPCs",
                                   "Neurogenic",
                                   "Cones",
                                   "Amacrine",
                                   "Early_RGCs",
                                   "Late_RGCs"
                                 ))
DimPlot(merged, group.by = "joint_cell_type", reduction = "joint.umap", label = T)

pdf("./output/1-13-26/Joint/UMAPs/UMAP_Joint_cluster_annotated.pdf", width = 8, height = 8)
DimPlot(merged, reduction = "joint.umap", group.by = "joint_cell_type", label = T, repel = T, label.size = 4)
DimPlot(merged, reduction = "joint.umap", group.by = "joint_cell_type", label = T, repel = T, label.size = 6)

DimPlot(merged, reduction = "joint.umap", group.by = "joint_cell_type", label = T, repel = T, label.size = 4, label.box = T)
DimPlot(merged, reduction = "joint.umap", group.by = "joint_cell_type", label = T, repel = T, label.size = 6, label.box = T)

DimPlot(merged, reduction = "joint.umap", group.by = "joint_cell_type", label = T, repel = T, label.size = 4,  label.box = T) + DarkTheme()
DimPlot(merged, reduction = "joint.umap", group.by = "joint_cell_type", label = T, repel = T, label.size = 6,  label.box = T) + DarkTheme()
dev.off() 


pdf("./output/1-13-26/Joint/UMAPs/UMAP_Joint_cluster_annotated_split.pdf", width = 12, height = 8)
DimPlot(merged, reduction = "joint.umap", group.by = "joint_cell_type", split.by = "condition", label = T, repel = T, label.size = 4)
DimPlot(merged, reduction = "joint.umap", group.by = "joint_cell_type", split.by = "condition", label = T, repel = T, label.size = 6)

DimPlot(merged, reduction = "joint.umap", group.by = "joint_cell_type", split.by = "condition", label = T, repel = T, label.size = 4, label.box = T)
DimPlot(merged, reduction = "joint.umap", group.by = "joint_cell_type", split.by = "condition", label = T, repel = T, label.size = 6, label.box = T)

DimPlot(merged, reduction = "joint.umap", group.by = "joint_cell_type", split.by = "sample_id", label = T, ncol = 2)
DimPlot(merged, reduction = "joint.umap", group.by = "joint_cell_type", split.by = "sample_id", label = T, ncol = 2, label.size = 6)

DimPlot(merged, reduction = "joint.umap", group.by = "joint_cell_type", split.by = "sample_id", label = T, ncol = 2, label.box = T)
DimPlot(merged, reduction = "joint.umap", group.by = "joint_cell_type", split.by = "sample_id", label = T, ncol = 2, label.size = 6, label.box = T)
dev.off() 

# qsave(merged, file = "./data/RObjects/1-13_Bi-Modal.qs", preset = "fast")
qsave(merged, file = "./data/RObjects/1-29_Bi-Modal.qs", preset = "fast")

