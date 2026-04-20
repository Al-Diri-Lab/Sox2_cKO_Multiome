library(Seurat)
library(Signac)
library(harmony)
library(dittoSeq)
library(dplyr)
library(writexl)
library(gridExtra)
library(stringr)
library(qs)
library(DESeq2)
library(RColorBrewer)
library(SeuratExtend)
library(patchwork)
set.seed(1234) 

# Load Data
# merged <- qread("./data/RObjects/1-13_Bi-Modal.qs")
merged <- qread("./data/RObjects/2-25_AddChromatinModule.qs") 


#### QC Metrics
table(merged$sample_id)
# WT1  WT2  KO1  KO2 
# 7399 6411 7102 5681
median(merged$nCount_RNA)
# 6838
median(merged$nFeature_RNA)
# 2987
median(merged$percent.mt)
# 1.606128

DefaultAssay(merged) <- "SCT"
# RNA Plots w/ Joint Clusters
system("mkdir -p ./output/1-13-26/Joint/RNA_Downstream/DEGs")
merged <- PrepSCTFindMarkers(merged, assay = "SCT", verbose = TRUE)
Idents(merged) <- merged$joint_cell_type
cluster.markers <- FindAllMarkers(merged,
                              assay = "SCT",
                              group.by = "joint_cell_type",
                              only.pos = TRUE,
                              min.pct = 0.25,
                              logfc.threshold = 0.25
                              )

Idents(merged) <- merged$condition
pb.markers <- FindMarkers(merged,
                  ident.1 = "Sox2 cKO", 
                  ident.2 = "WT", 
                  verbose = T,
                  logfc.threshold = 0.25,
                  min.pct = 0.05
                  )
                  

cluster.markers <- cluster.markers[cluster.markers$p_val_adj < 0.05, ]
pb.markers <- pb.markers[pb.markers$p_val_adj < 0.05, ]
write.csv(cluster.markers,
          file = './output/1-13-26/Joint/RNA_Downstream/DEGs/joint_rna_cluster.markers.csv',
          quote = F)
write.csv(pb.markers,
          file = './output/1-13-26/Joint/RNA_Downstream/DEGs/KOvsWT_markers.csv',
          quote = F)
# Comparison of cell clusters between conditions


merged$JCT_condition <- paste0(merged$joint_cell_type, "_", merged$condition)
Idents(merged) <- merged$JCT_condition
merged$JCT_condition <- factor(Idents(merged), 
                                 levels = c(
                                   "CMZ_Like_1_WT","CMZ_Like_1_cKO",
                                   "CMZ_Like_2_WT","CMZ_Like_2_cKO",
                                   "RPCs_WT","RPCs_cKO",
                                   "Neurogenic_WT","Neurogenic_cKO",
                                   "Cones_WT","Cones_cKO",
                                   "Amacrine_WT","Amacrine_cKO",
                                   "Early_RGCs_WT","Early_RGCs_cKO",
                                   "Late_RGCs_WT", "Late_RGCs_cKO"
                                 ))
Idents(merged) <- merged$JCT_condition
de_list <- lapply(levels(merged$joint_cell_type), function(cl) {
  mk <- FindMarkers(merged,
                    ident.1 = paste0(cl,"_cKO"),
                    ident.2 = paste0(cl,"_WT"), 
                    verbose = T,
                    logfc.threshold = 0.25,
                    min.pct = 0.05

  )
  mk <- mk[mk$p_val_adj < 0.05, ]
  mk$cluster <- cl
  mk$gene <- rownames(mk)
  mk
})

de_tbl <- do.call(rbind, de_list)
names(de_list) <- levels(merged$joint_cell_type)
write_xlsx(x = de_list, path = "./output/1-13-26/Joint/RNA_Downstream/DEGs/clusters_KOvsWT.xlsx")

t5_markers <- cluster.markers %>%
  group_by(cluster) %>%
  top_n(5, avg_log2FC) %>%
  arrange(cluster, desc(avg_log2FC))

t100_markers <- cluster.markers %>%
  group_by(cluster) %>%
  top_n(100, avg_log2FC) %>%
  arrange(cluster, desc(avg_log2FC))

genes <- t5_markers$gene
pdf("./output/1-13-26/Joint/RNA_Downstream/Top5_clusterMarkers_FP_VlnP.pdf", width = 16, height = 8)
for (g in genes) {
  Idents(merged) <- merged$joint_cell_type
  p1 <- FeaturePlot(merged, 
                    feature = g,
                    reduction = "joint.umap", 
                    label = T, 
                    repel = T, 
                    label.size = 6
  ) 
  p2 <- VlnPlot(merged,
                feature = g,
                split.by = "condition"
  )
  Idents(merged) <- merged$JCT_condition
  p3 <- FeaturePlot(merged, 
                    feature = g,
                    reduction = "joint.umap", 
                    label = T, 
                    repel = T,
                    split.by = "condition",
                    label.size = 6
  )
  print(p1 | p2)
  print(p3) 
}
dev.off()

# Dotplot
pdf("./output/1-13-26/Joint/RNA_Downstream/T5_Dotplot.pdf", width = 12, height = 8)
DotPlot(merged, features = t5_markers$gene,, group.by = "joint_cell_type", cluster.idents = F, scale.max = 100) +
  RotatedAxis()
dev.off()

# Heatmap
pdf("./output/1-13-26/Joint/RNA_Downstream/Heatmap_clusters_top100.pdf", width = 12, height = 8)
DoHeatmap(merged, features = t100_markers$gene,  group.by = "joint_cell_type", label = F) + NoAxes()
dev.off()

## Now redo w/ the top5 genes of each cluster in the wt/ko comparison (most - FC/most lost)

t5_markers <- de_tbl %>%
  group_by(cluster) %>%
  slice_min(order_by = avg_log2FC, n = 5) %>%
  arrange(cluster, avg_log2FC)

t100_markers <- de_tbl %>%
  group_by(cluster) %>%
  slice_min(order_by = avg_log2FC, n = 100) %>%
  arrange(cluster, avg_log2FC)

genes <- t5_markers$gene
pdf("./output/1-13-26/Joint/RNA_Downstream/Top5_clusterMarkers_condition_FP_VlnP.pdf", width = 16, height = 8)
for (g in genes) {
  Idents(merged) <- merged$joint_cell_type
  p1 <- FeaturePlot(merged, 
                    feature = g,
                    reduction = "joint.umap", 
                    label = T, repel = T, label.size = 6
  )
  p2 <- VlnPlot(merged,
                feature = g,
                split.by = "condition"
  )
  Idents(merged) <- merged$JCT_condition
  p3 <- FeaturePlot(merged,
                    feature = g,
                    reduction = "joint.umap", 
                    label = T, repel = T, split.by = "condition", label.size = 6
  )
  print(p1 | p2)
  print(p3) 
}
dev.off()

# Dotplot
pdf("./output/1-13-26/Joint/RNA_Downstream/T5_Dotplot_clusterCondition.pdf", width = 12, height = 8)
DotPlot(merged, features = unique(t5_markers$gene), group.by = "JCT_condition", cluster.idents = F, scale.max = 100) +
  RotatedAxis()
dev.off()

# Heatmap
pdf("./output/1-13-26/Joint/RNA_Downstream/Heatmap_top100_cluster_condition.pdf", width = 12, height = 8)
DoHeatmap(merged, features = unique(t100_markers$gene),  group.by = "JCT_condition", label = F) + NoAxes()
dev.off()

# Bar Plot - Style 1
prop_df_con <- merged@meta.data %>%
  group_by(condition, joint_cell_type) %>%
  summarise(cell_count = n()) %>%
  group_by(condition) %>%
  mutate(proportion = cell_count / sum(cell_count))

prop_df_sam <- merged@meta.data %>%
  group_by(sample_id, joint_cell_type) %>%
  summarise(cell_count = n()) %>%
  group_by(sample_id) %>%
  mutate(proportion = cell_count / sum(cell_count))


# Original Bar plot
pdf("./output/1-13-26/Joint/RNA_Downstream/Cell_proportions_bargraph.pdf", width = 10, height = 12)
ggplot(prop_df_con, aes(x = condition, y = proportion, fill = joint_cell_type)) +
  geom_bar(stat = "identity", position = "fill", color = "black", size = 0.3) +
  geom_text(
    # data = subset(prop_df_con, proportion > 0.05),  # Only label if >3%
    aes(label = scales::percent(proportion, accuracy = 1)),
    position = position_fill(vjust = 0.5),
    size = 7,
    color = "white"
  ) +
  ylab("") + xlab("") +
  ggtitle("Cell Proportions in Clusters: By Condition") +  # <- Title added here
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 20, color = "black"),
    axis.text.y = element_text(angle = 0, hjust = 1, size = 20, color = "black"),
    legend.title = element_blank(),
    legend.text = element_text(size = 14),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 25)  # Center and bold the title
  ) +
  guides(
    fill = guide_legend(
      keyheight = unit(1, "cm"),
      keywidth  = unit(1, "cm")
    )
  )
# By smaple
ggplot(prop_df_sam, aes(x = sample_id, y = proportion, fill = joint_cell_type)) +
geom_bar(stat = "identity", position = "fill", color = "black", size = 0.3) +
  geom_text(
    #data = subset(prop_df_sam, proportion > 0.05),  # Only label if >6%
    aes(label = scales::percent(proportion, accuracy = 1)),
    position = position_fill(vjust = 0.5),
    size = 7,
    color = "white"
  ) +
  ylab("") + xlab("") +
  ggtitle("Cell Proportions in Clusters: By Sample") +  # <- Title added here
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 20, color = "black"),
    axis.text.y = element_text(angle = 0, hjust = 1, size = 20, color = "black"),
    legend.title = element_blank(),
    legend.text = element_text(size = 14),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 25)  # Center and bold the title
  ) +
  guides(
    fill = guide_legend(
      keyheight = unit(1, "cm"),
      keywidth  = unit(1, "cm")
    )
  )
dev.off()

write.csv(prop_df_sam, file = "./output/1-13-26/Joint/RNA_Downstream/cell_proportions_by_sample.csv", quote = F, row.names = F)
write.csv(prop_df_con, file = "./output/1-13-26/Joint/RNA_Downstream/cell_proportions_by_condition.csv", quote = F, row.names = F)


# Bar plot - Style 2
library(scales)

plot_df_con <- prop_df_con %>%
  ungroup() %>%
  mutate(percent = proportion * 100) %>%
  mutate(joint_cell_type = factor(joint_cell_type,
                                  levels = unique(joint_cell_type)))
plot_df_sam <- prop_df_sam %>%
  ungroup() %>%
  mutate(percent = proportion * 100) %>%
  mutate(joint_cell_type = factor(joint_cell_type,
                                  levels = unique(joint_cell_type)))

pdf("./output/1-13-26/Joint/RNA_Downstream/CellProp_bargraph_Fig1C.pdf", width = 12, height = 8)
ggplot(plot_df_con,
       aes(x = joint_cell_type,
           y = percent,
           fill = condition)) +
  geom_col(position = position_dodge(width = 0.8),
           width    = 0.7,
           color    = "black") +       # border around bars
  geom_text(aes(label = sprintf("%.1f%%", percent)),
            position = position_dodge(width = 0.8),
            vjust    = -0.3,
            size     = 3) +           # labels above each bar

  geom_text(aes(label = cell_count),
            position = position_dodge(width = 0.8),
            vjust = -2,       # push it higher than the percent
            angle = 0,         # angle the text
            size = 3,
            color = "black") +

  scale_y_continuous(
    name   = "% of cells (per condition)",
    expand = expansion(mult = c(0, 0.1))
  ) +
  scale_fill_manual(
    values = c(WT = "#1f78b4", KO = "#e31a1c"),
    name   = NULL
  ) +
  labs(
    title = "Cell Proportions in Joint Clusters",
    x     = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title      = element_text(hjust = 0.5, face = "bold"),
    axis.text.x     = element_text(angle = 45, hjust = 1),
    legend.position = "top"
  )

ggplot(plot_df_sam,
       aes(x = joint_cell_type,
           y = percent,
           fill = sample_id)) +
  geom_col(position = position_dodge(width = 0.8),
           width    = 0.7,
           color    = "black") +       # border around bars
  geom_text(aes(label = sprintf("%.1f%%", percent)),
            position = position_dodge(width = 0.8),
            vjust    = -0.3,
            size     = 3) +           # labels above each bar
  
  geom_text(aes(label = cell_count),
            position = position_dodge(width = 0.8),
            vjust = -2,       # push it higher than the percent
            angle = 0,         # angle the text
            size = 3,
            color = "black") +
  
  scale_y_continuous(
    name   = "% of cells (per sample)",
    expand = expansion(mult = c(0, 0.1))
  ) +
  scale_fill_manual(
    values = c(WT1 = "#1f78b4", KO1 = "#e31a1c", WT2 = "#1f78b4", KO2 = "#e31a1c"),
    name   = NULL
  ) +
  labs(
    title = "Cell Proportions in Joint Clusters by sample",
    x     = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title      = element_text(hjust = 0.5, face = "bold"),
    axis.text.x     = element_text(angle = 45, hjust = 1),
    legend.position = "top"
  )
dev.off()

# Cell Cycle

# Load cell cycle genes - change to mice format
s.genes <- str_to_title(cc.genes.updated.2019$s.genes)
g2m.genes <- str_to_title(cc.genes.updated.2019$g2m.genes)

DefaultAssay(merged) <- "SCT"
merged <- CellCycleScoring(
  object = merged,
  s.features = s.genes,
  g2m.features = g2m.genes,
)
system("mkdir -p ./output/1-13-26/Joint/RNA_Downstream/CellCycle")

pdf("./output/1-13-26/Joint/RNA_Downstream/CellCycle/UMAP_Joint_CC.pdf", width = 8, height = 8)
DimPlot(merged, group.by = "Phase", reduction = "joint.umap") +
  ggtitle("Cell Cycle Phase UMAP") 
dev.off()

pdf("./output/1-13-26/Joint/RNA_Downstream/CellCycle/UMAP_Joint_CC_split.pdf", width = 16, height = 8)
DimPlot(merged, group.by = "Phase", reduction = "joint.umap", split.by = "condition") +
  ggtitle("Cell Cycle Phase - Split By Condition") 
dev.off()

pdf("./output/1-13-26/Joint/RNA_Downstream/CellCycle/UMAP_Joint_CC_split_phase.pdf", width = 24, height = 8)
DimPlot(merged, group.by = "joint_cell_type", split.by = "Phase", reduction = "joint.umap") + 
  ggtitle("Cell Cycle Phase - Split By Phase") 
dev.off()

 VlnPlot(merged, features = c("S.Score", "G2M.Score"), group.by = "joint_cell_type", pt.size = 0.1)

pdf("./output/1-13-26/Joint/RNA_Downstream/CellCycle/FP_Joint_CC.pdf", width = 16, height = 8)
FeaturePlot(
  object = merged,
  features = c("S.Score", "G2M.Score"),
  reduction = "joint.umap",
  min.cutoff = "q1" , max.cutoff = "q99",
  pt.size = 0.5
)
dev.off()

df_pie <- merged@meta.data %>%
  dplyr::count(condition, Phase) %>%
  dplyr::group_by(condition) %>%
  dplyr::mutate(freq = n / sum(n))

pdf(file = "./output/1-13-26/Joint/RNA_Downstream/CellCycle/PieChart_CC.pdf", width = 12, height = 8)
ggplot(df_pie, aes(x = "", y = freq, fill = Phase)) +
  geom_col(width = 1, color = "white") +
  geom_text(aes(label = scales::percent(freq, accuracy = 1)),
            position = position_stack(vjust = 0.5),
            size = 5) +
  coord_polar(theta = "y") +
  facet_wrap(~ condition) +
  theme_void() +
  theme(
    strip.text          = element_text(size = 16, face = "bold"),
    legend.title        = element_text(size = 14),
    legend.text         = element_text(size = 12),
    plot.title          = element_text(size = 18, face = "bold", hjust = 0.5),
    plot.title.position = "plot",      # ensures it spans the full plot area
    plot.margin         = margin(10, 10, 10, 10)  # add some breathing room
  ) +
  scale_fill_manual(values = c(
    G1  = "#F8766D",
    G2M = "#00BA38",
    S   = "#619CFF"
  )) +
  labs(
    fill  = "Phase"
  )
dev.off()

# qsave(merged, file = "./data/RObjects/1-13_CellCycle.qs", preset = "fast")
merged <- qread("./data/RObjects/1-13_CellCycle.qs")
# Joint Psuedotime

library(SeuratWrappers)
library(monocle3)

DefaultAssay(merged) <- "SCT"
system("mkdir -p ./output/1-13-26/Joint/RNA_Downstream/Psuedotime/WT")

merged <- SplitObject(merged, split.by = "condition")
merged <- merged[["WT"]]

cds <- as.cell_data_set(merged)
reducedDims(cds)$UMAP <- merged@reductions$joint.umap@cell.embeddings
colData(cds)$cell_type <- merged@meta.data[rownames(colData(cds)), "joint_cell_type"]

cds <- cluster_cells(cds)
cds <- learn_graph(cds) # two partitions but only 1 trajectory

pdf("./output/1-13-26/Joint/RNA_Downstream/Psuedotime/WT/monocle_learn_graph.pdf", width = 8, height = 8)
plot_cells(cds, color_cells_by = "joint_cell_type", group_label_size = 4)
dev.off()

# Pick root cell
cds <- order_cells(cds)


pdf("./output/1-13-26/Joint/RNA_Downstream/Psuedotime/WT/monocle_psuedotime_cmz.pdf", width = 8, height = 8)
plot_cells(cds, color_cells_by = "pseudotime", label_branch_points = T, label_leaves = F,
           graph_label_size = 3.5, trajectory_graph_segment_size = 1,  cell_size = .5)
dev.off()

pdf("./output/1-13-26/Joint/RNA_Downstream/Psuedotime/WT/monocle_psuedotime_leaves.pdf", width = 8, height = 8)
plot_cells(cds, color_cells_by = "pseudotime", label_branch_points = T, label_leaves = T,
           graph_label_size = 3.5, trajectory_graph_segment_size = 1.0, cell_size = .5)
dev.off()

pdf("./output/1-13-26/Joint/RNA_Downstream/Psuedotime/WT/monocle_psuedotime_t.pdf", width = 8, height = 8)
plot_cells(cds, color_cells_by = "pseudotime", label_branch_points = F, label_leaves = F,
           graph_label_size = 3.5, trajectory_graph_segment_size = 1.0, cell_size = .5)
dev.off()

rowData(cds)$gene_name <- rownames(cds)
rowData(cds)$gene_short_name <- rowData(cds)$gene_name

plot_cells(cds,
           genes = "Atoh7",
           label_cell_groups = FALSE,
           show_trajectory_graph = FALSE,
           min_expr = 3)

# qsave(merged, file = "./data/RObjects/1-29_Pseudotime.qs", preset = "fast")
merged <- qread("./data/RObjects/1-29_Pseudotime.qs")

DefaultAssay(merged) <- "SCT"
pdf("./output/1-13-26/Joint/RNA_Downstream/3-9_Dotplot_GeneList_60_75_100.pdf", width = 16, height = 10)
DotPlot(merged,
        features = genes,
        group.by = "JCT_condition",
        cluster.idents = F,
        scale.max = 60
        ) +
  RotatedAxis() + coord_flip() + FontSize(x.text = 30, y.text = 30) + labels
DotPlot(merged,
        features = genes,
        group.by = "JCT_condition",
        cluster.idents = F,
        scale.max = 75,
) +
  RotatedAxis() + coord_flip() + FontSize(x.text = 30, y.text = 30) + labels
DotPlot(merged,
        features = genes,
        group.by = "JCT_condition",
        cluster.idents = F,
        scale.max = 100,
        dot.scale = 10
) +
  RotatedAxis() + coord_flip() + FontSize(x.text = 30, y.text = 30) + labels
dev.off()

# Slingshot 
library(slingshot)



## SE Slingshot
DefaultAssay(merged) <- "SCT"
system("mkdir -p output/1-13-26/Joint/RNA_Downstream/Slingshot")

merged <- RunSlingshot(merged, group.by = "joint_cell_type", start.clus = "RPCs", reducedDim = "JOINT.UMAP", assay = "SCT")
sling <- merged@misc$slingshot$JOINT.UMAP$SlingPseudotime

merged@meta.data[,colnames(sling)] <- as.data.frame(sling)

pdf("./output/1-13-26/Joint/RNA_Downstream/Slingshot/Trajectories.pdf", width = 12, height = 10)
DimPlot2(merged, reduction = "joint.umap",features = colnames(sling), cols = "C", theme = NoAxes())
dev.off()
# Trend Curves
pdf("./output/1-13-26/Joint/RNA_Downstream/Slingshot/Trends.pdf", width = 16, height = 8)
GeneTrendCurve.Slingshot(merged, 
                         pseudotime.data = "JOINT.UMAP",
                         features = c("Sox2", "Vsx2"))
GeneTrendHeatmap.Slingshot(
  merged, 
  pseudotime.data = "JOINT.UMAP",
  features = c("Sox2", "Vsx2"), 
  lineage = "slingPseudotime_2"
)
dev.off()

ss <- merged@misc[["slingshot"]][["JOINT.UMAP"]][["SlingshotDataSet"]]
# rm(counts, dimred, clustering, pal)

pal <- scales::hue_pal()(8)
cl <- merged$joint_cell_type
cond <- merged$condition
# dimred <- merged@reductions$joint.umap@cell.embeddings

pdf("./output/1-13-26/Joint/RNA_Downstream/Slingshot/lineages.pdf")
plot(ss@reducedDim, col = pal[cl], asp = .8, pch = 16, cex = .5)
lines(ss, lwd=3, type = 'lineages', col = 'black')

start <- SlingshotDataSet(getLineages(ss, cl, start.clus = "RPCs"))
plot(ss@reducedDim, col = pal[cl], asp = .8, pch = 16, cex = .5)
lines(start, lwd=3, type = 'lineages', show.constraints = TRUE)

plot(ss@reducedDim, col = pal[cl], asp = .8, pch = 16, cex = .5)
lines(ss, lwd=3, type = 'curves', col = 'black')
dev.off()

pal <- scales::hue_pal()(2)
cond <- merged$condition

plot(ss@reducedDim, col = pal[cond], asp = .8, pch = 16, cex = .5)
lines(ss, lwd=3, type = 'curves', col = 'black')

ls()


## By condition
merged <- RunSlingshot(merged, group.by = "condition", reducedDim = "JOINT.UMAP", assay = "SCT", start.clus = "RPCs")
ss.cond <- merged@misc[["slingshot"]][["JOINT.UMAP"]][["SlingshotDataSet"]]
sling.cond <- merged@misc$slingshot$JOINT.UMAP$SlingPseudotime

merged@meta.data[,colnames(sling.cond)] <- as.data.frame(sling.cond)

pdf("./output/1-13-26/Joint/RNA_Downstream/Slingshot/Trajectories.pdf", width = 12, height = 10)
DimPlot2(merged, reduction = "joint.umap",features = colnames(sling.cond), cols = "C", theme = NoAxes())
dev.off()

plot(ss.cond@reducedDim, col = pal[cond], asp = .8, pch = 16, cex = .5)
lines(ss.cond, lwd=3, type = 'curves', col = 'black')


Idents(merged) <- merged$joint_cell_type

genes <- c("Vax1", "Aldh1a3", "Nr2f2", "Tbx5", "Unc5b")

pdf("./output/1-13-26/Joint/RNA_Downstream/3-26_UMAP_genes.pdf", width = 16, height = 8)
for (g in genes) {
  fp <- FeaturePlot(merged, 
                    features = g,
                    reduction = "joint.umap"
  )
  vp <- VlnPlot(merged, 
                features = g
  )
  print(fp | vp)
}
dev.off()

genes <- c("Msx1", "Cdon", "Zic1", "Lef1")
DefaultAssay(merged) <- "SCT"

pdf("./output/1-13-26/Joint/RNA_Downstream/4-2_CMZ_FP.pdf", width = 16, height = 8)
for (g in genes) {
  print(
    FeaturePlot(merged, 
                features = g,
                reduction = "joint.umap", 
                split.by = "condition", 
                label = T, repel = T
                )
  )
}
dev.off()

genes <- c("Mecom", "Myb", "Rhoj", "Neurog2")

DefaultAssay(merged) <- "SCT"

plots <- list()
for (g in genes) {
  plots[[g]] <- FeaturePlot(merged, 
                           reduction = "joint.umap",
                           features = g, 
                           split.by = "condition", 
                           ncol = 2
  ) + theme(legend.position = c(0.92, 0.1)) &
    theme(axis.title.y.right = element_text(size = 20)) # gene name on right
  
}
            
 # title = element_text(size = 10),             
p1 <- plots[["Mecom"]] & theme(
  title = element_text(size = 25),
  axis.title = element_text(size = 15)
)
p2 <- plots[["Rhoj"]] & theme(
  title = element_text(size = 0),
  axis.title = element_text(size = 15)
)
c1 <- (p1 / p2)

p1 <- plots[["Myb"]] & theme(
  title = element_text(size = 25),
  axis.title = element_text(size = 15)
)
p2 <- plots[["Neurog2"]] & theme(
  title = element_text(size = 0),
  axis.title = element_text(size = 15)
)

c2 <- (p1 / p2)

pdf("./output/1-13-26/Joint/Fig1_FP.pdf", width = 32, height = 16)
print(c1 | c2)
dev.off()
