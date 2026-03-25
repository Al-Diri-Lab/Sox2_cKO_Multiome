# Custom Functions for Sox2 cKO Multiome Analysis

Create_Multiome_Object <- function(h5_path, fragment_path, sample_id, condition, genome="mm10", annotations, project = "Sox2_cKO") {
  counts <- Read10X_h5(h5_path)
  
  # Create Seurat Object for RNA
  seurat_obj <- CreateSeuratObject(
	counts = counts$"Gene Expression",
	assay = "RNA",
	project = project
  )
  
  # Add ATAC Assay  
  seurat_obj[["ATAC"]] <- CreateChromatinAssay(
	counts = counts$Peaks,
	sep = c(":", "-"),
	fragments = fragment_path,
	genome = genome, 
	annotation = annotations
  )
  
  # Add metadata
  seurat_obj$sample_id <- sample_id
  seurat_obj$condition <- condition
  
  return(seurat_obj)

}


# 
# p1 <- FeaturePlot(multi, 
#             features = "Ascl1",
#             reduction = "joint.umap",
#             label = F, 
#             max.cutoff = "q99", 
#             min.cutoff = "q1"
# ) + theme(legend.position = c(0.92, 0.1), 
#           title = element_text(size = 25)) & NoAxes()
# 
# p2 <- FeaturePlot(multi, 
#                   features = "Ascl1",
#                   reduction = "joint.umap",
#                   label = F, 
#                   # max.cutoff = "q99", 
#                   # min.cutoff = "q1"
# ) + theme(legend.position = c(0.92, 0.1), 
#           title = element_text(size = 25)) & NoAxes()
# print(p1 | p2)
# #* Export fragments by cluster - convert to bigWigs after to plot on IGV
# WT1_frags <- merged@assays[["ATAC"]]@fragments[[1]]@path
# KO1_frags <- merged@assays[["ATAC"]]@fragments[[2]]@path
# WT2_frags <- merged@assays[["ATAC"]]@fragments[[3]]@path
# KO2_frags <- merged@assays[["ATAC"]]@fragments[[4]]@path
# samples <- c("WT1", "WT2", "KO1", "KO2")

# CreateFragmentFiles <- function(seurat, path = "./", sample_metadata = "sample_id") {
# samples <- unique(seurat@meta.data[[sample_metadata]])
# 
# for (cl in levels(seurat)){
#   message("Processing cluster: ", cl)
#   barcodes <- WhichCells(seurat, idents = cl)
# 
#   for (s in samples) {
#     barcodes_sub <- grep(s, barcodes, value = T)
#     barcodes_sub <- gsub(paste0(s,"_"), "", barcodes_sub)
#     FilterCells(
#       fragments = get(paste0(s,"_frags")), # get() parses string to object name?
#       cells = barcodes_sub,
#       outfile = paste0(path, cl, "_", s,"frags.tsv.gz")
#     )
#     message(s," Frags completed: ", cl)
#   }
#   message("All samples for cluster", cl, " complete")
# 
# }
# }
