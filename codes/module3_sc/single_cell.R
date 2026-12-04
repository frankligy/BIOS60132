#load packages
library(Seurat)
library(dplyr)
library(ggplot2)
# setwd('/mnt') # if using container, before apptainer build seurat.sif docker://satijalab/seurat apptainer shell -B ./filtered_gene_bc_matrices/hg19:/mnt seurat.sif


#load the pbmc data
pbmc.data <- Read10X(data.dir = "/path/to/filtered_gene_bc_matrices/hg19")
# pbmc.data <- Read10X(data.dir = "./") # if using container

# Initialize the Seurat object with the raw (non-normalized data).
pbmc <- CreateSeuratObject(counts = pbmc.data, project = "pbmc3k", min.cells = 3, min.features = 200)
pbmc


#QC
#create obj contain MT genes
# The [[ operator can add columns to object metadata. This is a great place to stash QC stats
pbmc[["percent.mt"]] <- PercentageFeatureSet(pbmc, pattern = "^MT-")

#Visualize QC metrics as a violin plot
pdf('violin_plot.pdf')
VlnPlot(pbmc, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
dev.off()

#Normalize data
#option1
pbmc <- NormalizeData(pbmc, normalization.method = "LogNormalize", scale.factor = 1e4)
#option2 just use default
pbmc <- NormalizeData(pbmc)
#identify highly variable features
pbmc <- FindVariableFeatures(pbmc, selection.method = 'vst', nfeatures = 2000)

#Scale data
all.genes <- rownames(pbmc)
pbmc <- ScaleData(pbmc, features = all.genes)

#Perform linear dimensional reduction
#run PCA
pbmc <- RunPCA(pbmc, features = VariableFeatures(object = pbmc))
# Examine and visualize PCA results a few different ways
print(pbmc[['pca']], dims = 1:5, nfeatures = 5)
#see with PC go larger, the difference go smaller
pdf('dim_heatmap.pdf')
DimHeatmap(pbmc, dims = 1:15, cells = 500, balanced = TRUE)
dev.off()

pdf('elbow_plot.pdf')
ElbowPlot(pbmc)
dev.off()

#find clusters
pbmc <- FindNeighbors(pbmc, dims = 1:10)
pbmc <- FindClusters(pbmc, resolution = 0.5)
pdf('dim_plot.pdf')
DimPlot(pbmc)
dev.off()

#Run non-linear dimensional reduction (UMAP / t-SNE)
#UMAP
pbmc <- RunUMAP(pbmc, dims = 1:10)
pdf('dim_umap.pdf')
DimPlot(pbmc, reduction = 'umap')
dev.off()

pbmc <- RunTSNE(pbmc, dims = 1:10)
pdf('dim_tsne.pdf')
DimPlot(pbmc, reduction = 'tsne')
dev.off()


#####ANNOTATION FOR CELL CLUSTER#####

pbmc <- RunUMAP(pbmc, dims = 1:10)
DimPlot(pbmc, reduction = 'umap')


cluster2.markers <- FindMarkers(pbmc, ident.1 = 2)
head(cluster2.markers, n = 5)


# find markers for every cluster compared to all remaining cells, report only the positive ones
pbmc.markers <- FindAllMarkers(pbmc, only.pos = TRUE)
pbmc.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1)

pdf('vioplot_genes.pdf')
VlnPlot(pbmc, features = c("MS4A1", "CD79A"))
dev.off()

pdf('feature_plot.pdf')
FeaturePlot(pbmc, features = c("MS4A1", "GNLY", "CD3E", "CD14", "FCER1A", "FCGR3A", "LYZ", "PPBP", "CD8A"))
dev.off()



pbmc.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  slice_head(n = 10) %>%
  ungroup() -> top10
pdf('do_heatmap.pdf')
DoHeatmap(pbmc, features = top10$gene) + NoLegend()
dev.off()


new.cluster.ids <- c("Naive CD4 T", "CD14+ Mono", "Memory CD4 T", "B", "CD8 T", "FCGR3A+ Mono", "NK", "DC", "Platelet")
names(new.cluster.ids) <- levels(pbmc)
pbmc <- RenameIdents(pbmc, new.cluster.ids)
pdf('dimplot2.pdf')
DimPlot(pbmc, reduction = 'umap', label = TRUE, pt.size = 0.5) + NoLegend()
dev.off()

library(ggplot2)
plot <- DimPlot(pbmc, reduction = "umap", label = TRUE, label.size = 4.5) + xlab("UMAP 1") + ylab("UMAP 2") + 
  theme(axis.title = element_text(size = 18), legend.text = element_text(size = 18)) + 
  guides(colour = guide_legend(override.aes = list(size = 10)))
plot
ggsave(filename = "./pbmc3k_umap.jpg", height = 7, width = 12, plot = plot, quality = 50)

#saveRDS(pbmc, file = "../output/pbmc3k_final.rds")