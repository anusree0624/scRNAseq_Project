load libraries 
library(Seurat)
# Read data
pbmc.data <- Read10X("data/filtered_feature_bc_matrix")
# Create Seurat object using RNA only
pbmc <- CreateSeuratObject(
  counts = pbmc.data[["Gene Expression"]],
  project = "PBMC5K",
  min.cells = 3,
  min.features = 200
)
# Add protein (ADT) assay
pbmc[["ADT"]] <- CreateAssayObject(
  counts = pbmc.data[["Antibody Capture"]]
)
Pbmc
#Check summary statistics
#Run:
summary(pbmc$nFeature_RNA)
summary(pbmc$nCount_RNA)
summary(pbmc$percent.mt)

#Common filtering choice
#A reasonable starting point:
pbmc <- subset(
  pbmc,
  subset =
    nFeature_RNA > 200 &
    nFeature_RNA < 6000 &
    percent.mt < 20
)

pbmc
#Then continue the Seurat workflow
# Normalize
pbmc <- NormalizeData(pbmc)

# Find variable genes
pbmc <- FindVariableFeatures(
  pbmc,
  selection.method = "vst",
  nfeatures = 2000
)

# Scale
pbmc <- ScaleData(pbmc)

# PCA
pbmc <- RunPCA(pbmc)

# Inspect PCA
ElbowPlot(pbmc)

# Neighbors + clustering
pbmc <- FindNeighbors(pbmc, dims = 1:15)
pbmc <- FindClusters(pbmc, resolution = 0.5)

# UMAP
pbmc <- RunUMAP(pbmc, dims = 1:15)

# Visualize
DimPlot(pbmc, reduction = "umap", label = TRUE)
#Visualize clusters
DimPlot(pbmc, reduction = "umap", label = TRUE)
# Find marker genes
markers <- FindAllMarkers(
  pbmc,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)
head(markers)
#Top markers per cluster:
library(dplyr)

top10 <- markers %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 10)

top10
# Visualize marker expression
FeaturePlot(pbmc, features = c("MS4A1", "CD3D", "NKG7"))
or
VlnPlot(pbmc, features = c("MS4A1", "CD3D", "NKG7"))
# Save your Seurat object
saveRDS(pbmc, file = "PBMC5K_Seurat.rds")
#Save important plots
#For your report/project:
png("UMAP_clusters.png", width = 1200, height = 900)
DimPlot(pbmc, reduction = "umap", label = TRUE)
dev.off()

png("ElbowPlot.png", width = 1200, height = 900)
ElbowPlot(pbmc)
dev.off()

png("QC_ViolinPlot.png", width = 1200, height = 900)
VlnPlot(pbmc,
        features = c("nFeature_RNA","nCount_RNA","percent.mt"),
        ncol = 3)
dev.off()
