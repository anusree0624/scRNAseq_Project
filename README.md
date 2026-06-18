# Single-Cell RNA Sequencing (scRNA-seq) Clustering Analysis of Human PBMCs

## Project Overview

This project performs single-cell RNA sequencing (scRNA-seq) analysis and clustering of Peripheral Blood Mononuclear Cells (PBMCs) from a healthy human donor using the Seurat package in R.

The dataset was obtained from 10x Genomics and contains both Gene Expression and Antibody-Derived Tag (ADT) data generated using Chromium Next GEM Single Cell 3' v3.1 chemistry with Feature Barcode technology.

---

## Dataset Information

| Attribute           | Description                                |
| ------------------- | ------------------------------------------ |
| Species             | Human                                      |
| Anatomical Entity   | Blood                                      |
| Disease State       | Healthy                                    |
| Sample Type         | Peripheral Blood Mononuclear Cells (PBMCs) |
| Biomaterial Type    | Cell Suspension                            |
| Cells Detected      | 5,527                                      |
| Donor Count         | 1                                          |
| Sequencing Platform | Illumina NovaSeq                           |
| Chemistry           | Chromium Next GEM Single Cell 3' v3        |
| Reads per Cell      | ~30,853                                    |
| Read 1              | 28 bp (16 bp cell barcode + 12 bp UMI)     |
| Read 2              | 91 bp (transcript)                         |
| Index Read          | 8 bp i7 sample barcode                     |

### Dataset Source

**10x Genomics Public Dataset**

Sample ID:
`5k_pbmc_protein_v3_nextgem`

Sample Description:
`5k Peripheral Blood Mononuclear Cells (PBMCs) from a Healthy Donor`

---

## Project Directory Structure

```text
scRNAseq_Project/
│
├── data/
│   └── filtered_feature_bc_matrix/
│       ├── barcodes.tsv.gz
│       ├── features.tsv.gz
│       └── matrix.mtx.gz
│
├── results/
│   ├── seurat_objects/
│   │   ├── PBMC5K_Seurat.rds
│   │   └── PBMC5K_Final_Seurat.rds
│   │   └── PBMC5K_markers.xlsx
│   │
│── figures/
│       ├── UMAP_clusters.png
│       ├── ElbowPlot.png
│       ├── QC_ViolinPlot.png
│       ├── featureplot.png
│       └── violinplot.png
│
├── scripts/
│   └── PBMC5K_analysis.R
│
│
└── README.md
```

---

## Software Requirements

### Operating System

* Ubuntu (WSL)

### Package Manager

* Miniconda

### Environment

```bash
conda create -n scrna python=3.11 -y
conda activate scrna
```

### R Packages

```r
install.packages("Seurat")
install.packages("ggplot2")
install.packages("patchwork")
install.packages("dplyr")
```

Load packages:

```r
library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)
```

---

## Data Processing Workflow

### 1. Data Import

#The filtered feature-barcode matrix was imported using:

```r
pbmc.data <- Read10X("data/filtered_feature_bc_matrix")
```

#A Seurat object was created using the Gene Expression matrix.

```r
pbmc <- CreateSeuratObject(
  counts = pbmc.data[["Gene Expression"]],
  project = "PBMC5K",
  min.cells = 3,
  min.features = 200
)
```

#The Antibody Capture data was stored as an ADT assay.

```r
pbmc[["ADT"]] <- CreateAssayObject(
  counts = pbmc.data[["Antibody Capture"]]
)
```

---

### 2. Quality Control

Quality control metrics were evaluated using:

* Number of detected genes per cell
* Number of transcripts per cell
* Percentage of mitochondrial genes

#Cells were filtered using:

```r
pbmc <- subset(
  pbmc,
  subset =
    nFeature_RNA > 200 &
    nFeature_RNA < 6000 &
    percent.mt < 20
)
```

---

### 3. Data Normalization

```r
pbmc <- NormalizeData(pbmc)
```

---

### 4. Feature Selection

#Highly variable genes were identified.

```r
pbmc <- FindVariableFeatures(
  pbmc,
  selection.method = "vst",
  nfeatures = 2000
)
```

---

### 5. Data Scaling

```r
pbmc <- ScaleData(pbmc)
```

---

### 6. Dimensionality Reduction

#Principal Component Analysis (PCA) was performed.

```r
pbmc <- RunPCA(pbmc)
```

#The Elbow Plot was used to determine the number of principal components.

```r
ElbowPlot(pbmc)
```

---

### 7. Clustering Analysis

#Nearest-neighbor graph construction:

```r
pbmc <- FindNeighbors(pbmc, dims = 1:15)
```

#Cell clustering:

```r
pbmc <- FindClusters(pbmc, resolution = 0.5)
```

---

### 8. UMAP Visualization

#Uniform Manifold Approximation and Projection (UMAP) was used for visualization.

```r
pbmc <- RunUMAP(pbmc, dims = 1:15)
```

#Visualization:

```r
DimPlot(pbmc, reduction = "umap", label = TRUE)
```

---

### 9. Marker Gene Identification

#Cluster-specific marker genes were identified.

```r
markers <- FindAllMarkers(
  pbmc,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)
```

#Top marker genes per cluster were extracted using:

```r
top10 <- markers %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 10)
```



### 10. Marker Gene Visualization

Feature Plot:

```r
FeaturePlot(
  pbmc,
  features = c("MS4A1", "CD3D", "NKG7")
)
```

Violin Plot:

```r
VlnPlot(
  pbmc,
  features = c("MS4A1", "CD3D", "NKG7")
)
```



## Output Files

### Seurat Objects

* PBMC5K_Seurat.rds
* PBMC5K_Final_Seurat.rds

### Marker Gene Results

* PBMC5K_markers.xlsx

### Figures

* UMAP_clusters.png
* ElbowPlot.png
* QC_ViolinPlot.png
* featureplot.png
* violinplot.png



## Biological Interpretation

The clustering workflow groups PBMCs into transcriptionally distinct populations based on gene expression profiles. Marker genes such as:

* MS4A1 (B cells)
* CD3D (T cells)
* NKG7 (Natural Killer cells)

assist in identifying major immune cell populations present in the healthy donor sample.


## Author

Project: Single Cell RNA-seq Clustering of Human PBMCs

Analysis Platform:

* Ubuntu WSL
* RStudio
* Seurat
* 10x Genomics Dataset

Author name : ANUSREE
