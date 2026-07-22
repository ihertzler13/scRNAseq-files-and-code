## use this R script to merge all conditions, which is then stored as orig.ident
setwd("C:/Users/Cabernard Lab/Desktop/RNAseq/Integrated dataset")
library(Seurat)
library(ggplot2)
library(clustree)
library(RColorBrewer)
library(patchwork)
library(cowplot)
library(dplyr)
library(showtext)
library(tibble)

## import the datasets
seurat_control_singlet = readRDS("C:/Users/Cabernard Lab/Desktop/RNAseq/Integrated dataset/seurat_control_singlet.rds")
seurat_mud_singlet = readRDS("C:/Users/Cabernard Lab/Desktop/RNAseq/Integrated dataset/seurat_mud_singlet.rds")
seurat_nanobody_singlet = readRDS("C:/Users/Cabernard Lab/Desktop/RNAseq/Integrated dataset/seurat_nanobody_singlet.rds")

## give datasets identity
seurat_control_singlet@meta.data[["orig.ident"]] <- "control"
seurat_mud_singlet@meta.data[["orig.ident"]] <- "mud"
seurat_nanobody_singlet@meta.data[["orig.ident"]] <- "nanobody"

all_features <- unique(c(rownames(seurat_control_singlet), 
                         rownames(seurat_mud_singlet), 
                         rownames(seurat_nanobody_singlet)))

# Assuming all_features contains all unique genes across the datasets
# Function to add missing features to a Seurat object
add_missing_features <- function(seurat_obj, all_features) {
    # Extract count and data matrices
    counts_matrix <- GetAssayData(seurat_obj, layer = "counts")
    data_matrix <- GetAssayData(seurat_obj, layer = "data")
    # Find missing features
    missing_features <- setdiff(all_features, rownames(counts_matrix))
    # Add missing features with zero values
    if (length(missing_features) > 0) {
        zero_counts <- matrix(0, nrow = length(missing_features), ncol = ncol(counts_matrix))
        rownames(zero_counts) <- missing_features
        # Ensure both layers (counts & data) are updated
        counts_matrix <- rbind(counts_matrix, zero_counts)
        data_matrix <- rbind(data_matrix, zero_counts) # Assuming normalized values should also be zero
    }
    # Create a new Assay object
    new_assay <- CreateAssayObject(counts = counts_matrix)
    new_assay@data <- data_matrix  # Assign normalized data separately
    # Replace the RNA assay in the Seurat object
    seurat_obj[["RNA"]] <- new_assay
    return(seurat_obj)}

# Apply the function to each Seurat object
seurat_obj1 <- add_missing_features(seurat_control_singlet, all_features)
seurat_obj2 <- add_missing_features(seurat_mud_singlet, all_features)
seurat_obj3 <- add_missing_features(seurat_nanobody_singlet, all_features)

# Now find integration anchors
set.seed(69)
anchors <- FindIntegrationAnchors(object.list = list(seurat_obj1, seurat_obj2, seurat_obj3))

# Proceed with integration using these anchors
set.seed(69)
seurat_drobrain_integrated <- IntegrateData(anchorset = anchors, features = all_features, features.to.integrate = all_features)

set.seed(69)
seurat_drobrain_integrated <- FindVariableFeatures(seurat_drobrain_integrated)
set.seed(69)
seurat_drobrain_integrated <- ScaleData(seurat_drobrain_integrated, features = all_features)
set.seed(69)
seurat_drobrain_integrated <- RunPCA(seurat_drobrain_integrated)

ElbowPlot(seurat_drobrain_integrated, ndims = 50)

DimPlot(seurat_drobrain_integrated, reduction = "pca")

DimHeatmap(seurat_drobrain_integrated, dims = 1:9, cells = 200, balanced = TRUE)
DimHeatmap(seurat_drobrain_integrated, dims = 10:18, cells = 200, balanced = TRUE)
DimHeatmap(seurat_drobrain_integrated, dims = 19:27, cells = 200, balanced = TRUE)
DimHeatmap(seurat_drobrain_integrated, dims = 28:36, cells = 200, balanced = TRUE)
DimHeatmap(seurat_drobrain_integrated, dims = 37:45, cells = 200, balanced = TRUE)


## determine significance of PCs
seurat_drobrain_integrated <- JackStraw(seurat_drobrain_integrated, num.replicate = 100, dims = 40)
seurat_drobrain_integrated <- ScoreJackStraw(seurat_drobrain_integrated, dims = 1:40)
JackStrawPlot(seurat_drobrain_integrated, dims = 1:40) +
  ylim(0,1) +
  xlim(0,1)

## use the first 30 PCs
set.seed(69)
seurat_drobrain_integrated <- RunTSNE(seurat_drobrain_integrated, reduction = "pca", dims = 1:30)
set.seed(69)
seurat_drobrain_integrated <-RunUMAP(seurat_drobrain_integrated, reduction = "pca", dims = 1:30)

## Step 10_2: cluster the cells, set up the resolution as 1.0
set.seed(69)
seurat_drobrain_integrated <- FindNeighbors(seurat_drobrain_integrated, reduction = "pca", dims = 1:30)
set.seed(69)
seurat_drobrain_integrated <- FindClusters(seurat_drobrain_integrated, resolution = 1.0, graph.name = "integrated_snn")
DimPlot(seurat_drobrain_integrated, reduction = "umap", group.by = "orig.ident")
DimPlot(seurat_drobrain_integrated, reduction = "umap", label = TRUE)

DimPlot(seurat_drobrain_integrated, reduction = "umap", label = TRUE, group.by = "seurat_clusters", split.by = "orig.ident")
DimPlot(seurat_drobrain_integrated, reduction = "tsne", label = TRUE)

## switch back to the original data
DefaultAssay(seurat_drobrain_integrated) <- "RNA"

## find markers for every cluster compared to all cells
dro_brain_merge.singlet.markers <- FindAllMarkers(seurat_drobrain_integrated, only.pos = FALSE, min.pct = 0.5, logfc.threshold = 0.5)
nrow(dro_brain_merge.singlet.markers)

## save the markers for all clusters
filtered_markers <- dro_brain_merge.singlet.markers[dro_brain_merge.singlet.markers$p_val_adj <= 0.001 & abs(dro_brain_merge.singlet.markers$avg_log2FC) >= 0.25, ]
write.csv(filtered_markers, "DEG_list_by_cluster.csv", row.names = FALSE)

saveRDS(seurat_drobrain_integrated, file = "C:/Users/Cabernard Lab/Desktop/RNAseq/Outputs/seurat_integrated.RDS")





