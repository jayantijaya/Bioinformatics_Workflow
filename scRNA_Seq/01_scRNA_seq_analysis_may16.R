##################################################################################################################
# This workflow performs downstream preprocessing and clustering analysis of CellBender-corrected 10x Genomics 
# Fixed RNA Profiling single-cell RNA sequencing data.
#   1. CellBender-corrected count matrix
#   2. Quality control filtering
#   3. Doublet detection using DoubletFinder
#   4. SCTransform normalization
#   5. PCA, UMAP, and tSNE dimensionality reduction
#   6. Cluster resolution optimization using clustree
#   7. Graph-based Leiden clustering using Seurat
#   8. Marker gene identification & Heatmap generation
# Date: 16/05/2026
##################################################################################################################

library(parallel)
library(Seurat)
library(scCustomize)
library(dplyr)
library(DoubletFinder)
library(Matrix)
library(gridExtra)
library(clustree)
library(ggplot2)

set.seed(8)
options(mc.cores = detectCores() - 1)

################################ Load CellBender filtered h5 file ###############################################

cell_bender_mat <- Read_CellBender_h5_Mat(
    file_name = "cellbender_output_filtered.h5"
)

################################ Create Seurat object ###########################################################

hf_S2 <- CreateSeuratObject(
    counts = cell_bender_mat,
    project = "HF166_S2",
    min.features = 200,
    min.cells = 3
)

hf_S2[["percent.mt"]] <- PercentageFeatureSet(
    hf_S2,
    pattern = "^MT-"
)

hf_S2_filtered <- subset(
    hf_S2,
    subset = nFeature_RNA >= 200 &
             nFeature_RNA < 2500 &
             percent.mt < 15
)

################################ Violin plots ###################################################################

png("VlnPlot_before_filter.png",
    width = 2000,
    height = 800,
    res = 300)

VlnPlot(
    hf_S2,
    features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
    ncol = 3
)

dev.off()

png("VlnPlot_after_filter.png",
    width = 2000,
    height = 800,
    res = 300)

VlnPlot(
    hf_S2_filtered,
    features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
    ncol = 3
)

dev.off()

################################ Scatter plots ##################################################################

plot1_1 <- FeatureScatter(
    hf_S2_filtered,
    feature1 = "nCount_RNA",
    feature2 = "percent.mt",
    raster = FALSE
)

plot2_1 <- FeatureScatter(
    hf_S2_filtered,
    feature1 = "nCount_RNA",
    feature2 = "nFeature_RNA",
    raster = FALSE
)

png("Scatter_after_filter.png",
    width = 2000,
    height = 1000,
    res = 300)

grid.arrange(plot1_1, plot2_1, ncol = 2)

dev.off()

plot1_2 <- FeatureScatter(
    hf_S2,
    feature1 = "nCount_RNA",
    feature2 = "percent.mt",
    raster = FALSE
)

plot2_2 <- FeatureScatter(
    hf_S2,
    feature1 = "nCount_RNA",
    feature2 = "nFeature_RNA",
    raster = FALSE
)

png("Scatter_before_filter.png",
    width = 2000,
    height = 1000,
    res = 300)

grid.arrange(plot1_2, plot2_2, ncol = 2)

dev.off()

################################ DoubletFinder preprocessing ####################################################

hf_S2_filtered <- NormalizeData(
    hf_S2_filtered,
    verbose = TRUE
)

hf_S2_filtered <- ScaleData(hf_S2_filtered)

hf_S2_filtered <- FindVariableFeatures(
    hf_S2_filtered,
    selection.method = "vst",
    nfeatures = 2000
)

hf_S2_filtered <- RunPCA(
    hf_S2_filtered,
    verbose = TRUE
)

################################ Significant PC selection #######################################################

stdv <- hf_S2_filtered[["pca"]]@stdev
sum.stdv <- sum(stdv)

percent.stdv <- (stdv / sum.stdv) * 100
cumulative <- cumsum(percent.stdv)

co1 <- which(cumulative > 90 & percent.stdv < 5)[1]

co2 <- sort(
    which(
        (percent.stdv[1:length(percent.stdv)-1] -
         percent.stdv[2:length(percent.stdv)]) > 0.1
    ),
    decreasing = TRUE
)[1] + 1

min.pc <- min(co1, co2)

################################ Pre-clustering #################################################################

hf_S2_filtered <- RunUMAP(
    hf_S2_filtered,
    dims = 1:min.pc
)

hf_S2_filtered <- FindNeighbors(
    hf_S2_filtered,
    dims = 1:min.pc
)

hf_S2_filtered <- FindClusters(
    hf_S2_filtered,
    resolution = 0.1
)

################################ pK identification ##############################################################

sweep.list <- paramSweep(
    hf_S2_filtered,
    PCs = 1:min.pc,
    num.cores = detectCores() - 1
)

sweep.stats <- summarizeSweep(sweep.list)

bcmvn <- find.pK(sweep.stats)

bcmvn.max <- bcmvn[which.max(bcmvn$BCmetric), ]

optimal.pk <- bcmvn.max$pK
optimal.pk <- as.numeric(levels(optimal.pk))[optimal.pk]

################################ Homotypic doublet proportion ###################################################

annotations <- hf_S2_filtered@meta.data$seurat_clusters

homotypic.prop <- modelHomotypic(annotations)

doublet_rate <- 0.055

nExp.poi <- round(
    doublet_rate * nrow(hf_S2_filtered@meta.data)
)

nExp.poi.adj <- round(
    nExp.poi * (1 - homotypic.prop)
)

################################ DoubletFinder ##################################################################

hf_S2_filtered <- DoubletFinder::doubletFinder(
    seu = hf_S2_filtered,
    PCs = 1:min.pc,
    pK = optimal.pk,
    nExp = nExp.poi.adj,
    pN = 0.25
)

metadata <- hf_S2_filtered@meta.data
hf_S2_filtered@meta.data <- metadata

df_col <- grep(
    "DF.classifications",
    colnames(hf_S2_filtered@meta.data),
    value = TRUE
)

hf_S2_filtered$doublet_finder <- hf_S2_filtered@meta.data[[df_col]]

################################ Filter singlets ################################################################

hf_S2_filtered.singlets <- subset(
    hf_S2_filtered,
    doublet_finder == "Singlet"
)

################################ SCTransform ####################################################################

DefaultAssay(hf_S2_filtered.singlets) <- "RNA"

hf_S2_filtered.singlets <- SCTransform(
    hf_S2_filtered.singlets,
    vst.flavor = "v2",
    vars.to.regress = "percent.mt"
)

################################ PCA ###########################################################################

hf_S2_filtered.singlets <- RunPCA(
    hf_S2_filtered.singlets,
    npcs = 30,
    verbose = TRUE,
    features = VariableFeatures(hf_S2_filtered.singlets)
)

png("ElbowPlot.png",
    width = 1200,
    height = 1000,
    res = 300)

ElbowPlot(hf_S2_filtered.singlets)

dev.off()

################################ Variable feature plot ##########################################################
################################ Variable feature plot ##########################################################

top10 <- head(
    VariableFeatures(hf_S2_filtered.singlets),
    10
)

plot1 <- VariableFeaturePlot(
    hf_S2_filtered.singlets
)

plot2 <- LabelPoints(
    plot = plot1,
    points = top10,
    repel = TRUE,
    xnudge = 0,
    ynudge = 0
)

png(
    "VariableFeatures.png",
    width = 1600,
    height = 1200,
    res = 300
)

print(plot2)

dev.off()

################################ Find neighbors #################################################################

hf_S2_filtered.singlets <- FindNeighbors(
    hf_S2_filtered.singlets,
    dims = 1:10
)

################################ Resolution optimization ########################################################

for (res in c(0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1.0))
{
    hf_S2_filtered.singlets <- FindClusters(
        hf_S2_filtered.singlets,
        resolution = res,
        algorithm = 4
    )
}

png("Clustree.png",
    width = 2000,
    height = 1600,
    res = 300)

clust_tree <- clustree(
    hf_S2_filtered.singlets@meta.data,
    prefix = "SCT_snn_res."
)

print(clust_tree)

dev.off()

################################ Final clustering ###############################################################

hf_S2_filtered.singlets <- FindClusters(
    hf_S2_filtered.singlets,
    resolution = 0.4,
    algorithm = 4
)

################################ UMAP ###########################################################################

hf_S2_filtered.singlets <- RunUMAP(
    hf_S2_filtered.singlets,
    dims = 1:10
)

png("UMAP.png",
    width = 1600,
    height = 1400,
    res = 300)

DimPlot(
    hf_S2_filtered.singlets,
    reduction = "umap",
    label = TRUE,
    pt.size = 0.5
)

dev.off()

################################ tSNE ###########################################################################

hf_S2_filtered.singlets <- RunTSNE(
    hf_S2_filtered.singlets,
    dims = 1:10
)

png("TSNE.png",
    width = 1600,
    height = 1400,
    res = 300)

DimPlot(
    hf_S2_filtered.singlets,
    reduction = "tsne",
    label = TRUE,
    pt.size = 0.5
)

dev.off()

################################ Marker identification ##########################################################

hf_S2.markers <- FindAllMarkers(
    hf_S2_filtered.singlets,
    only.pos = TRUE
)

write.csv(
    hf_S2.markers,
    "hf_S2_markers.csv",
    row.names = FALSE
)

top_markers <- hf_S2.markers %>%
    group_by(cluster) %>%
    dplyr::filter(avg_log2FC > 1 & p_val_adj < 0.01) %>%
    slice_head(n = 15) %>%
    ungroup()

################################ Heatmap ########################################################################

png("Heatmap.png",
    width = 3000,
    height = 2500,
    res = 300)

DoHeatmap(
    hf_S2_filtered.singlets,
    features = top_markers$gene
)

dev.off()

################################ Save Seurat object #############################################################

saveRDS(
    hf_S2_filtered.singlets,
    "hf_S2_filtered_singlets_May16.rds"
)
