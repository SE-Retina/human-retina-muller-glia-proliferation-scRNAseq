# --------------------------
# Clean code for individual ambient RNA removal with DecontX and doublet removal with scDblFinder 
# ! Most in vivo samples (from Cowan et al., 2020) heavily contaminated, strong DecontX (second prior = 14)
# Cultured samples (raw data generated in this study) not SO contaminated, default parameters used
# doublets flagged, removed (--> filtered object) but also kept in (---> unfiltered object) for later QC if necessary
# each object observed and decontaminated individually (initial clustering + contamination check, before-after checked) 
# DecontX initial clustering and Seurat initial clustering are independent and used for different QC stages
# author: Teadora Tyler 
# --------------------------

library(celda)
library(data.table)
library(magrittr)
library(Seurat)
library(glmGamPoi)
library(scCustomize)
library(harmony)
library(tidyverse)
library(RColorBrewer)
library(cowplot)
library(viridis)
library(patchwork)
library(dplyr)
library(purrr)
library(DropletUtils)
library(Matrix)
library(scater)
library(scran)
library(ggplot2)
library(ggrepel)
library(scDblFinder)


set.seed(12345)


# load individual samples from their local folders
sce <- read10xCounts("filtered")

# TEMPORARY object for cluster info only
sce_tmp <- logNormCounts(sce)
sce_tmp <- runPCA(sce_tmp)
sce_tmp <- buildSNNGraph(sce_tmp, use.dimred = "PCA")

clusters <- igraph::cluster_louvain(sce_tmp)$membership

# Attach cluster info
sce$cluster <- clusters

# Run DecontX: # "strong" for in vivo samples, default for cultured samples 
sce_strong <- decontX(sce, z = sce$cluster, delta = c(2, 14), estimateDelta = FALSE)
# sce <- decontX(sce, z = sce$cluster)


# switch to gene symbols from ensemble
symbols <- rowData(sce_strong)$Symbol
keep <- !is.na(symbols) & symbols != ""
sce_strong <- sce_strong[keep, ]
rownames(sce_strong) <- make.unique(symbols[keep])

# inspect contamination
summary(colData(sce_strong)$decontX_contamination)
hist(colData(sce_strong)$decontX_contamination, breaks = 50,
     main = "DecontX contamination distribution",
     xlab = "Estimated contamination fraction")

umap <- reducedDim(sce_strong, "decontX_UMAP")
plotDimReduceCluster(x = sce_strong$decontX_clusters,
                     dim1 = umap[, 1], dim2 = umap[, 2])
plotDecontXContamination(sce_strong)

markers <- c("RHO", "CRX", "GRM6", "ONECUT1", "VIM", "ARR3")
#markers <- c("ONECUT1", "GAD1", "SLC6A9", "GRM6", "AIF1", "RBPMS")
#markers <- c("AIF1", "PTPRC", "GRIK1", "GFAP", "ARR3")

sce_strong <- logNormCounts(sce_strong) # keep in mind, you lognormd
plotDimReduceFeature(as.matrix(logcounts(sce_strong)),
                     dim1 = umap[,1],
                     dim2 = umap[,2],
                     features = markers,
                     exactMatch = TRUE)

# visu annotate clusters
# Extract UMAP coordinates and cluster assignments
umap_df <- data.frame(
  UMAP1 = umap[,1],
  UMAP2 = umap[,2],
  Cluster = factor(sce_strong$cluster)
)

# Compute cluster centers (medians)
centroids <- umap_df %>%
  group_by(Cluster) %>%
  summarize(
    UMAP1 = median(UMAP1),
    UMAP2 = median(UMAP2)
  )

# Plot UMAP points colored by cluster with labels at centroids
ggplot(umap_df, aes(x = UMAP1, y = UMAP2, color = Cluster)) +
  geom_point(size = 0.5, alpha = 0.8) +
  geom_text_repel(data = centroids, 
                  aes(x = UMAP1, y = UMAP2, label = Cluster),
                  color = "black",
                  fontface = "bold",
                  size = 5,
                  box.padding = 0.5,
                  max.overlaps = Inf) +
  theme_classic() +
  labs(title = "UMAP with Cluster Labels")


# create mappings
cellTypeMappings <- list(
  Rods = c(3,6,9),        
  Cones = c(4),            
  MullerGlia = c(1,5,13),
  Other=c(8,12),
  Bipolar = c(7,10),      
  Microglia = 11,
  Hori_Ama_RGC = c(2)
)

# create list
markers <- list(
  Rods = c("RHO", "GNAT1", "NRL", "CRX"),
  Cones = c("ARR3", "OPN1LW", "OPN1MW"),
  MullerGlia = c("VIM", "GLUL", "RLBP1"),
  Bipolar = c("GRM6", "TRPM1", "GRIK1"),
  Amacrine = c("GAD1", "SLC6A9"),
  Horizontal = c("ONECUT1", "LHX1"),
  Microglia = c("HEXB", "AIF1")
)

# plot changes after corr
plotDecontXMarkerPercentage(sce_strong,
                            markers = markers,
                            groupClusters = cellTypeMappings,
                            assayName = c("counts", "decontXcounts"))
ggsave(filename = "Sample_XYZ_decont_effect.png")


#################################################################################
# check result in seurat
Sample_XYZ <- CreateSeuratObject(counts = round(decontXcounts(sce_strong)))

Sample_XYZ$orig.ident <- "Sample_XYZ"
Sample_XYZ$sample_id  <- "Sample_XYZ"

# --------------------------
# base  QC
# --------------------------
Sample_XYZ[["percent.mt"]] <- PercentageFeatureSet(Sample_XYZ, pattern = "^MT-")

#same rule for all in vivo
#qc_rules <- list(
#  In_vivo = list(
#    nFeature = c(300, 3000),
#    nCount   = c(300, 10000),
#    mt       = 10
#  )
#)
# rule for culture
qc_rules <- list(
  Culture = list(
    nFeature = c(300, 6000),
    nCount   = c(300, 25000),
    mt       = 15
  )
)

sample_type <- "Culture"
qc <- qc_rules[[sample_type]]

Sample_XYZ <- subset(
  Sample_XYZ,
  subset =
    nFeature_RNA >= qc$nFeature[1] &
    nFeature_RNA <= qc$nFeature[2] &
    nCount_RNA   >= qc$nCount[1] &
    nCount_RNA   <= qc$nCount[2] &
    percent.mt   <= qc$mt
)

# --------------------------
#  normi 
# --------------------------
Sample_XYZ <- NormalizeData(Sample_XYZ)
Sample_XYZ <- FindVariableFeatures(Sample_XYZ)
Sample_XYZ <- ScaleData(Sample_XYZ)

# --------------------------
# 5. PCA, neighbors, clustering, UMAP
# --------------------------
Sample_XYZ <- RunPCA(Sample_XYZ, verbose = FALSE)
Sample_XYZ <- FindNeighbors(Sample_XYZ, dims = 1:30)
Sample_XYZ <- FindClusters(Sample_XYZ, resolution = 0.5, random.seed = 12345)
Sample_XYZ <- RunUMAP(Sample_XYZ, dims = 1:30, seed.use = 12345)

# --------------------------
# 6. Quick visualization of clusters
# --------------------------
DimPlot(Sample_XYZ, reduction = "umap", label = TRUE) + ggtitle("Clusters")

# --------------------------
# 7. Quick visualization of rod contamination
# --------------------------
# Assuming RHO is the rod marker
FeaturePlot(
  Sample_XYZ,
  features = c("RHO"),
  reduction = "umap",
  cols = c("lightgrey", "red")
) + ggtitle("RHO (rod) expression after DecontX")

FeaturePlot(Sample_XYZ,
            features = c("ASCL1"), pt.size = 1, order = T)


# --------------------------
# 8. Doublet flagging and removal
# --------------------------
SC <- as.SingleCellExperiment(Sample_XYZ) 

SC <- scDblFinder(SC, samples="orig.ident", clusters ="seurat_clusters")
table(SC$scDblFinder.class)
all(colnames(SC) == colnames(Sample_XYZ))

Sample_XYZ$scDblFinder_class <- SC$scDblFinder.class
Sample_XYZ$scDblFinder_score <- SC$scDblFinder.score
Sample_XYZ$scDblFinder_weighted <- SC$scDblFinder.weighted
table(Sample_XYZ$scDblFinder_class)

DimPlot(
  Sample_XYZ,
  group.by = "scDblFinder_class",
  reduction = "umap",
  cols = c("lightgrey", "red")
)

# make filtered object
Sample_XYZ_corrDBLfilt <- subset(Sample_XYZ, subset = scDblFinder_class == "singlet")
Sample_XYZ_corrDBLfilt$sample_id

# but also keep and save non-filtered, for QC and whatnot
saveRDS(Sample_XYZ, file = "D1J_decontX.RDS")
saveRDS(Sample_XYZ_corrDBLfilt, file = "D1J_decontXfiltDBL.RDS")

writeLines(capture.output(sessionInfo()), "sessionInfo.txt")
