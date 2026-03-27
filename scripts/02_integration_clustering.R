# preprocessing after decontamination, doublet removal, and basic QC
# basic QC was done already (in: 1_DecontX_ScdblFinder_persample.R)
# keep in mind for visualization: RNA layer has been normalized via NormalizeData protocol for quick clustering
# author: Teadora Tyler

library(celda)
library(scDblFinder)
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
library(Matrix)
library(ggplot2)
library(ggrepel)
library(presto)
options(future.globals.maxSize = 14 * 1024^3)
set.seed(12345)

# --------------------------
# Load files
# --------------------------

sample_files <- list.files("Data_decontX", pattern = "filtDBL.RDS", full.names = TRUE)
sample_files
seurat_list <- lapply(sample_files, readRDS)


# --------------------------
# Add group based on experimental design metadata
# --------------------------


group_map <- c(
  # Control
  Sample_745 = "Control", Sample_746 = "Control", Sample_747 = "Control",
  Sample_762 = "Control", Sample_763 = "Control", Sample_764 = "Control",
  Sample_769 = "Control", Sample_770 = "Control",
  
  #Treated
  Sample_748 = "Treated",
  Sample_749 = "Treated",
  Sample_750 = "Treated",
  Sample_765 = "Treated",
  Sample_766 = "Treated",
  Sample_767 = "Treated",
  Sample_771 = "Treated",
  Sample_772 = "Treated",
  Sample_773 = "Treated",
  
  
  # In vivo samples
  Sample_D1A = "In_vivo", Sample_D1B = "In_vivo", Sample_D1C = "In_vivo",
  Sample_D1D = "In_vivo", Sample_D1E = "In_vivo", Sample_D1F = "In_vivo",
  Sample_D1G = "In_vivo", Sample_D1H = "In_vivo",
  Sample_D1J = "In_vivo", Sample_D1K = "In_vivo", Sample_D1M = "In_vivo",
  Sample_D1N = "In_vivo", Sample_D1O = "In_vivo", Sample_D1P = "In_vivo",
  Sample_D3A = "In_vivo", Sample_D3B = "In_vivo", Sample_D3C = "In_vivo",
  Sample_D3D = "In_vivo",
  Sample_D4A = "In_vivo", Sample_D4B = "In_vivo", Sample_D4C = "In_vivo",
  Sample_D4D = "In_vivo", Sample_D4E = "In_vivo", Sample_D4F = "In_vivo",
  Sample_D4G = "In_vivo"
)


seurat_list <- lapply(seurat_list, function(obj) {
  
  stopifnot(length(unique(obj$sample_id)) == 1)
  
  sid <- trimws(as.character(unique(obj$sample_id)))
  
  if (length(sid) != 1)
    stop("Multiple sample_ids detected")
  
  if (!sid %in% names(group_map))
    stop(paste("No match in group_map for:", sid))
  
  obj$Group <- group_map[[sid]]
  
  obj
})


# verify 
table(is.na(seurat_list[[12]]$Group))
table(vapply(seurat_list, function(x) unique(x$Group), character(1)))



# --------------------------
# Merge & normalize
# --------------------------

merged <- merge(
  x = seurat_list[[1]],
  y = seurat_list[-1],
  add.cell.ids = NULL
)
DefaultAssay(merged)
merged[["RNA"]] <- JoinLayers(merged[["RNA"]])

merged[["RNA"]] <- split(
  merged[["RNA"]],
  f = merged$sample_id
)

Layers(merged[["RNA"]])

merged <- SCTransform(
  merged,
  assay = "RNA",
  vst.flavor = "v2",
  method = "glmGamPoi",
  vars.to.regress = "percent.mt",
  variable.features.n = 3000,
  return.only.var.genes = FALSE,
  conserve.memory = T,
  verbose = TRUE
)

# --------------------------
# PCA, UMAP, and clustering
# --------------------------

merged <- RunPCA(
  merged,
  npcs = 50,
  verbose = FALSE
)
ElbowPlot(merged) # inspect, choice: first 30 PCs will be considered

# integration
merged <- IntegrateLayers(
  object = merged,
  method = HarmonyIntegration,
  orig.reduction = "pca",
  new.reduction = "harmony",
  assay = "SCT",
  verbose = FALSE
)


# clustering
merged <- FindNeighbors(
  merged,
  reduction = "harmony",
  dims = 1:30
)

merged <- FindClusters(
  merged,
  resolution = 0.6    # check with different resolutions, 0.6 was optimal
)

merged <- RunUMAP(
  merged,
  reduction = "harmony",
  dims = 1:30
)

### quick check
table(merged$seurat_clusters, merged$sample_id)
table(merged$seurat_clusters, merged$Group)
Layers(merged)
Layers(merged[["RNA"]])


# dont forget to rejoin layers before DEG analysis!! 
#merged[["RNA"]] <- JoinLayers(merged[["RNA"]])

# --------------------------
# Add cell type score modules
# --------------------------

merged <- AddModuleScore(
  merged,
  features = list(c("VIM", "GLUL", "RLBP1", "SLC1A3")),
  name = "Muller_Score"
)

merged <- AddModuleScore(
  merged,
  features = list(c("RHO", "SAG", "GNAT1", "NRL", "PDE6G", "GNGT1")),
  name = "Rod_Score"
)

merged <- AddModuleScore(
  merged,
  features = list(c("ARR3", "PDE6H", "OPN1MW", "CNGA3", "GNAT2", "GUCA1C")),
  name = "Cone_Score"
)

merged <- AddModuleScore(
  merged,
  features = list(c("PRKCA", "GRM6", "TRPM1", "LRTM1", "VSX1")),
  name = "Bipolar_Score"
)

merged <- AddModuleScore(
  merged,
  features = list(c("AIF1", "CX3CR1", "P2RY12")),
  name = "Microglia_Score"
)

merged <- AddModuleScore(
  merged,
  features = list(c("ONECUT1", "ONECUT2", "LHX1")),
  name = "Horizontal_Score"
)

merged <- AddModuleScore(
  merged,
  features = list(c("GAD1", "GAD2", "SLC6A9")),
  name = "Amacrine_Score"
)

TRANSITION2_genes <- c(
  "ASCL1",
  "SOX2",
  "NEUROG2",  # early neurogenic TF
  "NEUROD1"  # photoreceptor / bipolar differentiation
)

merged <- AddModuleScore(
  merged,
  features = list(TRANSITION2_genes),
  name = "TransiProli_Score"
)

#check
grep("_Score", colnames(merged@meta.data), value = TRUE)

# saving checkpoint
# saveRDS(merged, file = "decontX_merged_furtherfiltered.RDS")

# --------------------------
# Cell type score based filtering (thresholds listed in Supplementary table XY!)
# iterative subsetting performed to manage memory usage while enabling manual inspection
# --------------------------

DimPlot_scCustom(merged)

md <- merged@meta.data
md$Cell_ID <- rownames(md)

rod_threshold <- 0.2
muller_threshold  <- 0.3
cone_threshold  <- 0.3
bipolar_threshold <- 0.3
horizontal_threshold <- 0.3
microglia_threshold <- 0.3
amacrine_threshold <- 0.3
transitional_threshold <- 0.1

# iteratively select active pairs, inspect flagged cells, 
cells_remove <- rownames(md)[
   #md$Rod_Score1 > rod_threshold &
   #md$Muller_Score1 > muller_threshold &
   #md$Cone_Score1 > cone_threshold &
   #md$Bipolar_Score1 > bipolar_threshold &
   #md$Horizontal_Score1 > horizontal_threshold &
   #md$Microglia_Score1 > microglia_threshold &
   #md$Amacrine_Score1 > amacrine_threshold &
   #md$seurat_clusters == 0 
   #md$TransiProli_Score1 < transitional_threshold 
    
]

# inspect flagged cells
DimPlot(merged,
        split.by = "Group",
        cells.highlight = cells_remove,
        label = TRUE,
        cols.highlight = "red",
        cols = "grey70",
        sizes.highlight = 2) +
  theme_minimal() +
  theme(axis.text = element_blank(),
        axis.ticks = element_blank(),
        axis.title = element_blank(),
        plot.title = element_text(size = 16),
        legend.position = "none")

# how many cells flagged?
length(cells_remove)

cells_keep <- setdiff(colnames(merged), cells_remove)
length(cells_keep)
rm(md)
gc()

# remove flagged cells
merged <- merged[, cells_keep]

#### iteratively do this for all cell types and all clusters, closely inspecting potentially transitioning cells: contamination, or biological signal?

# saving checkpoint
# saveRDS(merged, file = "decontX_mergedfull_filtered.RDS")


# --------------------------
# Re-analyze after substantial filtering
# --------------------------

DefaultAssay(merged) <- "RNA"
merged[["SCT"]] <- NULL  # just in case
gc()

# make sure layers are split by samples 
Layers(merged[["RNA"]])

merged <- SCTransform(
  merged,
  assay = "RNA",
  vst.flavor = "v2",
  method = "glmGamPoi",
  vars.to.regress = "percent.mt",
  variable.features.n = 3000,
  return.only.var.genes = FALSE,
  conserve.memory = T,
  verbose = TRUE
)

DefaultAssay(merged) 

merged <- RunPCA(
  merged,
  npcs = 50,
  verbose = FALSE
)
ElbowPlot(merged)

set.seed(12345)
merged <- IntegrateLayers(
  object = merged,
  method = HarmonyIntegration,
  orig.reduction = "pca",
  new.reduction = "harmony",
  assay = "SCT",
  verbose = FALSE
)

merged <- FindNeighbors(
  merged,
  reduction = "harmony",
  dims = 1:40      ### 40 PCs chosen here for better structure
)

merged <- FindClusters(
  merged,
  resolution = 1.5 ### high resolution chosen for final clustering, in orde to have horizontal, amacrine, bipolar clusters segregated
)

merged <- RunUMAP(
  merged,
  reduction = "harmony",
  dims = 1:40
)

#### final clustering achieved: annotation corresponds to resolution = 1.5 clustering
### annotate clusters

Idents(merged) <- "seurat_clusters"
table(Idents(merged))
merged[['Final_celltypes']] <- dplyr::case_when(
  merged@meta.data$seurat_clusters == '0'  ~ 'Rod',
  merged@meta.data$seurat_clusters == '1'  ~ 'Rod',
  merged@meta.data$seurat_clusters == '2'  ~ 'Rod',  
  merged@meta.data$seurat_clusters == '3'  ~ 'Muller',
  merged@meta.data$seurat_clusters == '4'  ~ 'Muller',
  merged@meta.data$seurat_clusters == '5'  ~ 'Rod_bipolar',
  merged@meta.data$seurat_clusters == '6'  ~ 'Rod',  
  merged@meta.data$seurat_clusters == '7'  ~ 'Muller',
  merged@meta.data$seurat_clusters == '8'  ~ 'Rod',
  merged@meta.data$seurat_clusters == '9'  ~ 'Rod',
  merged@meta.data$seurat_clusters == '10'  ~ 'Rod',
  merged@meta.data$seurat_clusters == '11'  ~ 'Rod',
  merged@meta.data$seurat_clusters == '12'  ~ 'Cone',
  merged@meta.data$seurat_clusters == '13'  ~ 'Rod',
  merged@meta.data$seurat_clusters == '14'  ~ 'Muller',
  merged@meta.data$seurat_clusters == '15'  ~ 'Muller',
  merged@meta.data$seurat_clusters == '16'  ~ 'ON_cone_bipolar-1',
  merged@meta.data$seurat_clusters == '17'  ~ 'OFF_cone_bipolar-1',
  merged@meta.data$seurat_clusters == '18'  ~ 'Muller',
  merged@meta.data$seurat_clusters == '19'  ~ 'Rod_bipolar',
  merged@meta.data$seurat_clusters == '20'  ~ 'Rod',
  merged@meta.data$seurat_clusters == '21'  ~ 'Horizontal_1',
  merged@meta.data$seurat_clusters == '22'  ~ 'OFF_cone_bipolar-2',
  merged@meta.data$seurat_clusters == '23'  ~ 'ON_cone_bipolar-2',
  merged@meta.data$seurat_clusters == '24'  ~ 'ON_cone_bipolar-3',
  merged@meta.data$seurat_clusters == '25'  ~ 'Muller',
  merged@meta.data$seurat_clusters == '26'  ~ 'Rod',
  merged@meta.data$seurat_clusters == '27'  ~ 'Horizontal_2',
  merged@meta.data$seurat_clusters == '28'  ~ 'Muller',
  merged@meta.data$seurat_clusters == '29'  ~ 'Muller',
  merged@meta.data$seurat_clusters == '30'  ~ 'Rod_bipolar',
  merged@meta.data$seurat_clusters == '31'  ~ 'OFF_cone_bipolar-3',
  merged@meta.data$seurat_clusters == '32'  ~ 'Microglia',
  merged@meta.data$seurat_clusters == '33'  ~ 'Mixed_vascular',
  merged@meta.data$seurat_clusters == '34'  ~ 'Astroglia',
  merged@meta.data$seurat_clusters == '35'  ~ 'Amacrine_1',
  merged@meta.data$seurat_clusters == '36'  ~ 'Amacrine_2'
)
Idents(merged) <- "Final_celltypes"
DimPlot(merged, label=T)

Idents(merged) <- "seurat_clusters"
merged[['Main_celltypes']] <- dplyr::case_when(
  merged@meta.data$seurat_clusters == '0'  ~ 'Rod',
  merged@meta.data$seurat_clusters == '1'  ~ 'Rod',
  merged@meta.data$seurat_clusters == '2'  ~ 'Rod',  
  merged@meta.data$seurat_clusters == '3'  ~ 'Muller',
  merged@meta.data$seurat_clusters == '4'  ~ 'Muller',
  merged@meta.data$seurat_clusters == '5'  ~ 'Rod_bipolar',
  merged@meta.data$seurat_clusters == '6'  ~ 'Rod',  
  merged@meta.data$seurat_clusters == '7'  ~ 'Muller',
  merged@meta.data$seurat_clusters == '8'  ~ 'Rod',
  merged@meta.data$seurat_clusters == '9'  ~ 'Rod',
  merged@meta.data$seurat_clusters == '10'  ~ 'Rod',
  merged@meta.data$seurat_clusters == '11'  ~ 'Rod',
  merged@meta.data$seurat_clusters == '12'  ~ 'Cone',
  merged@meta.data$seurat_clusters == '13'  ~ 'Rod',
  merged@meta.data$seurat_clusters == '14'  ~ 'Muller',
  merged@meta.data$seurat_clusters == '15'  ~ 'Muller',
  merged@meta.data$seurat_clusters == '16'  ~ 'ON_cone_bipolar',
  merged@meta.data$seurat_clusters == '17'  ~ 'OFF_cone_bipolar',
  merged@meta.data$seurat_clusters == '18'  ~ 'Muller',
  merged@meta.data$seurat_clusters == '19'  ~ 'Rod_bipolar',
  merged@meta.data$seurat_clusters == '20'  ~ 'Rod',
  merged@meta.data$seurat_clusters == '21'  ~ 'Horizontal',
  merged@meta.data$seurat_clusters == '22'  ~ 'OFF_cone_bipolar',
  merged@meta.data$seurat_clusters == '23'  ~ 'ON_cone_bipolar',
  merged@meta.data$seurat_clusters == '24'  ~ 'ON_cone_bipolar',
  merged@meta.data$seurat_clusters == '25'  ~ 'Muller',
  merged@meta.data$seurat_clusters == '26'  ~ 'Rod',
  merged@meta.data$seurat_clusters == '27'  ~ 'Horizontal',
  merged@meta.data$seurat_clusters == '28'  ~ 'Muller',
  merged@meta.data$seurat_clusters == '29'  ~ 'Muller',
  merged@meta.data$seurat_clusters == '30'  ~ 'Rod_bipolar',
  merged@meta.data$seurat_clusters == '31'  ~ 'OFF_cone_bipolar',
  merged@meta.data$seurat_clusters == '32'  ~ 'Microglia',
  merged@meta.data$seurat_clusters == '33'  ~ 'Mixed_vascular',
  merged@meta.data$seurat_clusters == '34'  ~ 'Astroglia',
  merged@meta.data$seurat_clusters == '35'  ~ 'Amacrine',
  merged@meta.data$seurat_clusters == '36'  ~ 'Amacrine'
)

Idents(merged) <- "Main_celltypes"

DefaultAssay(merged) <- "RNA"
merged <- JoinLayers(merged)  # formal joining, will actually resplit when subsetting and re-analyzing Müller glia

# saving checkpoint
#saveRDS(merged, file = "decontX_MOREfiltered_merged_labeled.RDS")

# --------------------------
# Müllert glia identification, subset- reanalyisis
# --------------------------

DimPlot(merged, label=T)
mullers <- subset(
  merged,
  subset = seurat_clusters %in% c("3", "4", "7",
                                  "15", "14", "18",
                                  "25", "28", "29")
)

### re-analyize subset

DefaultAssay(mullers) <- "RNA"

mullers[["SCT"]] <- NULL # just in case
Layers(mullers[["RNA"]])

mullers[["RNA"]] <- split(
  mullers[["RNA"]],
  f = mullers$sample_id
)

Layers(mullers[["RNA"]])


# normalize
mullers <- SCTransform(
  mullers,
  assay = "RNA",
  vst.flavor = "v2",
  method = "glmGamPoi",
  vars.to.regress = "percent.mt",
  variable.features.n = 3000,
  return.only.var.genes = FALSE,
  conserve.memory = T,
  verbose = TRUE
)

DefaultAssay(mullers) 


# PCA, integration, clustering

mullers <- RunPCA(
  mullers,
  npcs = 50,
  verbose = FALSE
)
ElbowPlot(mullers)

set.seed(12345)
mullers <- IntegrateLayers(
  object = mullers,
  method = HarmonyIntegration,
  orig.reduction = "pca",
  new.reduction = "harmony",
  assay = "SCT",
  verbose = FALSE
)

mullers <- FindNeighbors(
  mullers,
  reduction = "harmony",
  dims = 1:20
)

mullers <- FindClusters(
  mullers,
  resolution = 0.1
)

mullers <- RunUMAP(
  mullers,
  reduction = "harmony",
  dims = 1:20
)

DimPlot(mullers)

DefaultAssay(mullers) <- "RNA"
mullers <- JoinLayers(mullers)

# saving checkpoint
# saveRDS(mullers, file = "decontX_mullers.RDS")


