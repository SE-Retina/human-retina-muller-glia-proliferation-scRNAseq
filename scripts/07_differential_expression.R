# --------------------------
# marker and between-group DEG analyses on subsetted and re-analyzed Müller glia subset
# author: Teadora Tyler
# --------------------------
library(Seurat)
library(MAST)
library(tidyverse)

# make sure layers are joined
# use RNA assay for DE
DefaultAssay(mullers) <- "RNA"



# 1. MG subcluster marker genes

Idents(mullers) <- "seurat_clusters"
markers_mast <- FindAllMarkers(
  mullers,
  only.pos = T,
  test.use = "MAST",
  logfc.threshold = 0.1,
  min.pct = 0.1
)
write.csv(markers_mast, file = "MG_subcluster_markers_MAST.csv")





# 2. Between conditions: test both MAST and pseudobulk, report pseudobulk in manuscript for better robustness

Idents(mullers) <- "Group"


# Aggregate pseudobulk expression
pseudo_muller <- AggregateExpression(
  mullers,
  assays = "RNA",
  return.seurat = TRUE,
  group.by = c("Group", "orig.ident")
)

Idents(pseudo_muller) <- "Group"
table(pseudo_muller$Group)
table(pseudo_muller$Group, pseudo_muller$sample_id)

pseudomarkers_CI <- FindMarkers(
  object = pseudo_muller,
  ident.1 = "Control",
  ident.2 = "In_vivo",
  test.use = "DESeq2",
  min.cells.group = 1
)


pseudomarkers_TI <- FindMarkers(
  object = pseudo_muller,
  ident.1 = "Treated",
  ident.2 = "In_vivo",
  test.use = "DESeq2",
  min.cells.group = 1
)


pseudomarkers_TC <- FindMarkers(
  object = pseudo_muller,
  ident.1 = "Treated",
  ident.2 = "Control",
  test.use = "DESeq2",
  min.cells.group = 1
)

write.csv(pseudomarkers_CI, file = "decontX_mullerDEGs_pseudobulk_CTRvsInvivo.csv")
write.csv(pseudomarkers_TI, file = "decontX_mullerDEGs_pseudobulk_TreatedvsInvivo.csv")
write.csv(pseudomarkers_TC, file = "decontX_mullerDEGs_pseudobulk_TreatedvsCTR.csv")

### also check between-group via MAST, observe and compare
# pseudobulk DESeq2 used for final reporting, more rigorous/better control of false positives

mastDEGs_CI <- FindMarkers(
  mullers,
  ident.1 = "Control",
  ident.2 = "In_vivo",
  test.use = "MAST",
  logfc.threshold = 0.1,
  min.pct = 0.1
)


mastDEGs_TI <- FindMarkers(
  mullers,
  ident.1 = "Treated",
  ident.2 = "In_vivo",
  test.use = "MAST",
  logfc.threshold = 0.1,
  min.pct = 0.1
)


mastDEGs_TC <- FindMarkers(
  mullers,
  ident.1 = "Treated",
  ident.2 = "Control",
  test.use = "MAST",
  logfc.threshold = 0.1,
  min.pct = 0.1
)

write.csv(mastDEGs_CI, file = "decontX_mullerDEGs_MAST_CTRvsInvivo.csv")
write.csv(mastDEGs_TI, file = "decontX_mullerDEGs_MAST_TreatedvsInvivo.csv")
write.csv(mastDEGs_TC, file = "decontX_mullerDEGs_MAST_TREATEDVSCTR.csv")

