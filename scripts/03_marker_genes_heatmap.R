########################################################################
### Create marker gene heatmap, Figure 6
### ! Average expression per cell type (used for visualization only)
########################################################################


library(pheatmap)
library(dplyr)
library(grid)
library(gridExtra)
library(viridis)


table(Idents(merged))
Idents(merged) <- "Main_celltypes"
scaled_expr_mat <- GetAssayData(merged,
                                assay = "SCT",
                                slot = "data")

genes_of_interest <- c("RHO", "GNAT1", "SAG", 
                       "VIM", "RLBP1", "SOX9", "GFAP", "GJA1", "PRKCA",
                       "GRM6", "LRTM1", "TRPM1", "GRIK1",
                       "ARR3", "PDE6H", "OPN1MW", 
                       "GAD1", "SLC6A9", "TFAP2B",
                       "ONECUT1", "ONECUT2", "LHX1",
                       "CX3CR1", "AIF1", "PTPRC",
                       "TAGLN", "ACTA2", "EGFL7")

missing_genes <- genes_of_interest[!genes_of_interest %in% rownames(scaled_expr_mat)]
if (length(missing_genes) > 0) {
  message("Missing genes: ", paste(missing_genes, collapse = ", "))
}

scaled_expr_mat_subset <- scaled_expr_mat[genes_of_interest, ]
dim(scaled_expr_mat_subset)
class(scaled_expr_mat)
class(scaled_expr_mat[genes_of_interest, ])

group_info <- merged@meta.data %>%
  dplyr::select(Main_celltypes) %>%
  rownames_to_column("Cell_ID")

group_levels <- c("Rod", 
                  "Muller", 
                  "Astroglia", 
                  "Rod_bipolar",
                  "ON_cone_bipolar",  
                  "OFF_cone_bipolar", 
                  "Cone",
                  "Amacrine", 
                  "Horizontal", 
                  "Microglia", 
                  "Mixed_vascular")

group_info$Main_celltypes <- factor(group_info$Main_celltypes,
                                levels = group_levels)
scaled_expr_mat_subset <- as.matrix(scaled_expr_mat_subset)
expr_df <- as.data.frame(t(scaled_expr_mat_subset))
expr_df$Main_celltypes <- group_info$Main_celltypes[match(rownames(expr_df), 
                                                    group_info$Cell_ID)]
average_expr <- expr_df %>%
  group_by(Main_celltypes) %>%
  summarise(across(where(is.numeric), mean, na.rm = TRUE)) %>%
  column_to_rownames("Main_celltypes")

sum(is.na(match(rownames(expr_df), group_info$Cell_ID)))

# Transpose back: genes as rows
average_expr_t <- t(average_expr)
plot_mat <- average_expr_t[genes_of_interest, ]
breaks <- seq(-1, 2, length.out = 101)
#colors <- colorRampPalette(c("blue", "white", "red"))(100)
#colors <- colorRampPalette(c("#2166ac", "white", "#f46d43", "#b2182b"))(100)

annotation_col <- data.frame(Cell_Type = colnames(plot_mat))
rownames(annotation_col) <- colnames(plot_mat)
ann_colors <- list(Cell_Type = cell_type_colors)

ph <- pheatmap(plot_mat,
         cluster_rows = FALSE,
         cluster_cols = FALSE,  
         scale = "row",        # row scaling applied for visualization only; absolute expression differences distorted
         color = viridis(100),
         breaks = breaks,
         fontsize_row = 13,
         show_colnames = FALSE)


save_pheatmap_png <- function(x, filename, width=800, height=1000, res = 200) {
  png(filename, width = width, height = height, res = res)
  grid::grid.newpage()
  grid::grid.draw(x$gtable)
  dev.off()
}

save_pheatmap_png(ph, "Figure6_marker_heatmap.png")
