library(dplyr)
library(ggplot2)
library(ggrepel)

#full data
umap_df <- as.data.frame(Embeddings(merged, "umap"))
umap_df$cell_type <- merged$Final_celltypes  
umap_df$Group <- merged$Group

# set positions
label_positions <- umap_df %>%
  group_by(cell_type) %>%
  summarise(umap_1 = median(umap_1), umap_2 = median(umap_2))

# with group
#label_positions <- umap_df %>%
#  group_by(Group, cell_type) %>%
#  summarise(umap_1 = median(umap_1), umap_2 = median(umap_2), .groups = "drop") %>%
#  filter(Group == "In_vivo")

################################################################################

celltype_colors <- c(
  "Rod" = "#006d2c",            
  "Muller" = "#6a5acd",        
  "Rod_bipolar" = "#b2df8a",       
  "Cone" = "#e41a1c",         
  "ON_cone_bipolar-1" = "gold1", 
  "ON_cone_bipolar-2" = "#a65628", 
  "ON_cone_bipolar-3" = "orange3",    
  "OFF_cone_bipolar-1" = "#ff7f00",    
  "OFF_cone_bipolar-2" = "darksalmon",
  "OFF_cone_bipolar-3" = "darkred",
  "Amacrine_1" = "dodgerblue",     
  "Amacrine_2" = "blue",# 
  "Horizontal_1" = "magenta",   # 
  "Horizontal_2" = "hotpink",   # 
  "Astroglia" = "navy",         #
  "Microglia" = "#1f9ba8",      # 
  "Mixed_vascular" = "lightgrey"    # 
)



################################################################################



### full UMAP
ggplot(umap_df, aes(x = umap_1, y = umap_2, color = cell_type)) +
  geom_point(size = 0.2) +
  geom_label_repel(data = label_positions,
                   aes(label = cell_type, x = umap_1, y = umap_2),
                   alpha = 0.8,
                   force=50,
                   size = 4,  
                   fill = "white",        # background color
                   color = "black",       # text color
                   box.padding = 1,
                   point.padding = 0.8,
                   label.size = 0.5,
                   label.r = unit(0.5, "lines"),
                   segment.color = "grey50",
                   max.overlaps = 1000) +
  theme_void() +
  theme(legend.position = "none") + scale_color_manual(values = celltype_colors)
ggsave(filename = "DecontX_fulldata_UMAp_with_labels.png",
       dpi=300,
       bg = "white",
       width = 8,
       height = 8)


### no labels
ggplot(umap_df, aes(x = umap_1, y = umap_2, color = cell_type)) +
  geom_point(size = 0.2) +
  theme_classic() +
  theme(
    legend.position = "none",
    strip.text = element_text(size = 16, face = "bold", color = "black"),
    strip.background = element_rect(fill = "grey90", color = "black"),
    axis.ticks = element_blank(),             # remove tick marks
    axis.text = element_blank(),              # remove tick labels
    panel.grid = element_blank(),              # remove grid lines (optional)
    axis.title = element_text(size = 17),
  )+
  theme(legend.position = "none") + scale_color_manual(values = celltype_colors)
ggsave(filename = "DecontX_fulldata_UMAp_no_labels.png",
       dpi=300,
       bg = "white",
       width = 8,
       height = 8)


# split by group:
# igazabol erre nem tennek feliratokat, hanem mellé egy db cell type lista legendet
ggplot(umap_df, aes(x = umap_1, y = umap_2, color = cell_type)) +
  geom_point(size = 0.2) +
  scale_color_manual(values = celltype_colors) +
  facet_wrap(~ Group) +  # split by group
  theme_bw() +
  theme(
    legend.position = "none",
    strip.text = element_text(size = 16, face = "bold", color = "black"),
    strip.background = element_rect(fill = "grey90", color = "black"),
    axis.ticks = element_blank(),             # remove tick marks
    axis.text = element_blank(),              # remove tick labels
    panel.grid = element_blank(),              # remove grid lines (optional)
    axis.title = element_text(size = 17),
    )+
  theme(legend.position = "none")
ggsave(filename = "FINAL_UMAP2_byGroup.png",
       dpi=300,
       bg = "white",
       width = 16,
       height = 10)
################################################################################

# MULLER UMAP


#muller subset
umap_df <- as.data.frame(Embeddings(mullers, "umap"))
umap_df$cell_type <- mullers$seurat_clusters

# set positions
label_positions <- umap_df %>%
  group_by(cell_type) %>%
  summarise(umap_1 = median(umap_1), umap_2 = median(umap_2))

mullercolors1 <- c( "Muller1" = "#a6cee3", 
                    "Muller2" = "#7fbcd2",
                    "Muller3" = "#589ed0",
                    "Muller4" = "#3b73b8",
                    "Muller5" = "#6a5acd",
                    "Muller6" = "#9370db")

mullercolors2 <- c("0" = "darkturquoise", 
                   "1" = "dodgerblue",
                   "2" = "blue",
                   "3" = "purple",
                   "4" = "magenta",
                   "5" = "orange")


ggplot(umap_df, aes(x = umap_1, y = umap_2, color = cell_type)) +
  geom_point(size = 0.6) +
  geom_label_repel(data = label_positions,
                   aes(label = cell_type, x = umap_1, y = umap_2),
                   alpha = 0.9,
                   size = 10,  
                   fill = "white",        # background color
                   color = "black",       # text color
                   box.padding = 0.3,
                   point.padding = 0.6,
                   label.size = 0.5,
                   label.r = unit(0.2, "lines"),
                   segment.color = "grey50",
                   max.overlaps = 1000) +
  theme_void() +
  theme(legend.position = "none") + scale_color_manual(values = mullercolors2)
ggsave(filename = "DECONTX_MULLER_UMAP.png",
       dpi=300,
       bg = "white",
       width = 250,
       height = 250,
       units='mm')


saveRDS(merged, file = "RETINA_FULL_FINAL.RDS")
saveRDS(mullers, file = "RETINA_MULLERS_FINAL.RDS")

Idents(mullers) <- "Group"


DimPlot(mullers, group.by = "Group", pt.size = 1)+
  theme_classic() +
  theme(
    legend.position = "none",
    #strip.text = element_text(size = 26, face = "bold", color = "black"),
    #strip.background = element_rect(fill = "white", color = "black"),
    axis.ticks = element_blank(),             # remove tick marks
    axis.text = element_blank(),              # remove tick labels
    panel.grid = element_blank(),              # remove grid lines (optional)
    axis.title = element_text(size = 20),
  )+
  theme(legend.position = "none")
ggsave(filename = "DECONTX_MULLER_UMAP_integr_by_Group.png",
       dpi=300,
       bg = "white",
       width = 250,
       height = 250,
       units='mm')
