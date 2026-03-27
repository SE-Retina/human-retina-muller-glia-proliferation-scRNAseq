########################################################################
### Jensen–Shannon divergence-based analysis of 
### pseudobulk Müller glia transcriptomes with PERMANOVA and dispersion assessment
########################################################################

library(Seurat)
library(Matrix)
library(dplyr)
library(philentropy)
library(vegan)
library(ggplot2)

set.seed(1)

# -----------------------------
# 1. Input extraction
# -----------------------------

DefaultAssay(mullers) <- "RNA"
#make sure layers are joined!
#mullers <- JoinLayers(mullers)

counts <- GetAssayData(mullers, slot = "counts", assay = "RNA")
meta <- mullers@meta.data

stopifnot(ncol(counts) == nrow(meta))
stopifnot(all(colnames(counts) == rownames(meta)))

cat("Cells:", ncol(counts), "Genes:", nrow(counts), "\n")

# -----------------------------
# 2. Safe pseudobulk aggregation (sample-level)
# -----------------------------

aggregate_pseudobulk <- function(mat, sample_vec) {
  stopifnot(length(sample_vec) == ncol(mat))
  
  sample_vec <- as.character(sample_vec)
  groups <- split(seq_along(sample_vec), sample_vec)
  
  pb <- lapply(groups, function(idx) {
    Matrix::rowSums(mat[, idx, drop = FALSE])
  })
  
  pb <- do.call(cbind, pb)
  
  # enforce stable naming
  colnames(pb) <- names(groups)
  rownames(pb) <- rownames(mat)
  
  pb
}

pb_counts <- aggregate_pseudobulk(counts, meta$orig.ident)

# -----------------------------
# 3. Sample metadata 
# -----------------------------

sample_meta <- meta %>%
  dplyr::select(orig.ident, Group) %>%
  distinct(orig.ident, .keep_all = TRUE) %>%
  as.data.frame()

rownames(sample_meta) <- sample_meta$orig.ident
sample_meta <- sample_meta[match(colnames(pb_counts), sample_meta$orig.ident), ]
stopifnot(all(sample_meta$orig.ident == colnames(pb_counts)))


sample_meta$Group <- droplevels(factor(sample_meta$Group))


# -----------------------------
# Convert to probability distributions (sample-level)
# -----------------------------

pb_prob <- pb_counts + 1e-6
pb_prob <- sweep(pb_prob, 2, Matrix::colSums(pb_prob), "/")

stopifnot(all(abs(colSums(pb_prob) - 1) < 1e-8))

# -----------------------------
# 6. Jensen–Shannon divergence (samples)
# -----------------------------

jsd_mat <- philentropy::JSD(t(pb_prob), unit = "log2")
jsd_dist <- as.dist(sqrt(jsd_mat))

# -----------------------------
# 7. PERMANOVA + dispersion
# -----------------------------

adonis_res <- adonis2(jsd_dist ~ Group,
                      data = sample_meta,
                      permutations = 4999)

bd <- betadisper(jsd_dist, sample_meta$Group)

cat("\n--- PERMANOVA ---\n")    ### significant
print(adonis_res)

cat("\n--- Betadispersion ---\n") ### NOT significant
print(anova(bd))
print(permutest(bd))

# -----------------------------
# 8. MDS embedding (stable)
# -----------------------------

mds <- cmdscale(jsd_dist, k = 2)

plot_df <- data.frame(
  MDS1 = mds[,1],
  MDS2 = mds[,2],
  Group = sample_meta$Group
)

# -----------------------------
# 9. Group-level JSD (CENTROID OF SAMPLE DISTRIBUTIONS)
# -----------------------------

group_levels <- levels(droplevels(sample_meta$Group))

pb_group <- matrix(
  NA_real_,
  nrow = nrow(pb_prob),
  ncol = length(group_levels),
  dimnames = list(rownames(pb_prob), group_levels)
)

for (g in group_levels) {
  cols <- rownames(sample_meta)[sample_meta$Group == g]
  pb_group[, g] <- rowMeans(pb_prob[, cols, drop = FALSE])
}


rownames(pb_group) <- rownames(pb_prob)
colnames(pb_group) <- group_levels

# normalize again 
pb_group <- sweep(pb_group, 2, colSums(pb_group), "/")

stopifnot(all(abs(colSums(pb_group) - 1) < 1e-6))

# JSD between GROUP distributions
jsd_group <- philentropy::JSD(t(pb_group), unit = "log2")
jsd_group_dist <- sqrt(jsd_group)

colnames(jsd_group_dist) <- rownames(jsd_group_dist) <- group_levels

# -----------------------------
# 10. Pairwise group distances (safe indexing)
# -----------------------------

pair_vals_group <- combn(group_levels, 2, function(x) {
  jsd_group_dist[x[1], x[2]]
})
names(pair_vals_group) <- combn(group_levels, 2, function(x) paste(x, collapse = "_vs_"))

# -----------------------------
# 11. Plot annotation
# -----------------------------

subtitle_text <- sprintf(
  paste0(
    "PERMANOVA R² = %.3f, p = %.4g | Dispersion p = %.3f\n",
    "Group JSD: %s"
  ),
  adonis_res$R2[1],
  adonis_res$`Pr(>F)`[1],
  permutest(bd)$tab[1, "Pr(>F)"],
  paste(names(pair_vals_group),
        sprintf("%.3f", pair_vals_group),
        collapse = " | ")
)

# -----------------------------
# 12. Visualization
# -----------------------------

ggplot(plot_df, aes(MDS1, MDS2, color = Group)) +
  stat_ellipse(type = "norm", linetype = "dashed", linewidth = 1.1, alpha = 0.4) +
  geom_point(size = 2.5, alpha = 0.9) +
  scale_color_manual(values = c(
    Control = "forestgreen",
    Treated = "#0072B2",
    In_vivo = "firebrick"
  )) +
  labs(
    x = "MDS1",
    y = "MDS2",
    title = "Jensen–Shannon divergence (pseudobulk transcriptomes)",
    subtitle = subtitle_text
  ) +
  theme_classic(base_size = 13) +
  theme(
    legend.position = "top",
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5)
  )

