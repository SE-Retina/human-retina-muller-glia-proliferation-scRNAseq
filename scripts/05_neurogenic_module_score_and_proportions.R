### Neurogenic gene panel multiple coexpression visualization for Figure 6.

genes <- c(
  "ASCL1","NEUROD1","NEUROG2",   # neurogenic priming
  "LHX4","LHX9","OTX2","VSX2"
)

# -----------------------------
# 1. Extract expression
# -----------------------------
expr <- FetchData(mullers, vars = genes)

# binary detection (heuristic threshold on SCT expression)
expr_detect <- expr > 0.3
gene_score <- rowSums(expr_detect)

# -----------------------------
# 2. Define Müller glia population (intersection gating)
# -----------------------------
mg_expr <- FetchData(mullers, vars = c("SOX9","VIM"))

mg_cells <- rownames(mg_expr)[
  mg_expr$SOX9 > 0.5 &
    mg_expr$VIM  > 0.5
]

# restrict scoring to Müller glia
gene_score_mg <- gene_score[mg_cells]

# -----------------------------
# 3. Define neurogenic MG cells
# -----------------------------
neurogenic_mg_cells <- names(gene_score_mg[gene_score_mg >= 3])

# -----------------------------
# 4. Group-level quantification
# -----------------------------
group_of_cells <- mullers$Group[neurogenic_mg_cells]

neurogenic_counts <- table(group_of_cells)
total_counts <- table(mullers$Group)

# align safely
neurogenic_counts <- neurogenic_counts[names(total_counts)]
neurogenic_counts[is.na(neurogenic_counts)] <- 0

# fraction (% MG cells per group)
percent <- 100 * neurogenic_counts / total_counts

# -----------------------------
# 5. Construct plotting dataframe (computed, no hard-coding)
# -----------------------------
df <- data.frame(
  Group = names(percent),
  Neurogenic_MG_fraction = as.numeric(percent)
)

# -----------------------------
# 6. Formatting for plotting
# -----------------------------
df$Group <- factor(df$Group,
                   levels = c("In_vivo","Control","Treated"),
                   labels = c("Freshly isolated",
                              "Control culture",
                              "Treated culture"))

df_long <- tidyr::pivot_longer(
  df,
  cols = -Group,
  names_to = "Module",
  values_to = "Percent"
)

# -----------------------------
# 7. Plot
# -----------------------------

ggplot(df_long, aes(x = Group, y = Percent, fill = Module)) +
  geom_bar(stat = "identity", position = "dodge") +
  geom_text(
    aes(label = sprintf("%.2f", Percent)),
    position = position_dodge(width = 1),
    vjust = -0.5,
    size = 15
  ) +
  theme_classic() +
  ylim(0, max(df_long$Percent) * 1.2) +
  ylab("% Müller glia") +
  xlab("") +
  scale_fill_brewer(palette = "Set2") +
  theme(
    axis.text = element_text(size = 36),
    axis.title = element_text(size = 36, face = "bold"),
    legend.title = element_text(size = 38),
    legend.text = element_text(size = 36),
    legend.position = "right"
  )


ggsave(filename = "DECONTX_MULLER_BARPLOT_approvedparams_Figure6.png",
       dpi=300,
       bg = "white",
       width = 300,
       height = 300,
       units='mm')


######### percentages of cells expressing genes of interest in total MG population across conditions

library(scCustomize)
Percent_Expressing(seurat_object = mullers, features = c("ASCL1",
                                                         "VSX2",
                                                         "OTX2",
                                                         "NEUROD1",
                                                         "LHX4",
                                                         "LHX9",
                                                         "VSX1",
                                                         "PROX1",
                                                         "PRPH2",
                                                         "GNB3",
                                                         "TUBB3",
                                                         "MAPT",
                                                         "STMN2",
                                                         "SNCG",
                                                         "SYT11",
                                                         "CALB1",
                                                         "CALB2",
                                                         "GAD1",
                                                         "GAD2",
                                                         "GRM6",
                                                         "PRKCA",
                                                         "PCP2",
                                                         "CABP5",
                                                         "GRIK1",
                                                         "GRIK2",
                                                         "GRIK3",
                                                         "RBPMS",
                                                         "GNB1",
                                                         "CRX",
                                                         "PDE6B",
                                                         "NRL"), threshold = 0)

######### percentage of cells co-expressing SOX9 and genes of interest: ASCL1, CALB1, RHO, NRL, NR2E3 (FIG.6 PANEL I)

# Define genes of interest
gene1 <- "SOX9"
gene2 <- "ASCL1" 

# Extract expression from Müller glia subset
expr <- FetchData(mullers, vars = c(gene1, gene2))

# Define thresholds
thresholds <- c(SOX9 = 0.5, ASCL1 = 0.5) 

# Identify SOX9-negative 
selected <- rownames(expr)[
  expr[[gene1]] > thresholds["SOX9"] &
    expr[[gene2]] > thresholds["ASCL1"]
]

# Count per experimental group
selected_count <- table(mullers$Group[selected])
total_count <- table(mullers$Group)

# Align counts
all_groups <- names(total_count)
aligned_counts <- selected_count[all_groups]
aligned_counts[is.na(aligned_counts)] <- 0

# Compute percentage
percent <- aligned_counts / total_count * 100

# Reporting dataframe
df <- data.frame(
  Group = all_groups,
  Double_Count = aligned_counts,
  Total_Cells = total_count[all_groups],
  Percent = percent
)

# Define genes of interest
gene1 <- "SOX9"
gene2 <- "CALB1" 

# Extract expression from Müller glia subset
expr <- FetchData(mullers, vars = c(gene1, gene2))

# Define thresholds
thresholds <- c(SOX9 = 0.5, CALB1 = 0.5) 

# Identify SOX9-negative 
selected <- rownames(expr)[
  expr[[gene1]] > thresholds["SOX9"] &
    expr[[gene2]] > thresholds["CALB1"]
]

# Count per experimental group
selected_count <- table(mullers$Group[selected])
total_count <- table(mullers$Group)

# Align counts
all_groups <- names(total_count)
aligned_counts <- selected_count[all_groups]
aligned_counts[is.na(aligned_counts)] <- 0

# Compute percentage
percent <- aligned_counts / total_count * 100

# Reporting dataframe
df <- data.frame(
  Group = all_groups,
  Double_Count = aligned_counts,
  Total_Cells = total_count[all_groups],
  Percent = percent
)

df

# Define genes of interest
gene1 <- "SOX9"
gene2 <- "RHO" 

# Extract expression from Müller glia subset
expr <- FetchData(mullers, vars = c(gene1, gene2))

# Define thresholds
thresholds <- c(SOX9 = 0.5, RHO = 0.5) 

# Identify SOX9-negative 
selected <- rownames(expr)[
  expr[[gene1]] > thresholds["SOX9"] &
    expr[[gene2]] > thresholds["RHO"]
]

# Count per experimental group
selected_count <- table(mullers$Group[selected])
total_count <- table(mullers$Group)

# Align counts
all_groups <- names(total_count)
aligned_counts <- selected_count[all_groups]
aligned_counts[is.na(aligned_counts)] <- 0

# Compute percentage
percent <- aligned_counts / total_count * 100

# Reporting dataframe
df <- data.frame(
  Group = all_groups,
  Double_Count = aligned_counts,
  Total_Cells = total_count[all_groups],
  Percent = percent
)

df

# Define genes of interest
gene1 <- "SOX9"
gene2 <- "NRL" 

# Extract expression from Müller glia subset
expr <- FetchData(mullers, vars = c(gene1, gene2))

# Define thresholds
thresholds <- c(SOX9 = 0.5, NRL = 0.5) 

# Identify SOX9-negative 
selected <- rownames(expr)[
  expr[[gene1]] > thresholds["SOX9"] &
    expr[[gene2]] > thresholds["NRL"]
]

# Count per experimental group
selected_count <- table(mullers$Group[selected])
total_count <- table(mullers$Group)

# Align counts
all_groups <- names(total_count)
aligned_counts <- selected_count[all_groups]
aligned_counts[is.na(aligned_counts)] <- 0

# Compute percentage
percent <- aligned_counts / total_count * 100

# Reporting dataframe
df <- data.frame(
  Group = all_groups,
  Double_Count = aligned_counts,
  Total_Cells = total_count[all_groups],
  Percent = percent
)

df

# Define genes of interest
gene1 <- "SOX9"
gene2 <- "NR2E3" 

# Extract expression from Müller glia subset
expr <- FetchData(mullers, vars = c(gene1, gene2))

# Define thresholds
thresholds <- c(SOX9 = 0.5, NR2E3 = 0.5) 

# Identify SOX9-negative 
selected <- rownames(expr)[
  expr[[gene1]] > thresholds["SOX9"] &
    expr[[gene2]] > thresholds["NR2E3"]
]

# Count per experimental group
selected_count <- table(mullers$Group[selected])
total_count <- table(mullers$Group)

# Align counts
all_groups <- names(total_count)
aligned_counts <- selected_count[all_groups]
aligned_counts[is.na(aligned_counts)] <- 0

# Compute percentage
percent <- aligned_counts / total_count * 100

# Reporting dataframe
df <- data.frame(
  Group = all_groups,
  Double_Count = aligned_counts,
  Total_Cells = total_count[all_groups],
  Percent = percent
)

df

