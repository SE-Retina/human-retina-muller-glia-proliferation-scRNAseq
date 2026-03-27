### DOTPLOTS Figure 6.

# set order or Group levels
desired_levels <- c(
  "Treated","Control", "In_vivo"
)

mullers$Group <- factor(mullers$Group, levels = desired_levels)

# Set active identity
Idents(mullers) <- "Group"


DefaultAssay(mullers) <- "SCT" #use this for figure to highlight patterns
#DefaultAssay(mullers) <- "RNA"


p <- DotPlot(mullers, 
             features = c("GFAP","CD44", "JUN", "STAT3", "LGALS3",                     # Müller glia activation
                          "ATP5F1A", "ATP5F1B", "ATP5MC2", "NDUFV2", "UQCC2",          # OXPHOS
                          "ALDOA", "ENO1","PKM", "PFKP", "HK1",                         # GLYCOLYSIS
                          "NQO1", "ATF4", "HSPA5", "MT1X", "DDIT3", "HSPH1",            # OXIDATIVE STRESS RESPONSE 
                          "H3-3A", "H3-3B", "MACROH2A1", "KDM1B",                       # CHROMATIN regulation, histone modification
                          "SEPTIN2", "SEPTIN7", "MXRA7", "TUBA1A",                      # cytoskeletal remodeling,
                          "TJP2", "CDC42",                                              # cytoskeletal remodeling, polarity, architecture
                          "MALAT1", "NEAT1", "MEG3",                                    # nuclear organization, spatial complexity
                          "DUSP6", "ERRFI1", "ETV1", "SIK1", "CCN1", "CCN2",            # MAPK/ERK SIGNALING / GROWTH FACTOR RESP
                          "STAT1", "STAT2", "SOCS3",  "JAK1", "JAK2", "IL6R", "TYK2"  ,       # JAK/STAT signaling
                          "CTNNB1", "WNT2B", "AXIN2", "LEF1", "DKK1", "FZD1", "FZD5", "TCF7L2",    # WNT/BETA CAT
                          "NOTCH1", "NOTCH2", "HES1", "HES5", "HEY1", "PSEN1","RBPJ",               #NOTCHDELTA
                          "MTOR", "RPTOR", "RHEB",                                      # mtor signaling
                          "ID2", "HOPX", "SOX2"),                                       # progenitor, plasticity, differentiation
             dot.scale = 8,
             assay = "SCT",
             scale =T)+
  scale_color_gradientn(colors = c("#0571b0", "lightgrey", "red"))+
  scale_size(range = c(0, 12))+
  theme_minimal(base_size = 12)+
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size=16),
        axis.text.y = element_text(size=16),
        axis.title = element_blank()
  )
p

# set custom group names
custom_groupname <- c("Treated culture", "Control culture", "Fresh retina" )
p$data$id <- factor(p$data$id,
                    labels=custom_groupname)

p1 <- p+theme(axis.text.y = element_text(size=16))
p1

ggsave(p1, filename = "large_dotplot_for_Fig3_DecontX.png",
       dpi=300,
       bg="white",
       height = 137,
       width = 700,
       units="mm")


###############################################################################
# smaller dotplot

p <- DotPlot(mullers, 
             features = c("ASCL1", "VSX2", "OTX2", "NEUROD1"    ,                # retinal progenitors / neurogenic TFs
                          "CRX", "LHX4", "LHX9", "VSX1", "PROX1" ,               #Photoreceptor lineage / differentiation 
                          "GNB1", "PDE6B", "PRPH2", "GNB3",                      # Phototransduction / photoreceptor function
                          "TUBB3", "MAPT", "STMN2", "SNCG", "SYT11",             # Neuronal cytoskeletal / NEURON maturation
                          "CALB1", "CALB2", "GAD1", "GAD2",                      # Amacrine / interneurons
                          "GRM6", "PRKCA", "PCP2", "CABP5", "GRIK2", "GRIK3",    #Bipolar / interneuron signaling
                          "RBPMS"), 
             dot.scale = 8, 
             assay = "SCT",
             scale =T)+
  #scale_color_viridis_c(option = "C")+
  #scale_color_gradientn(colors = c("lightgrey", "lightblue", "salmon"))+
  scale_color_gradientn(colors = c("#0571b0", "lightgrey", "red"))+
  scale_size(range = c(1, 10))+
  theme_minimal(base_size = 12)+
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size=16),
        axis.text.y = element_text(size=16),
        axis.title = element_blank()
  )
p
# set custom group names
custom_groupname <- c("Treated culture", "Control culture", "Fresh retina" )
p$data$id <- factor(p$data$id,
                    labels=custom_groupname)

p1 <- p+theme(axis.text.y = element_text(size=16))
p1

ggsave(p1, filename = "smaller_dotplot_for_Fig3_DecontX.png",
       dpi=300,
       bg="white",
       height = 137,
       width = 350,
       units="mm")
