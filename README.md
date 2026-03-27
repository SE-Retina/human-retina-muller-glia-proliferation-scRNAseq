# Code for manuscript: Proliferative Capacity and Neural Lineage Commitment of Müller Glia in the Adult Human Retina

## Overview
This repository contains R scripts to reproduce the computational analyses and figures associated with the manuscript:

*Proliferative Capacity and Neural Lineage Commitment of Müller Glia in the Adult Human Retina*

The code is organized as a sequential pipeline reflecting the workflow and the progression of results presented in the manuscript.

---

## Repository Structure

- `scripts/` – core analysis scripts
- `README.md` – documentation 
- `sessionInfo.txt` – complete R session snapshot including platform, R version, and all attached packages

---

## Analysis Workflow

1. `01_preprocessing_decontx_scdblfinder_QC.R`  
   - Ambient RNA correction
   - Doublet detection 

2. `02_integration_clustering.R`  
   - Data integration, clustering, cluster annotation 

3. `03_marker_genes_heatmap.R`  
   -  Marker gene heatmap (Figure 6A)  

4. `04_umap_visualization.R`  
   - UMAP visualizations (Figure 6B-D)

5. `05_neurogenic_module_score_and_proportions.R`  
   - Neurogenic gene module scoring and proportion analyses (Figure 6F, 6I)

6. `06_dotplots.R`  
   - Dot plot visualization of genes of interest (Figure 6G–H)

7. `07_differential_expression.R`  
   - Differential gene expression analysis and Müller glia subcluster markers

8. `08_jsd_analysis.R`  
   - Jensen–Shannon divergence–based analysis of transcriptomic similarity 

---

All analyses were performed in R (v4.5.1) on Windows 11. The computational environment, including all package versions and dependencies, is provided in `sessionInfo_full.txt`.
