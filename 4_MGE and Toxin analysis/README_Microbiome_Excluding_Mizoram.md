# Microbiome Analysis Excluding Mizoram

## Overview
This folder contains the species-level microbiome abundance table and R scripts used for diversity, temporal, clustering, taxonomic, Sankey, and co-occurrence network analyses after excluding Mizoram samples.

## Files

### `Season.csv`
Main input table. The first four columns contain sample metadata (`Bin`, `Type`, `Time`, `Year`), followed by species-level relative abundance data.

### `1_Diversity_Violin.R`
Calculates Shannon diversity and Chao1 richness and generates violin/boxplots across:
- early vs late/pre- vs post-monsoon groups (`Year`);
- locations/wards (`Type`);
- sampling periods (`Time`).

Also exports `Diversity_Indices.csv`.

### `2_Shannon Ridgline.R`
Generates ridgeline density plots for Shannon diversity and Chao1 richness across sampling periods.

### `3_NMDS plot.R`
Performs NMDS using Bray–Curtis dissimilarity (`vegan::metaMDS`) and generates plots by:
- pre-/post-monsoon group;
- sampling period;
- location.

The script also evaluates temporal community variation using PERMANOVA (`adonis2`, 999 permutations) and generates an NMDS temporal-trajectory plot.

### `4_boxplots_significant_taxa_collage.R`
Tests time-wise differences in taxa after filtering for mean abundance ≥0.5. One-way ANOVA is performed across `Time`, followed by Benjamini–Hochberg FDR correction. Significant taxa (FDR <0.05) are displayed as boxplot collages.

### `5_Heatmap_UPGMA.R`
Selects taxa with mean abundance ≥1%, calculates Bray–Curtis dissimilarity, performs UPGMA clustering (`average` linkage), and generates an annotated heatmap showing `Time` and `Year`.

### `6_Sankey_Microbiome.R`
Uses Bray–Curtis dissimilarity and hierarchical clustering to assign samples to four microbiome clusters and generates Sankey diagrams linking location, microbiome cluster, sampling period, and seasonal group.

### `7_Network.R`
Generates pre- and post-monsoon bacterial co-occurrence networks using Spearman correlations after retaining taxa present in ≥10% of samples.

Network thresholds:
- pre-monsoon: |ρ| > 0.5 and p < 0.05
- post-monsoon: |ρ| > 0.8 and p < 0.05

Static SVG and interactive HTML networks are exported.

## Running the analysis
Place `Season.csv` and the R scripts in the same working directory and run the scripts as required.

Main R packages used include `vegan`, `ggplot2`, `tidyverse`, `ggpubr`, `ggridges`, `pheatmap`, `RColorBrewer`, `ggalluvial`, `igraph`, `ggraph`, `psych`, `visNetwork`, and `patchwork`.

## Reproducibility
The supplied scripts contain the filtering thresholds, statistical tests, random seeds, clustering parameters, and plotting settings used for the manuscript analyses.
