# Bacteriophage Analysis

## Overview
This folder contains the bacteriophage abundance table and R scripts used for diversity, temporal, clustering, differential-abundance, Sankey, and co-occurrence network analyses.

## Files

### `Season.csv`
Main input table containing sample metadata (`Bin`, `Type`, `Time`, `Year`) followed by bacteriophage abundance data.

### `1_Diversity_Violin.R`
Calculates Shannon diversity and Chao1 richness and generates violin/boxplots across:
- pre- vs post-monsoon groups (`Year`);
- locations/wards (`Type`);
- sampling periods (`Time`).

### `2_Shannon Ridgline.R`
Generates ridgeline density plots of Shannon diversity and Chao1 richness across sampling periods.

### `3_NMDS plot.R`
Performs NMDS using Bray–Curtis dissimilarity (`vegan::metaMDS`) and generates ordination plots by:
- pre-/post-monsoon group;
- sampling period;
- location.

### `4_Boxplots_significant_taxa_collage.R`
Tests time-wise differences in bacteriophage abundance after filtering features with mean abundance ≥0.5. One-way ANOVA is followed by Benjamini–Hochberg FDR correction, and significant features (FDR <0.05) are displayed as boxplot collages.

### `5_Sankey_Bacteriophage.R`
Uses Bray–Curtis dissimilarity and hierarchical clustering (`ward.D2`) to divide samples into four bacteriophage-composition clusters and generates Sankey diagrams linking location, cluster, sampling period, and seasonal group.

### `6_Network_pre and post.R`
Generates separate pre- and post-monsoon bacteriophage co-occurrence networks.

Network criteria:
- phages present in ≥10% of samples;
- Spearman |ρ| > 0.6;
- p < 0.005.

Louvain clustering is used for network communities. Static SVG and interactive HTML networks are exported.

## Running the analysis
Place `Season.csv` and the R scripts in the same working directory and run the scripts as required.

Main R packages include `vegan`, `ggplot2`, `tidyverse`, `ggpubr`, `ggridges`, `ggalluvial`, `igraph`, `ggraph`, `psych`, `visNetwork`, `htmlwidgets`, and `patchwork`.

## Reproducibility
The supplied scripts contain the filtering thresholds, statistical tests, clustering parameters, random seeds, and plotting settings used for the manuscript analyses.
