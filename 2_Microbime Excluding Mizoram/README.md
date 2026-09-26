# Microbiome Analysis Excluding Mizoram

## Overview
This folder contains the species-level microbiome abundance table and R scripts used for alpha-diversity, beta-diversity, and location-wise taxonomic comparisons, excluding the Mizoram samples.

## Files

### `Season.csv`
Main input table containing sample metadata in the first four columns (`Bin`, `Type`, `Time`, `Year`) followed by species-level relative abundance data.

### `1_Diversity_Violin.R`
Calculates alpha-diversity metrics and generates diversity plots.

Main analyses:
- Shannon diversity
- Chao1 richness
- Comparison across study phases (`Year`)
- Comparison across locations/wards (`Type`)
- Comparison across sampling periods (`Time`)
- Pairwise Wilcoxon comparisons between Mizoram and the other locations
- Mean ± SEM summaries of Shannon and Chao1 by location and time

Principal outputs include:
- `Diversity_Indices.csv`
- alpha-diversity SVG plots
- `Alpha_Diversity_Location_Summary.csv`
- `Alpha_Diversity_Time_Summary.csv`

### `2_NMDS plot.R`
Performs NMDS ordination using Bray–Curtis dissimilarity (`vegan::metaMDS`) with `set.seed(123)` for reproducibility.

The script adds sample metadata to the NMDS coordinates and generates a location-wise NMDS plot with group ellipses.

Principal output:
- `NMDS plot NMDS plot for Locations.svg`

### `3_Boxplots_significant_taxa_collage.R`
Evaluates location-wise differences in species relative abundance.

Main steps:
- taxa with mean abundance ≥0.5 are retained for testing;
- one-way ANOVA is performed across locations (`Type`);
- P values are adjusted using the Benjamini–Hochberg method;
- taxa with FDR-adjusted P < 0.05 are plotted;
- predominant taxa with mean abundance >1% that are not significant are also visualized separately.

Principal outputs:
- `Significant_Taxa_Locationwise_Boxplots.svg`
- `Predominant_NonSignificant_Taxa_Locationwise_Boxplots.svg`

## Running the analysis
Place `Season.csv` and all three R scripts in the same working directory and run the scripts in numerical order.

Required R packages include `vegan`, `ggplot2`, `ggpubr`, `tidyverse`, `multcomp`, `patchwork`, and `dplyr`.

## Reproducibility
All analyses are performed directly from `Season.csv`. The supplied scripts contain the filtering thresholds, statistical tests, plotting parameters, and output filenames used for the manuscript analysis.
