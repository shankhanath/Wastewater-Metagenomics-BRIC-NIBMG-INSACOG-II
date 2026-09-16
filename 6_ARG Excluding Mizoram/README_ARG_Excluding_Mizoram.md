# ARG Analysis Excluding Mizoram

## Overview
This folder contains the ARG abundance table and R scripts used for antimicrobial resistance gene/class analyses after excluding Mizoram samples.

## Files

### `ARG.csv`
Main input table containing sample metadata (`bin`, `Type`, `Time`, `Year`) followed by ARG abundance/coverage columns.

### `1_Bar Plots.R`
Summarizes ARG abundance at the class level and generates bar plots by:
- pre-/post-monsoon group (`Year`);
- sampling period (`Time`);
- sampling location/ward (`Type`).

ARG classes are extracted from the gene-column names using the suffix after `__`.

### `2_Trend Test.R`
Tests temporal trends in mean ARG class abundance across ordered sampling periods using Spearman correlation.

- sampling periods are ordered from Jan–Feb to Nov–Dec;
- P values are adjusted using FDR correction;
- significant temporal trends are visualized with line plots and reported Spearman rho values.

Principal output:
- `ARG_Class_Temporal_Trends_Annotated.pdf`

### `3_Heatmap.R`
Generates a heatmap of the top 20 ARG genes ranked by total coverage across samples.

The heatmap includes sample annotations for:
- location (`Type`);
- sampling period (`Time`);
- pre-/post-monsoon group (`Year`).

Principal output:
- `Top20_ARG_Genes_Heatmap.png`

## Running the analysis
Place `ARG.csv` and all three R scripts in the same working directory and run the scripts as required.

Main R packages used include `dplyr`, `tidyr`, `ggplot2`, `readr`, `stringr`, `tidytext`, `ggpubr`, `pheatmap`, `tibble`, and `RColorBrewer`.

## Reproducibility
The supplied scripts contain the grouping variables, statistical tests, multiple-testing correction, ranking criteria, and plotting settings used for the manuscript analysis.
