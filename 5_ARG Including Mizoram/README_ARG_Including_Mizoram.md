# ARG Analysis Including Mizoram

## Overview
This folder contains the antimicrobial resistance gene (ARG) abundance table and the R script used to summarize ARG classes across seasons, sampling periods, and locations, including Mizoram.

## Files

### `ARG.csv`
Main input table containing sample metadata (`bin`, `Type`, `Time`, `Year`) followed by ARG abundance/coverage columns.

ARG class is extracted from each ARG column name using the text following `__`.

### `Bar Plots.R`
Performs the ARG class-level analysis and visualization.

Main analyses:
- mean ARG class abundance by `Year`;
- mean ARG class abundance by sampling period (`Time`);
- ARG class abundance across locations/wards (`Type`);
- faceted barplots for temporal and location-wise patterns;
- comparison of Mizoram against all other locations combined;
- pairwise comparison of Mizoram against each other location;
- identification of ARG classes significantly higher in Mizoram.

For the Mizoram comparisons, gene-level coverage is summed to class-level coverage within each sample. Wilcoxon rank-sum tests are used, with Benjamini–Hochberg correction for multiple testing. Significance is defined as adjusted P < 0.05.

Principal outputs include:
- ARG class abundance SVG plots;
- `ARG_classes_Mizoram_vs_Others_statistics.csv`;
- `ARG_classes_Mizoram_vs_each_location_statistics.csv`;
- `ARG_classes_Mizoram_vs_each_location_statistics_strict.csv`;
- SVG plots of ARG classes enriched in Mizoram, when significant classes are detected.

## Running the analysis
Place `ARG.csv` and `Bar Plots.R` in the same working directory and run:

```r
source("Bar Plots.R")
```

Required R packages include `dplyr`, `tidyr`, `ggplot2`, `readr`, `stringr`, `tidytext`, and `ggpubr`.

## Reproducibility
The supplied script contains the grouping variables, statistical tests, multiple-testing correction, and plotting settings used for the manuscript analysis.
