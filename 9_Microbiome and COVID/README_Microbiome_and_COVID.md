# Microbiome and SARS-CoV-2 Analysis

## Overview
This folder contains the bacterial species abundance table and R script used to examine associations between wastewater microbiome composition and SARS-CoV-2 RNA copies.

## Files

### `Season.csv`
Main input table containing sample metadata, SARS-CoV-2 RNA copy measurements, and bacterial species abundance data.

### `COVID_bacteria.R`
Performs the following analyses:

- compares SARS-CoV-2 RNA copies across sampling periods (`Time`) using the Kruskal–Wallis test;
- compares SARS-CoV-2 RNA copies between seasonal groups (`Year`) using the Wilcoxon rank-sum test;
- identifies bacterial species with mean abundance >1%;
- calculates Spearman correlations between SARS-CoV-2 RNA copies and these abundant bacterial species;
- retains correlations with p < 0.05 and visualizes significant positive and negative associations.

Principal outputs:
- `RNA_copies_by_Time.svg`
- `RNA_copies_by_Year.svg`
- `Significant_Correlations.svg`

## Running the analysis
Place `Season.csv` and `COVID_bacteria.R` in the same working directory and run:

```r
source("COVID_bacteria.R")
```

Main R packages used include `ggplot2`, `rstatix`, `dplyr`, `ggpubr`, `reshape2`, `ggrepel`, and `readr`.

## Reproducibility
The supplied script contains the abundance threshold, statistical tests, significance cutoff, and plotting settings used for the manuscript analysis.
