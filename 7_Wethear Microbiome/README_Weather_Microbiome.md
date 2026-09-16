# Weather–Microbiome Association Analysis

## Overview

This folder contains the input data and R scripts used to evaluate associations between meteorological variables and bacterial species abundance in the 2023 wastewater microbiome dataset from Kalyani, West Bengal, India.

Meteorological variables were derived from India Meteorological Department (IMD) GRIB2 files available for the study period. The processed hourly weather table was used to obtain temperature- and precipitation-related variables corresponding to wastewater sampling dates. These weather variables were subsequently integrated with the microbiome abundance table and analysed using MaAsLin2.

## Files

### `Kalyani_Weather_2023.csv`

Processed hourly meteorological dataset generated from the IMD GRIB2 files used in this study.

Columns:

- `Date`: hourly date-time
- `Precipitation_kg_m2`: precipitation
- `Temperature_C`: temperature in degrees Celsius

The file contains 6,899 hourly observations spanning 1 January to 31 December 2023. A complete hourly series for a non-leap year would contain 8,760 timestamps; therefore, some hourly timestamps are not represented in the meteorological source series available for this analysis.

The major intervals not represented in the processed hourly series are:

- 2 February 2023 00:00 to 20 February 2023 00:00
- 25 February 2023 00:00 to 21 March 2023 00:00
- 24 March 2023 00:00 to 21 April 2023 00:00
- 16 November 2023 00:00 to 23 November 2023 00:00

A small number of additional isolated hourly timestamps are also absent.

These gaps reflect timestamps that were not available in the GRIB2-derived dataset used for this analysis. The processed files alone do not establish whether a particular gap originated from source-archive availability, file acquisition, or extraction. Therefore, no specific cause is assigned to these missing periods.

Missing meteorological observations were not interpreted as zero precipitation or zero temperature.

### `Season.csv`

Combined microbiome and meteorological analysis table.

The table contains 106 wastewater microbiome samples. It includes:

- sample identifier (`Bin`)
- sampling location (`Type`)
- sampling-period category (`Time`)
- pre-/post-monsoon grouping (`Year`)
- sampling date (`day`)
- daily temperature and precipitation variables
- 2-day temperature and precipitation variables
- 5-day centred temperature and precipitation variables
- bacterial species abundance data

Where the meteorological information required for a sampling date or exposure window was unavailable, the corresponding weather field was retained as missing rather than being imputed or replaced by zero.

The downstream MaAsLin2 workflow uses model-specific complete-case filtering. Thus, samples with missing values for the weather variables required by a particular model are excluded from that model, while remaining samples are retained.

### `1_Weather_species_association.R`

Main weather–microbiome association analysis.

The script:

1. reads `Season.csv`;
2. identifies bacterial abundance features while excluding sample metadata and weather variables;
3. filters bacterial features using:
   - prevalence >= 10% of samples; and
   - mean relative abundance >= 0.00001;
4. adds a small pseudocount before total-sum scaling;
5. converts bacterial relative abundances to centred log-ratio (CLR) values;
6. z-score standardizes the meteorological exposures;
7. fits MaAsLin2 linear models for:
   - 2-day temperature and precipitation; and
   - 5-day centred temperature and precipitation;
8. includes `Year` as an adjustment covariate;
9. uses complete cases for the weather variables and covariate required by each model; and
10. exports the association results for downstream visualization.

MaAsLin2 settings used in the analysis include:

- analysis method: linear model (`LM`)
- normalization: `NONE`
- transformation: `NONE`
- random effects: none
- exposure variables: z-scored before modelling
- response: CLR-transformed bacterial abundance

Primary output tables:

- `weather_species_out/associations_2day.tsv`
- `weather_species_out/associations_5day.tsv`

The reported coefficient (`beta`) represents the change in CLR-transformed bacterial abundance associated with a one-standard-deviation increase in the corresponding meteorological exposure, conditional on the other fixed effects included in the model.

### `2_heatmaps.R`

Generates publication-oriented heatmaps from the MaAsLin2 association tables.

By default, the script:

- reads `associations_2day.tsv` and `associations_5day.tsv`;
- retains associations with FDR-adjusted q-value < 0.05;
- selects up to the top 25 features according to the maximum absolute beta within each panel;
- displays MaAsLin2 beta coefficients;
- uses a symmetric effect-size colour scale;
- generates separate 2-day, 5-day, and combined heatmaps where applicable; and
- exports PNG and PDF files and, when the `svglite` package is available, SVG files.

Heatmap interpretation:

- blue: negative beta, indicating lower CLR abundance with increasing exposure;
- red: positive beta, indicating higher CLR abundance with increasing exposure;
- grey: unavailable estimate.

### `3_Analysis.R`

Generates descriptive plots of the meteorological dataset.

The script summarizes the hourly weather data by calendar day and produces:

- daily average temperature; and
- daily cumulative precipitation.

These plots describe the temporal pattern of the meteorological data and are not used to impute missing weather observations.

## Missing meteorological data

Some sampling dates fall within periods for which the meteorological series available for this analysis does not contain the required observations. Consequently, corresponding weather-derived entries in `Season.csv` were left blank/`NA`.

No interpolation, carry-forward procedure, zero substitution, or other imputation was applied to these missing exposure values for the MaAsLin2 analysis.

This treatment was chosen to avoid introducing artificial meteorological measurements. MaAsLin2 analyses were therefore based on samples with complete metadata for the specific exposure model being fitted.

Importantly, a blank meteorological value denotes unavailable data and must not be interpreted as a measured value of zero.

## Software

The analysis was performed in R.

Principal R packages used across the scripts include:

- `Maaslin2`
- `optparse`
- `data.table`
- `dplyr`
- `tidyr`
- `stringr`
- `readr`
- `ggplot2`
- `ggrepel`
- `pheatmap`
- `tidyverse`
- `lubridate`

`svglite` is optional and is used by `2_heatmaps.R` for SVG heatmap export when installed.

## Basic execution

From the directory containing the input files and scripts:

```bash
Rscript 1_Weather_species_association.R
Rscript 2_heatmaps.R
Rscript 3_Analysis.R
```

The first script creates the MaAsLin2 output directory and association tables. The heatmap script uses those association tables as its input.

## Reproducibility note

The supplied meteorological CSV represents the processed weather data actually used for the analysis. Missing timestamps and missing sample-level meteorological values have been retained transparently rather than reconstructed. This allows the submitted data and scripts to reproduce the complete-case weather–microbiome association workflow used in the study.
