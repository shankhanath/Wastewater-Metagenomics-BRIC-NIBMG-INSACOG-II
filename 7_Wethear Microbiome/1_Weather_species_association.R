#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
  library(readr)
  library(Maaslin2)
})

option_list <- list(
  make_option(c("-i", "--input"), type="character", default="Season.csv",
              help="Input CSV with samples, weather, metadata, and species abundances [default: %default]"),
  make_option(c("-o", "--outdir"), type="character", default="weather_species_out",
              help="Output directory [default: %default]"),
  make_option(c("--id_col"), type="character", default="auto",
              help="Sample ID column name; 'auto' tries Sample_ID/SampleId/SampleID/Sample [default: %default]"),
  make_option(c("--year_col"), type="character", default="Year",
              help="Year/season covariate column to adjust (factor) [default: %default]"),
  make_option(c("--min_prev"), type="double", default=0.10,
              help="Minimum prevalence threshold (fraction of samples > 0) [default: %default]"),
  make_option(c("--min_mean_ra"), type="double", default=0.00001,
              help="Minimum mean relative abundance threshold [default: %default]"),
  make_option(c("--pseudocount_fraction"), type="double", default=1e-6,
              help="Pseudocount = fraction * row sum before TSS [default: %default]"),
  make_option(c("--extra_exclude_regex"), type="character", default="",
              help="Additional regex (case-insensitive) for columns to exclude from features, e.g. 'host|human' [default: none]")
)
opt <- parse_args(OptionParser(option_list=option_list))

dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)
plots_dir <- file.path(opt$outdir, "plots")
dir.create(plots_dir, showWarnings = FALSE, recursive = TRUE)

message_ts <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")), sprintf(...), "\n")

read_input <- function(path) {
  suppressWarnings({
    df <- tryCatch(readr::read_delim(path, delim = ",", guess_max = 10000, show_col_types = FALSE),
                   error = function(e) NULL)
    if (is.null(df)) {
      df <- readr::read_delim(path, delim = "\t", guess_max = 10000, show_col_types = FALSE)
    }
  })
  as.data.frame(df)
}

safe_num <- function(x) suppressWarnings(as.numeric(x))

zscore <- function(x) {
  mu <- mean(x, na.rm = TRUE)
  sdv <- stats::sd(x, na.rm = TRUE)
  if (is.na(sdv) || sdv == 0) return(rep(NA_real_, length(x)))
  (x - mu) / sdv
}

clr_transform <- function(mat_prop) {
  logp <- log(mat_prop)
  gm <- rowMeans(logp, na.rm = TRUE)
  sweep(logp, 1, gm, "-")
}

write_table <- function(x, path) {
  data.table::fwrite(x, path, sep = "\t", quote = FALSE, na = "NA")
  message_ts("Wrote: %s", path)
}

# --------- Load data ---------
message_ts("Reading: %s", opt$input)
df <- read_input(opt$input)

# Normalize blank strings to NA
for (j in seq_along(df)) {
  if (is.character(df[[j]])) {
    df[[j]][trimws(df[[j]]) == ""] <- NA
  }
}

# Detect sample id
if (opt$id_col == "auto") {
  id_candidates <- c("Sample_ID","SampleId","SampleID","Sample","sample_id","sample","Bin","bin")
  id_col <- id_candidates[id_candidates %in% names(df)][1]
  if (is.na(id_col)) stop("Could not auto-detect sample ID column. Pass --id_col <name>.")
} else {
  id_col <- opt$id_col
  if (!id_col %in% names(df)) stop(sprintf("Specified id_col '%s' not found.", id_col))
}
message_ts("Using sample ID column: %s", id_col)

# Covariate
year_col <- opt$year_col
if (!year_col %in% names(df)) {
  stop(sprintf("Covariate column '%s' not found.", year_col))
}

# Known weather summary columns
known_weather <- c("Daily_Precipitation_mean","Daily_Temperature_mean",
                   "Avg2Day_Precipitation","Avg2Day_Temperature",
                   "Avg5DayCentered_Precipitation","Avg5DayCentered_Temperature",
                   "day")

# Regex for any weather-like names (case-insensitive)
weather_regex <- "(?i)(temp|temperature|precip|precipitation|rain|humidity)"

# Extra user regex
extra_rx <- trimws(opt$extra_exclude_regex)
if (nzchar(extra_rx)) {
  extra_regex <- paste0("(?i)(", extra_rx, ")")
} else {
  extra_regex <- NULL
}

# Build exclusion set
exclude_cols <- unique(c(
  id_col, year_col, known_weather,
  names(df)[grepl(weather_regex, names(df), perl = TRUE)],
  if (!is.null(extra_regex)) names(df)[grepl(extra_regex, names(df), perl = TRUE)] else character(0)
))
exclude_cols <- intersect(exclude_cols, names(df))

if (length(exclude_cols)) {
  message_ts("Excluding %d weather/metadata columns from features (examples): %s",
             length(exclude_cols),
             paste(utils::head(exclude_cols, 10), collapse=", "))
} else {
  message_ts("No weather-like columns matched exclusion patterns; proceeding.")
}

# Identify abundance columns: numeric-ish and not in exclude set
is_abund <- sapply(names(df), function(nm) {
  if (nm %in% exclude_cols) return(FALSE)
  v <- suppressWarnings(as.numeric(df[[nm]]))
  return(mean(!is.na(v)) >= 0.3)
})
abund_cols <- names(df)[is_abund]
if (length(abund_cols) < 5) stop("Too few abundance columns detected after exclusion.")

message_ts("Detected %d abundance features (after exclusions).", length(abund_cols))

# Core tables
meta <- df[, c(id_col, year_col, intersect(known_weather, names(df))), drop=FALSE]
colnames(meta)[1] <- "SampleID"
meta[[year_col]] <- as.factor(meta[[year_col]])

abund <- df[, c(id_col, abund_cols), drop=FALSE]
colnames(abund)[1] <- "SampleID"

# Matrix
A <- abund %>% mutate(across(all_of(abund_cols), safe_num)) %>% as.data.frame()
rownames(A) <- A$SampleID; A$SampleID <- NULL
A <- as.matrix(A)

# Filters
present <- A > 0 & !is.na(A)
prev <- colMeans(present, na.rm = TRUE)
keep_prev <- prev >= opt$min_prev

row_sums <- rowSums(A, na.rm = TRUE)
pseudo <- opt$pseudocount_fraction * row_sums
A_pc <- A; A_pc[is.na(A_pc)] <- 0
A_pc <- sweep(A_pc, 1, pseudo, "+")
den <- rowSums(A_pc, na.rm = TRUE)
RA <- sweep(A_pc, 1, den, "/")
mean_ra <- colMeans(RA, na.rm = TRUE)
keep_mean <- mean_ra >= opt$min_mean_ra

keep <- keep_prev & keep_mean
A_f <- A[, keep, drop=FALSE]
RA_f <- RA[, keep, drop=FALSE]
message_ts("Kept %d/%d features after filters (prevalence ≥ %.0f%%, mean RA ≥ %.5f).",
           ncol(A_f), ncol(A), 100*opt$min_prev, opt$min_mean_ra)

# CLR
eps <- .Machine$double.eps
RA_f_pos <- pmax(RA_f, eps)
CLR <- clr_transform(RA_f_pos)

# Z-scored exposures (if present)
meta2 <- meta %>%
  mutate(
    zTemp_2d = if ("Avg2Day_Temperature" %in% names(meta)) zscore(safe_num(Avg2Day_Temperature)) else NA_real_,
    zPrec_2d = if ("Avg2Day_Precipitation" %in% names(meta)) zscore(safe_num(Avg2Day_Precipitation)) else NA_real_,
    zTemp_5d = if ("Avg5DayCentered_Temperature" %in% names(meta)) zscore(safe_num(Avg5DayCentered_Temperature)) else NA_real_,
    zPrec_5d = if ("Avg5DayCentered_Precipitation" %in% names(meta)) zscore(safe_num(Avg5DayCentered_Precipitation)) else NA_real_
  ) %>%
  as.data.frame()
rownames(meta2) <- meta2$SampleID

run_maaslin <- function(features_clr, metadata, fixed_effects, out_dir) {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  input_data <- t(features_clr)
  common <- intersect(colnames(input_data), rownames(metadata))
  input_data <- input_data[, common, drop=FALSE]
  metadata_sub <- metadata[common, , drop=FALSE]
  keep_rows <- complete.cases(metadata_sub[, c(fixed_effects, year_col), drop=FALSE])
  metadata_sub <- metadata_sub[keep_rows, , drop=FALSE]
  input_data <- input_data[, rownames(metadata_sub), drop=FALSE]

  if (ncol(input_data) < 10) {
    warning(sprintf("Too few samples after NA filtering for %s; skipping.", paste(fixed_effects, collapse="+")))
    return(NULL)
  }

  fit <- tryCatch({
    Maaslin2(
      input_data = input_data,
      input_metadata = metadata_sub,
      output = out_dir,
      fixed_effects = c(fixed_effects, year_col),
      random_effects = NULL,
      normalization = "NONE",
      transform = "NONE",
      standardize = FALSE,
      analysis_method = "LM",
      max_significance = 0.25,
      plot_heatmap = FALSE,
      plot_scatter = FALSE
    )
    },
    error = function(e) {
      message_ts("Retrying MaAsLin2 without 'standardize' due to error: %s", e$message)
      Maaslin2(
        input_data = input_data,
        input_metadata = metadata_sub,
        output = out_dir,
        fixed_effects = c(fixed_effects, year_col),
        random_effects = NULL,
        normalization = "NONE",
        transform = "NONE",
        analysis_method = "LM",
        max_significance = 0.25
      )
    }
  )

  res_path <- file.path(out_dir, "all_results.tsv")
  if (!file.exists(res_path)) {
    warning(sprintf("MaAsLin2 did not write %s", res_path))
    return(NULL)
  }
  res <- data.table::fread(res_path)
  res <- res %>%
    dplyr::filter(metadata %in% c(fixed_effects, year_col)) %>%
    dplyr::rename(feature = feature, term = metadata, beta = coef, se = stderr, p = pval, q = qval)
  return(res)
}

# Run models (only on exposures that exist)
res2 <- NULL; res5 <- NULL
if (all(c("zTemp_2d","zPrec_2d") %in% names(meta2))) {
  message_ts("Running MaAsLin2: 2-day window (zTemp_2d, zPrec_2d)")
  res2 <- run_maaslin(CLR, meta2, c("zTemp_2d","zPrec_2d"), file.path(opt$outdir, "maaslin_2day"))
}
if (all(c("zTemp_5d","zPrec_5d") %in% names(meta2))) {
  message_ts("Running MaAsLin2: 5-day window (zTemp_5d, zPrec_5d)")
  res5 <- run_maaslin(CLR, meta2, c("zTemp_5d","zPrec_5d"), file.path(opt$outdir, "maaslin_5day"))
}

if (!is.null(res2)) write_table(res2, file.path(opt$outdir, "associations_2day.tsv"))
if (!is.null(res5)) write_table(res5, file.path(opt$outdir, "associations_5day.tsv"))

# Plots: reuse previous logic but ensure files exist
mk_heatmap <- function(res2, res5, plots_dir) {
  if (is.null(res2) || is.null(res5)) return(invisible(NULL))
  labmap <- c(
    "zTemp_2d" = "Temp (2d)",
    "zPrec_2d" = "Precip (2d)",
    "zTemp_5d" = "Temp (5d)",
    "zPrec_5d" = "Precip (5d)"
  )
  all_res <- dplyr::bind_rows(res2, res5) %>% dplyr::filter(term != !!year_col)
  if (nrow(all_res) == 0) return(invisible(NULL))
  # Select significant features for heatmap
  sig_features <- unique(all_res$feature[all_res$q < 0.10 & !(all_res$term %in% year_col)])
  if (length(sig_features) == 0) return(invisible(NULL))
  hm_df <- all_res %>%
    dplyr::filter(feature %in% sig_features, term != !!year_col) %>%
    dplyr::select(feature, term, beta) %>%
    dplyr::mutate(term_label = dplyr::recode(term, !!!labmap)) %>%
    dplyr::select(feature, term_label, beta) %>%
    dplyr::distinct()

  M <- hm_df %>%
    tidyr::pivot_wider(names_from = term_label, values_from = beta) %>%
    as.data.frame()
  rownames(M) <- M$feature; M$feature <- NULL

  pheatmap::pheatmap(M,
    color = colorRampPalette(c("#313695", "#4575b4", "#74add1", "#abd9e9",
                               "#e0f3f8", "#ffffbf", "#fee090", "#fdae61",
                               "#f46d43", "#d73027", "#a50026"))(100),
    cluster_rows = TRUE, cluster_cols = TRUE, border_color = NA,
    fontsize_row = 8, fontsize_col = 10,
    main = "Associations of species with temperature & precipitation (β per 1 SD)",
    filename = file.path(plots_dir, "heatmap_effects.png"), width = 8, height = 10
  )
}

mk_heatmap(res2, res5, plots_dir)
message_ts("Done.")