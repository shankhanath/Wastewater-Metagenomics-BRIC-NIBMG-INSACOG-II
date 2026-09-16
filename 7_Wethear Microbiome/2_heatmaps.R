#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(pheatmap)
})

option_list <- list(
  make_option(c("-i","--indir"), type="character", default="weather_species_out",
              help="Folder containing associations_2day.tsv and associations_5day.tsv [default: %default]"),
  make_option(c("-o","--outdir"), type="character", default="weather_species_out/plots_pretty",
              help="Output folder for pretty heatmaps [default: %default]"),
  make_option(c("-q","--fdr"), type="double", default=0.05,
              help="FDR threshold (q) to include features [default: %default]"),
  make_option(c("-t","--top"), type="integer", default=25,
              help="Top-N features by |beta| (after FDR filter) per panel [default: %default]"),
  make_option(c("-s","--scale"), type="double", default=1.0,
              help="Absolute color scale limit (symmetric). Example: 1.0 means -1 to +1 [default: %default]"),
  make_option(c("--no_svg"), action="store_true", default=FALSE,
              help="Skip SVG export even if 'svglite' is available [default: %default]")
)
opt <- parse_args(OptionParser(option_list=option_list))

dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)

read_tab <- function(path) if (file.exists(path)) data.table::fread(path) else NULL

res2 <- read_tab(file.path(opt$indir,"associations_2day.tsv"))
res5 <- read_tab(file.path(opt$indir,"associations_5day.tsv"))
if (is.null(res2) && is.null(res5)) stop("No associations_2day.tsv or associations_5day.tsv found in --indir.")

labmap <- c(
  "zTemp_2d" = "Temp (2d)",
  "zPrec_2d" = "Precip (2d)",
  "zTemp_5d" = "Temp (5d)",
  "zPrec_5d" = "Precip (5d)"
)

have_svglite <- requireNamespace("svglite", quietly = TRUE) && !opt$no_svg

# Helper to build and save a heatmap for a given exposure set
make_panel <- function(res, exposures, title, file_stub) {
  if (is.null(res)) return(invisible(NULL))
  dd <- res %>%
    dplyr::filter(term %in% exposures) %>%
    dplyr::mutate(term_label = dplyr::recode(term, !!!labmap))
  # Filter by FDR and take top-N by |beta| within this panel
  keep_feats <- dd %>%
    dplyr::filter(q < opt$fdr) %>%
    dplyr::group_by(feature) %>%
    dplyr::summarise(max_abs_beta = max(abs(beta), na.rm=TRUE), .groups="drop") %>%
    dplyr::arrange(dplyr::desc(max_abs_beta)) %>%
    dplyr::slice_head(n = opt$top) %>%
    dplyr::pull(feature)

  if (length(keep_feats) == 0) {
    message(sprintf("No features pass q<%g for panel '%s'. Skipping.", opt$fdr, title))
    return(invisible(NULL))
  }

  dsmall <- dd %>% dplyr::filter(feature %in% keep_feats)
  M <- dsmall %>% dplyr::select(feature, term_label, beta) %>%
    tidyr::pivot_wider(names_from = term_label, values_from = beta) %>%
    as.data.frame()
  rownames(M) <- M$feature; M$feature <- NULL

  # order columns as provided
  col_order <- dplyr::recode(exposures, !!!labmap)
  col_order <- col_order[col_order %in% colnames(M)]
  M <- M[, col_order, drop=FALSE]

  # symmetric color scale
  brks <- seq(-opt$scale, opt$scale, length.out = 101)
  cols <- colorRampPalette(c("#313695", "#4575b4", "#74add1", "#abd9e9",
                             "#e0f3f8", "#ffffbf", "#fee090", "#fdae61",
                             "#f46d43", "#d73027", "#a50026"))(100)

  na_col <- "#D9D9D9"
  main_t <- sprintf("%s — β per 1 SD change in exposure", title)
  sub_t  <- sprintf("Blue: negative β (decrease in CLR abundance); Red: positive β (increase). Scale: ±%.2f", opt$scale)

  # Dimensions
  h_in <- max(4, min(12, 0.2 * nrow(M) + 2))
  w_in <- 7

  # PNG
  pheatmap::pheatmap(M,
    color = cols, breaks = brks, na_col = na_col,
    cluster_rows = TRUE, cluster_cols = FALSE,
    border_color = NA, fontsize_row = 8, fontsize_col = 11,
    main = main_t, legend = TRUE, angle_col = 0,
    filename = file.path(opt$outdir, paste0(file_stub, ".png")),
    width = w_in, height = h_in
  )

  # PDF
  pheatmap::pheatmap(M,
    color = cols, breaks = brks, na_col = na_col,
    cluster_rows = TRUE, cluster_cols = FALSE,
    border_color = NA, fontsize_row = 8, fontsize_col = 11,
    main = main_t, legend = TRUE, angle_col = 0,
    filename = file.path(opt$outdir, paste0(file_stub, ".pdf")),
    width = w_in, height = h_in
  )

  # SVG via device (if available)
  if (have_svglite) {
    svglite::svglite(file.path(opt$outdir, paste0(file_stub, ".svg")), width = w_in, height = h_in)
    pheatmap::pheatmap(M,
      color = cols, breaks = brks, na_col = na_col,
      cluster_rows = TRUE, cluster_cols = FALSE,
      border_color = NA, fontsize_row = 8, fontsize_col = 11,
      main = main_t, legend = TRUE, angle_col = 0
    )
    grDevices::dev.off()
  }

  # Write the feature list used
  data.table::fwrite(data.frame(feature = rownames(M)), file.path(opt$outdir, paste0(file_stub, "_features.tsv")), sep="\t")

  # Write a README explaining the scale
  readme <- c(
    paste0(main_t),
    sub_t,
    "",
    "Interpretation:",
    "  β is the linear-model coefficient from MaAsLin2 with CLR-transformed abundance as response,",
    "  adjusted for Year. Exposures were z-scored, so β is per 1 SD increase in the exposure.",
    "  Negative (blue) = higher exposure associated with lower CLR abundance; ",
    "  Positive (red)  = higher exposure associated with higher CLR abundance.",
    "  NA (grey) = no estimate (e.g., did not pass filters for that exposure)."
  )
  writeLines(readme, file.path(opt$outdir, paste0(file_stub, "_README.txt")))
}

# Build panels
if (!is.null(res2)) {
  make_panel(res2, c("zTemp_2d","zPrec_2d"), "2-day window", "heatmap_2day_top")
}
if (!is.null(res5)) {
  make_panel(res5, c("zTemp_5d","zPrec_5d"), "5-day window", "heatmap_5day_top")
}
if (!is.null(res2) && !is.null(res5)) {
  combined <- dplyr::bind_rows(res2, res5)
  make_panel(combined, c("zTemp_2d","zPrec_2d","zTemp_5d","zPrec_5d"), "Combined (2-day & 5-day)", "heatmap_combined_top")
}

message(sprintf("Done. See: %s", normalizePath(opt$outdir)))
