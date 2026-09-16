# Load libraries
library(tidyverse)
library(ggpubr)
library(multcomp)
library(patchwork)

# Load the dataset
data <- read.csv("Season.csv", header = TRUE, check.names = FALSE)

# Separate metadata and species
metadata <- data[, 1:4]  # Bin, Type, Time, Year,
species_data <- data[, 5:ncol(data)]

# Filter taxa with ≥1% mean abundance
mean_abundance <- colMeans(species_data, na.rm = TRUE)
filtered_species <- species_data[, mean_abundance >= 0.5]

# Combine metadata with species data
combined <- cbind(metadata, filtered_species)


# ------------------------------
# SIGNIFICANT TAXA ACROSS LOCATION (Type column)
# ------------------------------

# Treat Type as location
combined$Type <- factor(combined$Type)

# Perform ANOVA across locations
pvals_type <- c()
all_models_type <- list()

for (taxon in colnames(filtered_species)) {
  formula_type <- as.formula(paste0("`", taxon, "` ~ Type"))
  model_type <- aov(formula_type, data = combined)
  all_models_type[[taxon]] <- model_type
  pval_type <- summary(model_type)[[1]][["Pr(>F)"]][1]
  pvals_type <- c(pvals_type, pval_type)
}

names(pvals_type) <- colnames(filtered_species)

# BH correction
padj_type <- p.adjust(pvals_type, method = "BH")
sig_taxa_type <- names(padj_type)[padj_type < 0.05]

if (length(sig_taxa_type) == 0) {
  message("No significant taxa across locations after BH correction.")
} else {
  
  plots_type <- list()
  
  for (taxon in sig_taxa_type) {
    
    ymax <- max(combined[[taxon]], na.rm = TRUE)
    
    p_type <- ggboxplot(
      combined,
      x = "Type", y = taxon,
      color = "Type",
      palette = "Set2",
      add = "jitter",
      add.params = list(size = 1, alpha = 0.6),
      x.text.angle = 45
    ) +
      annotate(
        "text",
        x = ceiling(length(levels(combined$Type))/2),
        y = ymax * 1.1,
        label = paste0("ANOVA FDR p = ", signif(padj_type[taxon], 2)),
        size = 3.5, fontface = "italic"
      ) +
      labs(
        title = taxon,
        y = "Relative Abundance (%)",
        x = "Location"
      ) +
      theme_minimal() +
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(size = 10, face = "italic"),
        legend.position = "none"
      )
    
    plots_type[[taxon]] <- p_type
  }
  
  # Collage
  n_col_type <- 3
  combined_plot_type <- wrap_plots(plots_type, ncol = n_col_type)
  
  # Save
  ggsave(
    "Significant_Taxa_Locationwise_Boxplots.svg",
    combined_plot_type,
    width = 4 * n_col_type,
    height = ceiling(length(plots_type) / n_col_type) * 3.5,
    dpi = 300
  )
}


# -------------------------------------------------------------
# COLLAGE OF PREDOMINANT BUT NON-SIGNIFICANT TAXA ACROSS LOCATION
# Criteria:
#   1. Mean abundance > 1%
#   2. Not significant across Type/Location after BH correction
# -------------------------------------------------------------

# Identify predominant taxa (>1% mean abundance)
predominant_taxa <- names(mean_abundance)[mean_abundance > 1]

# Keep only those tested in the Type ANOVA and not significant
nonsig_predominant_taxa <- predominant_taxa[
  predominant_taxa %in% names(padj_type) & padj_type >= 0.05
]

if (length(nonsig_predominant_taxa) == 0) {
  message("No predominant (>1% mean abundance) but non-significant taxa across locations.")
} else {
  
  plots_nonsig <- list()
  
  for (taxon in nonsig_predominant_taxa) {
    
    ymax <- max(combined[[taxon]], na.rm = TRUE)
    
    p_nonsig <- ggboxplot(
      combined,
      x = "Type", y = taxon,
      color = "Type",
      palette = "Set2",
      add = "jitter",
      add.params = list(size = 1, alpha = 0.6),
      x.text.angle = 45
    ) +
      annotate(
        "text",
        x = ceiling(length(levels(combined$Type)) / 2),
        y = ymax * 1.1,
        label = paste0(
          "ANOVA FDR p = ",
          signif(padj_type[taxon], 2)
        ),
        size = 3.3,
        fontface = "italic"
      ) +
      labs(
        title = taxon,
        y = "Relative Abundance (%)",
        x = "Location"
      ) +
      theme_minimal() +
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(size = 10, face = "italic"),
        legend.position = "none"
      )
    
    plots_nonsig[[taxon]] <- p_nonsig
  }
  
  # Combine into collage
  n_col_nonsig <- 3
  combined_plot_nonsig <- wrap_plots(plots_nonsig, ncol = n_col_nonsig)
  
  # Save
  ggsave(
    "Predominant_NonSignificant_Taxa_Locationwise_Boxplots.svg",
    combined_plot_nonsig,
    width = 4 * n_col_nonsig,
    height = ceiling(length(plots_nonsig) / n_col_nonsig) * 3.5,
    dpi = 300
  )
}