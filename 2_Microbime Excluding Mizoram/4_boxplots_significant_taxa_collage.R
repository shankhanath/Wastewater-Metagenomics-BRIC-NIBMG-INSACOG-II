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
combined$Time <- factor(combined$Time,
                        levels = c("Jan-Feb", "Mar-Apr-May", "Jul-Aug", "Sept-Oct", "Nov-Dec"))

# Perform ANOVA with Tukey-HSD and BH correction
pvals <- c()
all_models <- list()
sig_taxa <- c()

for (taxon in colnames(filtered_species)) {
  formula <- as.formula(paste(taxon, "~ Time"))
  model <- aov(formula, data = combined)
  all_models[[taxon]] <- model
  pval <- summary(model)[[1]][["Pr(>F)"]][1]
  pvals <- c(pvals, pval)
}
names(pvals) <- colnames(filtered_species)

# Benjamini-Hochberg adjustment
padj <- p.adjust(pvals, method = "BH")
sig_taxa <- names(padj)[padj < 0.05]

# Stop if no significant taxa
if (length(sig_taxa) == 0) stop("No significant taxa after BH correction.")

# Generate annotated boxplots
plots <- list()

for (taxon in sig_taxa) {
  model <- all_models[[taxon]]
  
  # Plot with ggpubr
  p <- ggboxplot(combined, x = "Time", y = taxon,
                 color = "Time", palette = "Set1",
                 add = "jitter", add.params = list(size = 1, alpha = 0.6),
                 x.text.angle = 45) +
    annotate("text",
             x = 3,  # adjust horizontal position if needed
             y = max(combined[[taxon]], na.rm = TRUE) * 1.1,
             label = paste0("ANOVA FDR p = ", signif(padj[taxon], 2)),
             size = 3.5, fontface = "italic") +
    labs(title = taxon, y = "Relative Abundance (%)", x = NULL) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          plot.title = element_text(size = 10, face = "italic"),
          legend.position = "none")
  
  plots[[taxon]] <- p
}

# Combine plots into a multilayered figure
n_col <- 3
combined_plot <- wrap_plots(plots, ncol = n_col)

# Save to SVG
ggsave("Significant_Taxa_Timewise_Boxplots.svg", combined_plot,
       width = 4 * n_col, height = ceiling(length(plots) / n_col) * 3, dpi = 300)

