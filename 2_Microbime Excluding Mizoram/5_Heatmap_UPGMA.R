# Load required libraries
library(vegan)
library(pheatmap)
library(RColorBrewer)
library(scales)

# Read the data
data <- read.csv("Season.csv", header = TRUE, check.names = FALSE)

# Extract metadata and species abundances
metadata <- data[, 1:4]
species_data <- data[, 5:ncol(data)]

# Filter species with ≥1% mean abundance
mean_abundance <- colMeans(species_data, na.rm = TRUE)
selected_species <- species_data[, mean_abundance >= 1]

# Create Bray-Curtis distance and UPGMA clustering
dist_mat <- vegdist(selected_species, method = "bray")
hc <- hclust(dist_mat, method = "average")

# Prepare annotation dataframe
annotation_df <- metadata[, c("Time", "Year")]
annotation_df$Time <- factor(annotation_df$Time,
                             levels = c("Jan-Feb", "Mar-Apr-May", "Jul-Aug", "Sept-Oct", "Nov-Dec"))
annotation_df$Year <- factor(annotation_df$Year)
rownames(annotation_df) <- metadata$Bin  # Assuming Bin is unique sample name

# Define colors for Time and Year
annotation_colors <- list(
  Time = setNames(brewer.pal(length(levels(annotation_df$Time)), "Set2"),
                  levels(annotation_df$Time)),
  Year = setNames(brewer.pal(max(3, length(levels(annotation_df$Year))), "Set3")[1:length(levels(annotation_df$Year))],
                  levels(annotation_df$Year))
)

# Scale species abundances
scaled_species <- scale(selected_species)
rownames(scaled_species) <- metadata$Bin  # match sample names

# Save SVG heatmap
svg("UPGMA_Heatmap_Annotated.svg", width = 16, height = 8)

pheatmap(t(scaled_species),
         cluster_rows = FALSE,
         cluster_cols = hc,
         annotation_col = annotation_df,
         annotation_colors = annotation_colors,
         fontsize = 10,
         main = "UPGMA Clustering of Samples Based on Abundant Species",
         show_colnames = TRUE)

dev.off()

