# Install required packages if not already installed
if (!requireNamespace("ggalluvial", quietly = TRUE)) install.packages("ggalluvial")
if (!requireNamespace("ggplot2", quietly = TRUE)) install.packages("ggplot2")

# Load necessary libraries
library(ggalluvial)
library(ggplot2)
library(tidyverse)


# Read the dataset
data <- read.csv("Season.csv", header = TRUE)

# Extract metadata and microbiome abundance
metadata_cols <- c("Bin", "Type", "Time", "Year")  
species_data <- data[, !(names(data) %in% metadata_cols)]  

# Compute Bray-Curtis Dissimilarity
dist_matrix <- vegdist(species_data, method = "bray")

# Perform Hierarchical Clustering (can replace with PCoA-based clustering)
hc <- hclust(dist_matrix, method = "ward.D2")
data$Microbiome_Cluster <- cutree(hc, k = 4)  # Adjust 'k' for the number of clusters

# Convert metadata columns to factors
data$Type <- as.factor(data$Type)
data$Time <- factor(data$Time, levels = c("Jan-Feb", "Mar-Apr-May", "Jul-Aug", "Sept-Oct", "Nov-Dec"))  # Ordered months
data$Year <- as.factor(data$Year)
data$Microbiome_Cluster <- as.factor(data$Microbiome_Cluster) 


# Create Sankey Plot with Microbiome-Based Grouping
p <- ggplot(data, aes(axis1 = Type, axis2 = Microbiome_Cluster, axis3 = Time, axis4 = Year)) +
  geom_alluvium(aes(fill = Microbiome_Cluster)) +  
  geom_stratum() +
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 3) +
  scale_fill_manual(values = c("#E41A1C", "#377EB8", "#4DAF4A", "#FF7F00")) +  # Adjust colors for clarity
  theme_minimal() +
  labs(title = "Sankey Diagram Reflecting Bacteriophage Composition",
       x = "Metadata Layers",
       y = "Count",
       fill = "Microbiome Cluster") +
  theme(legend.position = "bottom")

# Save as SVG for easy editing
ggsave("Bacteriophage_Sankey.svg", plot = p, width = 12, height = 6, dpi = 300)

# Display the plot
print(p)





# Compute average abundance per cluster
species_data$Microbiome_Cluster <- data$Microbiome_Cluster  
avg_abundance <- species_data %>%
  group_by(Microbiome_Cluster) %>%
  summarise(across(everything(), mean, na.rm = TRUE)) %>%
  pivot_longer(-Microbiome_Cluster, names_to = "Bacteria", values_to = "Abundance")

# Select top 3 defining bacteria per cluster
top_bacteria <- avg_abundance %>%
  group_by(Microbiome_Cluster) %>%
  slice_max(Abundance, n = 1) %>%
  summarise(Top_Bacteria = paste(Bacteria, collapse = ", "))  # Concatenate species names

# Replace cluster labels with bacteria names in legend
cluster_labels <- setNames(top_bacteria$Top_Bacteria, unique(data$Microbiome_Cluster))
data$Microbiome_Cluster <- factor(data$Microbiome_Cluster, labels = cluster_labels)


## Merge with metadata
data <- left_join(data, top_bacteria, by = "Microbiome_Cluster")




# Create Sankey Plot with Microbiome-Based Grouping
p <- ggplot(data, aes(axis1 = Type, axis2 = Microbiome_Cluster, axis3 = Time, axis4 = Year)) +
  geom_alluvium(aes(fill = Microbiome_Cluster)) +  
  geom_stratum() +
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 3) +
  scale_fill_manual(values = c("#E41A1C", "#377EB8", "#4DAF4A", "#FF7F00")) +  # Adjust colors for clarity
  theme_minimal() +
  labs(title = "Sankey Diagram Reflecting Bacteriophage Composition",
       x = "Metadata Layers",
       y = "Count",
       fill = "Microbiome Cluster") +
  theme(legend.position = "bottom")

# Save as SVG for easy editing
ggsave("Bacteriophage_Sankey_with_legend.svg", plot = p, width = 12, height = 6, dpi = 300)

# Display the plot
print(p)
