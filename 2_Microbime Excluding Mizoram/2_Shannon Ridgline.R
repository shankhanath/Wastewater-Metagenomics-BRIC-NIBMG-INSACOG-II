# Load library for ridgeline plots
library(ggridges)


# Load necessary libraries
library(vegan)
library(ggplot2)

# Read data
pc <- read.csv("Season.csv", header = TRUE)

# Extract community matrix (columns with abundance data)
com <- pc[, 5:ncol(pc)]

# Convert to matrix
m_com <- as.matrix(com)

# Calculate Shannon diversity
pc$Shannon <- vegan::diversity(m_com, index = "shannon")

# Convert abundance data to integer counts (if it's in percentages)
m_com_int <- round(m_com * 100)  # Adjust based on actual data type

# Ensure there are no negative values
m_com_int[m_com_int < 0] <- 0

# Calculate Chao1 diversity correctly
chao_results <- vegan::estimateR(m_com_int)
pc$Chao1 <- chao_results[2, ]  # Extract Chao1 estimate

pc$Time <- factor(pc$Time, levels = c("Jan-Feb", "Mar-Apr-May", 
                                      "Jul-Aug", "Sept-Oct", "Nov-Dec"),
                  ordered = TRUE)

# Ridgeline plot
p1 <- ggplot(pc, aes(x = Shannon, y = Time, fill = Time)) +
  geom_density_ridges(alpha = 0.7, scale = 1, bandwidth = 0.15) +
  scale_fill_brewer(palette = "Set2") +
  theme_minimal() +
  labs(title = "Ridgeline Plot of Shannon Diversity", 
       x = "Shannon Diversity Index", 
       y = "Time")
p1

# Save as SVG for easy editing
ggsave("Shannon Diversity Ridgeline Plot.svg", plot = p1, width = 8, height = 5, dpi = 300)


p2 <- ggplot(pc, aes(x = Chao1, y = Time, fill = Time)) +
  geom_density_ridges(
    alpha = 0.7,
    scale = 1,             # Reduce vertical scaling
    bandwidth = 15,          # Increase bandwidth to smooth the density
    rel_min_height = 0.01    # Remove very narrow tails
  ) +
  scale_fill_brewer(palette = "Set2") +
  theme_minimal() +
  labs(
    title = "Ridgeline Plot of Chao1 Richness",
    x = "Chao1 Richness Estimate",
    y = "Time"
  )
p2

# Save as SVG for easy editing
ggsave("Chao Diversity Ridgeline Plot.svg", plot = p2, width = 8, height = 5, dpi = 300)
