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

# Save diversity indices to a file
write.csv(pc[, c("Bin", "Type", "Time", "Year", "Shannon", "Chao1")], 
          "Diversity_Indices.csv", row.names = FALSE)

# Ensure 'Time' is treated as an ordered factor
pc$Time <- factor(pc$Time, levels = c("Jan-Feb", "Mar-Apr-May", 
                                      "Jul-Aug", "Sept-Oct", "Nov-Dec"),
                  ordered = TRUE)

# This is for pre and post monsoon
# Create Shannon diversity plots
p1 <- ggplot(pc, aes(x = Year, y = Shannon, fill = Year)) +
  geom_violin(trim = FALSE, alpha = 0.5) +
  geom_boxplot(width = 0.1, outlier.shape = NA) +
  theme_minimal() +
  labs(title = "Shannon Diversity Pre and Post Monsoon", y = "Shannon Index", x = "Year")
p1
# Save as SVG for easy editing
ggsave("Shannon Diversity Pre and Post Monsoon.svg", plot = p1, width = 8, height = 4, dpi = 300)

# Create Chao1 diversity plots
p2 <- ggplot(pc, aes(x = Year, y = Chao1, fill = Year)) +
  geom_violin(trim = FALSE, alpha = 0.5) +
  geom_boxplot(width = 0.01, outlier.shape = 23) +
  theme_minimal() +
  labs(title = "Chao1 Diversity Pre and Post Monsoon", y = "Chao1 Index", x = "Year")

p2
# Save as SVG for easy editing
ggsave("Chao1 Diversity Pre and Post Monsoon.svg", plot = p2, width = 8, height = 4, dpi = 300)

# This is for ward-wise
# Create Shannon diversity plots
p3 <- ggplot(pc, aes(x = Type, y = Shannon, fill = Type)) +
  geom_violin(trim = FALSE, alpha = 0.5) +
  geom_boxplot(width = 0.1, outlier.shape = NA) +
  theme_minimal() +
  labs(title = "Shannon Diversity across wards", y = "Shannon Index", x = "Ward")
p3
# Save as SVG for easy editing
ggsave("Shannon Diversity across wards.svg", plot = p3, width = 10, height = 6, dpi = 300)

# Create Chao1 diversity plots
p4<- ggplot(pc, aes(x = Type, y = Chao1, fill = Type)) +
  geom_violin(trim = FALSE, alpha = 0.5) +
  geom_boxplot(width = 0.1, outlier.shape = NA) +
  theme_minimal() +
  labs(title = "Chao1 Diversity across wards", y = "Chao1 Index", x = "Ward")
p4
# Save as SVG for easy editing
ggsave("Chao1 Diversity across wards.svg", plot = p4, width = 10, height = 6, dpi = 300)


# This is for Month-wise
# Create Shannon diversity plots
p5 <- ggplot(pc, aes(x = Time, y = Shannon, fill = Time)) +
  geom_violin(trim = FALSE, alpha = 0.5) +
  geom_boxplot(width = 0.1, outlier.shape = NA) +
  theme_minimal() +
  labs(title = "Shannon Diversity across Months", y = "Shannon Index", x = "Month")
p5
# Save as SVG for easy editing
ggsave("Shannon Diversity across Months.svg", plot = p5, width = 8, height = 4, dpi = 300)


# Create Chao1 diversity plots
p6 <- ggplot(pc, aes(x = Time, y = Chao1, fill = Time)) +
  geom_violin(trim = FALSE, alpha = 0.5) +
  geom_boxplot(width = 0.01, outlier.shape = NA) +
  theme_minimal() +
  labs(title = "Chao1 Diversity across Months", y = "Chao1 Index", x = "Month")
p6
# Save as SVG for easy editing
ggsave("Chao1 Diversity across Months.svg", plot = p6, width = 8, height = 3, dpi = 300)


