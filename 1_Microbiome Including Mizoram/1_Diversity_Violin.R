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
pc$Shannon <- diversity(m_com, index = "shannon")

# Convert abundance data to integer counts (if it's in percentages)
m_com_int <- round(m_com * 100)  # Adjust based on actual data type

# Ensure there are no negative values
m_com_int[m_com_int < 0] <- 0

# Calculate Chao1 diversity correctly
chao_results <- estimateR(m_com_int)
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
  labs(title = "Shannon Diversity Early and Late Phase", y = "Shannon Index", x = "Year")
p1
# Save as SVG for easy editing
ggsave("Shannon Diversity Early and Late Phase.svg", plot = p1, width = 8, height = 4, dpi = 300)

# Create Chao1 diversity plots
p2 <- ggplot(pc, aes(x = Year, y = Chao1, fill = Year)) +
  geom_violin(trim = FALSE, alpha = 0.5) +
  geom_boxplot(width = 0.01, outlier.shape = 23) +
  theme_minimal() +
  labs(title = "Chao1 Diversity Early and Late Phase", y = "Chao1 Index", x = "Year")

p2
# Save as SVG for easy editing
ggsave("Chao1 Diversity Early and Late Phase.svg", plot = p2, width = 8, height = 4, dpi = 300)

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


#############################################################
####Comparison with Mizoram

library(ggpubr)

# Pairwise comparisons with Mizoram
ward_levels <- levels(factor(pc$Type))
mizoram_comp <- lapply(setdiff(ward_levels, "Mizoram"), function(x) c("Mizoram", x))


p3 <- ggplot(pc, aes(x = Type, y = Shannon, fill = Type)) +
  geom_violin(trim = FALSE, alpha = 0.5) +
  geom_boxplot(width = 0.08, size = 0.3, outlier.shape = NA) +   # thinner boxplot
  stat_compare_means(comparisons = mizoram_comp,
                     method = "wilcox.test",
                     label = "p.format") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(size = 14, angle = 45, hjust = 1),
    axis.text.y = element_text(size = 14),
    axis.title = element_text(size = 16),
    plot.title = element_text(size = 18, face = "bold")
  ) +
  labs(title = "Shannon Diversity across wards",
       y = "Shannon Index",
       x = "Ward")

ggsave("Shannon Diversity across wards_with p value.svg", plot = p3, width = 10, height = 6, dpi = 300)

p4 <- ggplot(pc, aes(x = Type, y = Chao1, fill = Type)) +
  geom_violin(trim = FALSE, alpha = 0.5) +
  geom_boxplot(width = 0.08, size = 0.3, outlier.shape = NA) +
  stat_compare_means(comparisons = mizoram_comp,
                     method = "wilcox.test",
                     label = "p.format") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(size = 14, angle = 45, hjust = 1),
    axis.text.y = element_text(size = 14),
    axis.title = element_text(size = 16),
    plot.title = element_text(size = 18, face = "bold")
  ) +
  labs(title = "Chao1 Diversity across wards",
       y = "Chao1 Index",
       x = "Ward")

ggsave("Chao1 Diversity across wards_with p value.svg", plot = p4, width = 10, height = 6, dpi = 300)


######################################
### Alpha Diversity Summary

# ----------------------------------------------------
# Calculate Mean and SEM for Shannon and Chao1 by Ward
# ----------------------------------------------------

library(dplyr)

div_summary <- pc %>%
  group_by(Type) %>%
  summarise(
    Shannon_mean = mean(Shannon, na.rm = TRUE),
    Shannon_SEM = sd(Shannon, na.rm = TRUE) / sqrt(n()),
    Chao1_mean = mean(Chao1, na.rm = TRUE),
    Chao1_SEM = sd(Chao1, na.rm = TRUE) / sqrt(n()),
    N = n()
  )

# Round values for manuscript clarity
div_summary <- div_summary %>%
  mutate(
    Shannon_mean = round(Shannon_mean, 3),
    Shannon_SEM = round(Shannon_SEM, 3),
    Chao1_mean = round(Chao1_mean, 1),
    Chao1_SEM = round(Chao1_SEM, 1)
  )

# Save table
write.csv(div_summary,
          "Alpha_Diversity_Location_Summary.csv",
          row.names = FALSE)

div_summary


######################################
### Alpha Diversity Summary by Time

# ----------------------------------------------------
# Calculate Mean and SEM for Shannon and Chao1 by Time
# ----------------------------------------------------

div_summary_time <- pc %>%
  group_by(Time) %>%
  summarise(
    Shannon_mean = mean(Shannon, na.rm = TRUE),
    Shannon_SEM = sd(Shannon, na.rm = TRUE) / sqrt(n()),
    Chao1_mean = mean(Chao1, na.rm = TRUE),
    Chao1_SEM = sd(Chao1, na.rm = TRUE) / sqrt(n()),
    N = n()
  )

# Round values for manuscript clarity
div_summary_time <- div_summary_time %>%
  mutate(
    Shannon_mean = round(Shannon_mean, 3),
    Shannon_SEM = round(Shannon_SEM, 3),
    Chao1_mean = round(Chao1_mean, 1),
    Chao1_SEM = round(Chao1_SEM, 1)
  )

# Save table
write.csv(div_summary_time,
          "Alpha_Diversity_Time_Summary.csv",
          row.names = FALSE)

div_summary_time
