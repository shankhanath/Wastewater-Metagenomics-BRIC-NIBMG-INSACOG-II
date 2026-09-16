# Install required packages
packages <- c("ggplot2", "rstatix", "dplyr", "ggpubr", "reshape2", "ggrepel", "readr")
install_if_missing <- function(p) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
invisible(lapply(packages, install_if_missing))

# Load packages
library(ggplot2)
library(rstatix)
library(dplyr)
library(ggpubr)
library(reshape2)
library(ggrepel)
library(readr)

# Read data
data <- read_csv("Season.csv")

# Convert metadata columns to factors
data$Type <- as.factor(data$Type)
data$Time <- factor(data$Time, levels = c("Jan-Feb", "Mar-Apr-May", "Jul-Aug", "Sept-Oct", "Nov-Dec"))
data$Year <- as.factor(data$Year)

# Extract abundance matrix
abundance_data <- data[, -(1:5)]
mean_abundance <- colMeans(abundance_data, na.rm = TRUE)
abundant_species <- names(mean_abundance[mean_abundance > 1])

# --- 1. Boxplot of RNA copies by Time with Kruskal-Wallis Test ---
svg("RNA_copies_by_Time.svg", width = 10, height = 6)
p1 <- ggplot(data, aes(x = Time, y = Average_RNA_copies_per_Litre, fill = Time)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.2, alpha = 0.5) +
  theme_minimal() +
  stat_compare_means(method = "kruskal.test", label.y = max(data$Average_RNA_copies_per_Litre, na.rm = TRUE)*1.1) +
  labs(title = "Trend of SARS-CoV-2 RNA Copies Across Time",
       y = "RNA Copies per Litre",
       caption = "Statistical Test: Kruskal-Wallis test")
print(p1)
dev.off()

# --- 2. Boxplot of RNA copies by Year (Pre vs Post Monsoon) ---
svg("RNA_copies_by_Year.svg", width = 6, height = 6)
p2 <- ggplot(data, aes(x = Year, y = Average_RNA_copies_per_Litre, fill = Year)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.2, alpha = 0.5) +
  theme_minimal() +
  stat_compare_means(method = "wilcox.test", label.y = max(data$Average_RNA_copies_per_Litre, na.rm = TRUE)*1.1) +
  labs(title = "Comparison of SARS-CoV-2 RNA Copies",
       y = "RNA Copies per Litre",
       caption = "Statistical Test: Wilcoxon rank-sum test")
print(p2)
dev.off()

# --- 3. Correlation of RNA copies with >1% abundant bacteria ---
cor_data <- data.frame(Average_RNA_copies_per_Litre = data$Average_RNA_copies_per_Litre)
cor_data <- cbind(cor_data, abundance_data[, abundant_species])

# Initialize correlation storage
cor_results <- data.frame(
  Bacteria = character(),
  Spearman_rho = numeric(),
  p_value = numeric(),
  stringsAsFactors = FALSE
)

# Loop through each bacterial species (>1% mean abundance)
for (bact in abundant_species) {
  cor_test <- cor.test(data$Average_RNA_copies_per_Litre, data[[bact]], method = "spearman")
  cor_results <- rbind(cor_results, data.frame(
    Bacteria = bact,
    Spearman_rho = cor_test$estimate,
    p_value = cor_test$p.value
  ))
}

# Filter significant correlations
sig_cor <- cor_results %>%
  filter(p_value < 0.05) %>%
  mutate(Direction = ifelse(Spearman_rho > 0, "Positive", "Negative")) %>%
  arrange(desc(abs(Spearman_rho)))


# --- 4. Correlation plot ---
# Save plot
svg("Significant_Correlations.svg", width = 10, height = 6)

ggplot(sig_cor, aes(x = reorder(Bacteria, Spearman_rho), y = Spearman_rho, fill = Direction)) +
  geom_col() +
  coord_flip() +
  geom_text(aes(label = round(Spearman_rho, 2)), hjust = -0.2, size = 3.5) +
  scale_fill_manual(values = c("Positive" = "darkgreen", "Negative" = "firebrick")) +
  theme_minimal() +
  labs(title = "Significant Spearman Correlations with SARS-CoV-2 RNA Copies",
       x = "Bacterial Species",
       y = "Spearman's ρ",
       caption = "Only species with mean abundance >1% considered\nTest: Spearman correlation")

dev.off()


