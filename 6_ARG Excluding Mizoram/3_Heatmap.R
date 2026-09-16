# Load required libraries
library(dplyr)
library(tidyr)
library(readr)
library(stringr)
library(pheatmap)
library(tibble)
library(ggplot2)

# Step 1: Read and reshape the data
arg_data <- read_csv("ARG.csv")

# Clean gene names (remove __CLASS suffix)
clean_names <- colnames(arg_data)[5:ncol(arg_data)]
clean_names <- str_remove(clean_names, "__.*")
colnames(arg_data)[5:ncol(arg_data)] <- clean_names

# Step 2: Reshape to long format
arg_long <- arg_data %>%
  pivot_longer(
    cols = -(bin:Year),
    names_to = "Gene",
    values_to = "Coverage"
  )

# Step 3: Compute top 20 genes by total coverage
top_genes <- arg_long %>%
  group_by(Gene) %>%
  summarise(total_coverage = sum(Coverage, na.rm = TRUE)) %>%
  arrange(desc(total_coverage)) %>%
  slice(1:20) %>%
  pull(Gene)

# Step 4: Filter to top genes only
filtered_data <- arg_long %>%
  filter(Gene %in% top_genes)

# Step 5: Create wide matrix of genes (rows) vs samples (columns)
gene_matrix <- filtered_data %>%
  pivot_wider(
    id_cols = Gene,
    names_from = bin,
    values_from = Coverage,
    values_fill = 0
  ) %>%
  column_to_rownames("Gene") %>%
  as.matrix()

# Step 6: Prepare sample annotations
sample_metadata <- arg_data %>%
  select(bin, Type, Time, Year) %>%
  distinct() %>%
  mutate(Year = factor(Year, levels = c("First_6_month_Pre_monsoon", "Last_6_month_Post_monsoon"))) %>%
  arrange(Year)  # Order by Pre → Post monsoon

# Order columns of matrix to match sample order
ordered_bins <- sample_metadata$bin
gene_matrix <- gene_matrix[, ordered_bins]

# Step 7: Create annotation dataframe
annotation_df <- sample_metadata %>%
  column_to_rownames("bin")  # rownames must match column names of matrix

# Step 8: Define annotation colors
annotation_colors <- list(
  Year = c(
    "First_6_month_Pre_monsoon" = "#1b9e77",
    "Last_6_month_Post_monsoon" = "#d95f02"
  ),
  Type = setNames(RColorBrewer::brewer.pal(length(unique(sample_metadata$Type)), "Set2"),
                  unique(sample_metadata$Type)),
  Time = setNames(RColorBrewer::brewer.pal(length(unique(sample_metadata$Time)), "Pastel1"),
                  unique(sample_metadata$Time))
)

# Step 9: Plot heatmap
pheatmap(
  gene_matrix,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  annotation_col = annotation_df,
  annotation_colors = annotation_colors,
  fontsize_row = 8,
  main = "Top 20 ARG Genes Across Samples (Pre vs Post Monsoon)",
  color = colorRampPalette(c("white", "blue"))(100),
  show_rownames = TRUE,
  show_colnames = FALSE,
  filename = "Top20_ARG_Genes_Heatmap.png",  # ⬅️ PDF file
  width = 14,   # ⬅️ width in inches
  height = 8   # ⬅️ height in inches
)
