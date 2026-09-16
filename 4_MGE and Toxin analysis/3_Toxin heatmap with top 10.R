library(readr)
library(dplyr)
library(ggplot2)
library(ggnewscale)  # For multiple fill scales

# Load data
data <- read_csv("Toxin_Summary.csv", show_col_types = FALSE)

# Filter Secreted toxins
secreted_df <- data %>%
  filter(Toxin_confidence_level == "Secreted Toxin") %>%
  mutate(MAG_Bacteria = paste0(MAG_ID, " (", Bacteria, ")"))

# Identify top 10 toxins
top10_toxins <- secreted_df %>%
  count(NAME, name = "Total") %>%
  arrange(desc(Total)) %>%
  slice_head(n = 10) %>%
  pull(NAME)

# Order toxins
toxin_order <- secreted_df %>%
  count(NAME, name = "Total") %>%
  mutate(Group = if_else(NAME %in% top10_toxins, "Top10", "Other")) %>%
  arrange(desc(Group), desc(Total)) %>%
  pull(NAME)

# Create plot data
plot_df <- secreted_df %>%
  count(MAG_Bacteria, NAME, name = "Count") %>%
  rename(Toxin = NAME) %>%
  mutate(
    Toxin = factor(Toxin, levels = toxin_order),
    IsTop10 = if_else(as.character(Toxin) %in% top10_toxins, "Top 10", "Other")
  )

# Plot
ggplot() +
  # 1. Main heatmap (Count)
  geom_tile(
    data = plot_df,
    aes(x = Toxin, y = MAG_Bacteria, fill = Count),
    color = "white", linewidth = 0.3
  ) +
  scale_fill_gradientn(
    colours = c("skyblue", "dodgerblue", "darkblue"),
    name = "Toxin Count"
  ) +
  
  # 2. Reset fill for second layer
  new_scale_fill() +
  
  # 3. Marker strip below X-axis for Top 10
  geom_tile(
    data = plot_df,
    aes(x = Toxin, y = -0.5, fill = IsTop10),
    height = 0.3
  ) +
  scale_fill_manual(
    values = c("Top 10" = "goldenrod", "Other" = "grey90"),
    name = "Top 10 Marker"
  ) +
  
  # 4. Final plot styling
  scale_y_discrete(expand = expansion(add = c(0.6, 0))) +
  theme_minimal(base_size = 13) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y = element_text(size = 10),
    legend.position = "right"
  ) +
  labs(
    title = "Secreted Toxins per MAG (Top 10 Highlighted Below)",
    x = "Toxin Name",
    y = "MAG ID (Bacteria)"
  )


# Plot
p <- ggplot() +
  # 1. Main heatmap (Count)
  geom_tile(
    data = plot_df,
    aes(x = Toxin, y = MAG_Bacteria, fill = Count),
    color = "white", linewidth = 0.3
  ) +
  scale_fill_gradientn(
    colours = c("skyblue", "dodgerblue", "darkblue"),
    name = "Toxin Count"
  ) +
  
  # 2. Reset fill for second layer
  new_scale_fill() +
  
  # 3. Marker strip below X-axis for Top 10
  geom_tile(
    data = plot_df,
    aes(x = Toxin, y = -0.5, fill = IsTop10),
    height = 0.3
  ) +
  scale_fill_manual(
    values = c("Top 10" = "goldenrod", "Other" = "grey90"),
    name = "Top 10 Marker"
  ) +
  
  # 4. Final plot styling
  scale_y_discrete(expand = expansion(add = c(0.6, 0))) +
  theme_minimal(base_size = 13) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y = element_text(size = 10),
    legend.position = "right"
  ) +
  labs(
    title = "Secreted Toxins per MAG (Top 10 Highlighted Below)",
    x = "Toxin Name",
    y = "MAG ID (Bacteria)"
  )

p

# Save as PNG
ggsave(
  "Secreted_Toxin_Heatmap_Top10.png",
  plot = p,
  width = 16,
  height = 8,
  dpi = 600
)

# Save as SVG
ggsave(
  "Secreted_Toxin_Heatmap_Top10.svg",
  plot = p,
  width = 16,
  height = 8
)

# Save as PDF
ggsave(
  "Secreted_Toxin_Heatmap_Top10.pdf",
  plot = p,
  width = 16,
  height = 8
)


