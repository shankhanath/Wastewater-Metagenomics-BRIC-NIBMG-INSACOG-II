library(readr)
library(dplyr)
library(ggplot2)

# Step 1: Read the data
data <- read_csv("Toxin_Summary.csv", show_col_types = FALSE)

# Step 2: Clean and prepare
data <- data %>%
  mutate(
    Toxin_confidence_level = case_when(
      Toxin_confidence_level == "Secreted Toxin" ~ "Secreted",
      Toxin_confidence_level == "Non-secreted Toxin" ~ "Non-secreted",
      TRUE ~ NA_character_
    ),
    MAG_Bacteria = paste0(MAG_ID, " (", Bacteria, ")")
  )

# Step 3: Count and compute percentages
percentage_df <- data %>%
  filter(!is.na(Toxin_confidence_level)) %>%
  group_by(MAG_Bacteria, Toxin_confidence_level) %>%
  summarise(Count = n(), .groups = "drop") %>%
  group_by(MAG_Bacteria) %>%
  mutate(Percent = Count / sum(Count) * 100)

# Step 4: Plot as stacked percentage bar
p <- ggplot(percentage_df, aes(x = MAG_Bacteria, y = Percent, fill = Toxin_confidence_level)) +
  geom_bar(stat = "identity", position = "stack") +
  scale_fill_manual(values = c("Secreted" = "steelblue", "Non-secreted" = "firebrick")) +
  theme_minimal(base_size = 14) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(
    title = "Percentage of Secreted vs Non-Secreted Toxins per MAG",
    x = "MAG ID (Bacteria)",
    y = "Percentage of Toxins",
    fill = "Toxin Type"
  )

p

# Save as high-resolution PNG
ggsave(
  "Toxin_Secreted_vs_NonSecreted.png",
  plot = p,
  width = 14,
  height = 8,
  dpi = 600
)


# Save as PDF - vector format
ggsave(
  "Toxin_Secreted_vs_NonSecreted.pdf",
  plot = p,
  width = 14,
  height = 8
)

# Save as SVG - vector format
ggsave(
  "Toxin_Secreted_vs_NonSecreted.svg",
  plot = p,
  width = 14,
  height = 8
)



