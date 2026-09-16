library(dplyr)
library(tidyr)
library(ggplot2)
library(readr)
library(stringr)

library(tidytext)
# Read the data
arg_data <- read_csv("ARG.csv")

# Reshape to long format
arg_long <- arg_data %>%
  pivot_longer(
    cols = -(bin:Year),
    names_to = "Gene",
    values_to = "Coverage"
  )

# Extract ARG class from gene name (part after '__')
arg_long <- arg_long %>%
  mutate(
    ARG_Class = str_extract(Gene, "(?<=__).*")
  )

# Group by ARG class and Year (e.g., Pre vs Post monsoon)
arg_summary_class <- arg_long %>%
  group_by(ARG_Class, Year) %>%
  summarise(
    mean_coverage = mean(Coverage, na.rm = TRUE),
    total_coverage = sum(Coverage, na.rm = TRUE),
    .groups = "drop"
  )

# Preview
print(arg_summary_class)

# Plot: mean ARG class abundance by season (Year)
ggplot(arg_summary_class, aes(x = ARG_Class, y = mean_coverage, fill = Year)) +
  geom_bar(stat = "identity", position = "dodge") +
  theme_minimal(base_size = 14) +
  labs(
    title = "Mean ARG Class Abundance by Season",
    x = "ARG Class",
    y = "Mean Coverage"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.margin = margin(10, 10, 10, 40)  # top, right, bottom, left in 'pt'
  ) +
  coord_cartesian(clip = "off")  # ensures labels aren't clipped

# Save the last plot as SVG
ggsave("ARG_class_abundance_by_season.svg", width = 12, height = 6, units = "in", device = "svg")


#Read and reshape the data based on months
arg_long <- arg_data %>%
  pivot_longer(cols = -(bin:Year), names_to = "Gene", values_to = "Coverage") %>%
  mutate(
    ARG_Class = str_split_fixed(Gene, "__", 2)[, 2],
    Time = factor(Time, levels = c("Jan-Feb", "Mar-Apr-May", "Jul-Aug", "Sept-Oct", "Nov-Dec"))  # Ordered!
  ) %>%
  filter(ARG_Class != "")

#Summarize Coverage by ARG Class and Month
arg_month_summary <- arg_long %>%
  group_by(ARG_Class, Time) %>%
  summarise(
    mean_coverage = mean(Coverage, na.rm = TRUE),
    .groups = "drop"
  )


#Plot: Mean ARG Class Coverage by Month
ggplot(arg_month_summary, aes(x = ARG_Class, y = mean_coverage, fill = Time)) +
  geom_bar(stat = "identity", position = "dodge") +
  theme_minimal(base_size = 14) +
  labs(
    title = "Mean ARG Class Abundance by Month",
    x = "ARG Class",
    y = "Mean Coverage"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.margin = margin(10, 10, 10, 40)
  ) +
  coord_cartesian(clip = "off")

ggsave("ARG_class_abundance_by_month.svg", width = 12, height = 6, device = "svg")


#reshape the data for faceted bar plot
arg_long <- arg_data %>%
  pivot_longer(cols = -(bin:Year), names_to = "Gene", values_to = "Coverage") %>%
  mutate(
    ARG_Class = str_split_fixed(Gene, "__", 2)[, 2],
    Time = factor(Time, levels = c("Jan-Feb", "Mar-Apr-May", "Jul-Aug", "Sept-Oct", "Nov-Dec"))
  ) %>%
  filter(ARG_Class != "")

# Summarize mean coverage
arg_month_summary <- arg_long %>%
  group_by(ARG_Class, Time) %>%
  summarise(mean_coverage = mean(Coverage, na.rm = TRUE), .groups = "drop")


#Faceted barplot with ordered bars and small fonts
library(tidytext)
ggplot(arg_month_summary, aes(x = reorder_within(ARG_Class, mean_coverage, Time), y = mean_coverage, fill = Time)) +
  geom_bar(stat = "identity", show.legend = FALSE) +
  facet_wrap(~ Time, scales = "free_x", nrow = 1) +
  scale_x_reordered() +
  theme_minimal(base_size = 14) +
  labs(
    title = "Mean ARG Class Abundance by Month",
    x = "ARG Class",
    y = "Mean Coverage"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 7),  # smaller font
    strip.text = element_text(size = 12),
    plot.margin = margin(10, 10, 10, 10)
  )


ggsave("ARG_faceted_ordered_barplot.svg", width = 14, height = 6, device = "svg")



ward_summary <- arg_long %>%
  group_by(Type, ARG_Class) %>%
  summarise(
    mean_coverage = mean(Coverage, na.rm = TRUE),
    .groups = "drop"
  )



ggplot(ward_summary, aes(x = reorder_within(ARG_Class, mean_coverage, Type), y = mean_coverage, fill = Type)) +
  geom_bar(stat = "identity", show.legend = FALSE) +
  facet_wrap(~ Type, scales = "free_x", nrow = 1) +
  scale_x_reordered() +
  theme_minimal(base_size = 14) +
  labs(
    title = "Mean ARG Class Abundance by Ward",
    x = "ARG Class",
    y = "Mean Coverage"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
    strip.text = element_text(size = 12)
  )

ggsave("ARG_faceted_ordered_barplot_across_wards.svg", width = 14, height = 6, device = "svg")


ggplot(ward_summary, aes(x = ARG_Class, y = mean_coverage, fill = Type)) +
  geom_bar(stat = "identity", position = "dodge") +
  theme_minimal(base_size = 14) +
  labs(
    title = "Comparison of ARG Class Abundance Across Wards",
    x = "ARG Class",
    y = "Mean Coverage"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8)
  )

ggsave("ARG_barplot_across_wards.svg", width = 14, height = 6, device = "svg")



# ------------------------------------------------------------
# Identify ARG classes significantly higher in Mizoram
# using location names from the Type column
# ------------------------------------------------------------

library(readr)
library(dplyr)
library(tidyr)
library(stringr)
library(ggplot2)
library(ggpubr)

# Read data
arg_data <- read_csv("ARG.csv", show_col_types = FALSE)

# Check location names present in Type column
print(unique(arg_data$Type))

# Convert to long format and extract ARG class
arg_long <- arg_data %>%
  pivot_longer(
    cols = -(bin:Year),
    names_to = "Gene",
    values_to = "Coverage"
  ) %>%
  mutate(
    ARG_Class = str_split_fixed(Gene, "__", 2)[, 2],
    Type = as.factor(Type)
  ) %>%
  filter(ARG_Class != "")

# Summarize gene-level coverage into class-level coverage for each sample
arg_class_sample <- arg_long %>%
  group_by(bin, Type, Time, Year, ARG_Class) %>%
  summarise(
    Class_Coverage = sum(Coverage, na.rm = TRUE),
    .groups = "drop"
  )

# Create comparison group based on Type column
arg_class_sample <- arg_class_sample %>%
  mutate(
    Location_Group = ifelse(Type == "Mizoram", "Mizoram", "Other_Locations")
  )

# Statistical testing for each ARG class
test_results <- arg_class_sample %>%
  group_by(ARG_Class) %>%
  summarise(
    mean_mizoram = mean(Class_Coverage[Location_Group == "Mizoram"], na.rm = TRUE),
    mean_others = mean(Class_Coverage[Location_Group == "Other_Locations"], na.rm = TRUE),
    p_value = tryCatch(
      wilcox.test(
        Class_Coverage[Location_Group == "Mizoram"],
        Class_Coverage[Location_Group == "Other_Locations"],
        alternative = "greater"
      )$p.value,
      error = function(e) NA_real_
    ),
    .groups = "drop"
  ) %>%
  mutate(
    p_adj = p.adjust(p_value, method = "BH")
  )

# Save statistics table
write.csv(test_results, "ARG_classes_Mizoram_vs_Others_statistics.csv", row.names = FALSE)

print(test_results)

# Keep only classes significantly higher in Mizoram
sig_mizoram_classes <- test_results %>%
  filter(
    !is.na(p_adj),
    mean_mizoram > mean_others,
    p_adj < 0.05
  ) %>%
  arrange(desc(mean_mizoram)) %>%
  pull(ARG_Class)

# Plot only if significant classes are found
if (length(sig_mizoram_classes) == 0) {
  message("No ARG classes are significantly higher in Mizoram after BH correction.")
} else {
  
  plot_data <- arg_class_sample %>%
    filter(ARG_Class %in% sig_mizoram_classes)
  
  class_order <- test_results %>%
    filter(ARG_Class %in% sig_mizoram_classes) %>%
    arrange(desc(mean_mizoram)) %>%
    pull(ARG_Class)
  
  plot_data$ARG_Class <- factor(plot_data$ARG_Class, levels = class_order)
  
  p_mizoram <- ggplot(plot_data, aes(x = Location_Group, y = Class_Coverage, fill = Location_Group)) +
    geom_violin(trim = FALSE, alpha = 0.5) +
    geom_boxplot(width = 0.12, size = 0.3, outlier.shape = NA) +
    facet_wrap(~ ARG_Class, scales = "free_y", ncol = 3) +
    stat_compare_means(
      comparisons = list(c("Other_Locations", "Mizoram")),
      method = "wilcox.test",
      alternative = "greater",
      label = "p.format"
    ) +
    theme_minimal(base_size = 14) +
    labs(
      title = "ARG classes significantly enriched in Mizoram",
      x = NULL,
      y = "Class-level coverage"
    ) +
    theme(
      axis.text.x = element_text(size = 11, angle = 20, hjust = 1),
      axis.text.y = element_text(size = 11),
      axis.title = element_text(size = 14),
      strip.text = element_text(size = 11, face = "bold"),
      plot.title = element_text(size = 16, face = "bold"),
      legend.position = "none"
    )
  
  print(p_mizoram)
  
  ggsave(
    "ARG_classes_significantly_high_in_Mizoram.svg",
    plot = p_mizoram,
    width = 12,
    height = max(6, ceiling(length(sig_mizoram_classes) / 3) * 3),
    device = "svg"
  )
}



# ------------------------------------------------------------
# ARG classes significantly higher in Mizoram vs each location separately
# ------------------------------------------------------------

library(readr)
library(dplyr)
library(tidyr)
library(stringr)
library(ggplot2)
library(ggpubr)

# Read data
arg_data <- read_csv("ARG.csv", show_col_types = FALSE)

# Check available locations
print(unique(arg_data$Type))

# Convert to long format and extract ARG class
arg_long <- arg_data %>%
  pivot_longer(
    cols = -(bin:Year),
    names_to = "Gene",
    values_to = "Coverage"
  ) %>%
  mutate(
    ARG_Class = str_split_fixed(Gene, "__", 2)[, 2],
    Type = as.factor(Type)
  ) %>%
  filter(ARG_Class != "")

# Summarize gene-level coverage into class-level coverage per sample
arg_class_sample <- arg_long %>%
  group_by(bin, Type, Time, Year, ARG_Class) %>%
  summarise(
    Class_Coverage = sum(Coverage, na.rm = TRUE),
    .groups = "drop"
  )

# Define Mizoram and other locations
mizoram_label <- "Mizoram"
other_locations <- setdiff(unique(arg_class_sample$Type), mizoram_label)

# Pairwise tests: Mizoram vs each other location for each ARG class
pairwise_results <- lapply(other_locations, function(loc) {
  
  subdat <- arg_class_sample %>%
    filter(Type %in% c(mizoram_label, loc))
  
  subdat %>%
    group_by(ARG_Class) %>%
    summarise(
      Comparison = paste(mizoram_label, "vs", loc),
      Other_Location = as.character(loc),
      mean_mizoram = mean(Class_Coverage[Type == mizoram_label], na.rm = TRUE),
      mean_other = mean(Class_Coverage[Type == loc], na.rm = TRUE),
      p_value = tryCatch(
        wilcox.test(
          Class_Coverage[Type == mizoram_label],
          Class_Coverage[Type == loc],
          alternative = "greater"
        )$p.value,
        error = function(e) NA_real_
      ),
      .groups = "drop"
    )
}) %>%
  bind_rows() %>%
  group_by(Other_Location) %>%
  mutate(p_adj = p.adjust(p_value, method = "BH")) %>%
  ungroup()

# Save all pairwise statistics
write.csv(pairwise_results,
          "ARG_classes_Mizoram_vs_each_location_statistics.csv",
          row.names = FALSE)

print(pairwise_results)

# Keep ARG classes significantly higher in Mizoram in at least one pairwise comparison
sig_classes_any <- pairwise_results %>%
  filter(!is.na(p_adj), mean_mizoram > mean_other, p_adj < 0.05) %>%
  pull(ARG_Class) %>%
  unique()

# Optional stricter filter:
# ARG classes significantly higher in Mizoram against ALL other locations
sig_classes_all <- pairwise_results %>%
  filter(!is.na(p_adj), mean_mizoram > mean_other, p_adj < 0.05) %>%
  group_by(ARG_Class) %>%
  summarise(n_sig = n_distinct(Other_Location), .groups = "drop") %>%
  filter(n_sig == length(other_locations)) %>%
  pull(ARG_Class)

cat("\nClasses significant in Mizoram vs at least one location:\n")
print(sig_classes_any)

cat("\nClasses significant in Mizoram vs all locations:\n")
print(sig_classes_all)

# Choose what to plot:
# use sig_classes_any for lenient version
# use sig_classes_all for strict version
classes_to_plot <- sig_classes_any

if (length(classes_to_plot) == 0) {
  message("No ARG classes are significantly higher in Mizoram compared to individual locations after BH correction.")
} else {
  
  plot_data <- arg_class_sample %>%
    filter(ARG_Class %in% classes_to_plot)
  
  # Order classes by average Mizoram abundance
  class_order <- plot_data %>%
    filter(Type == mizoram_label) %>%
    group_by(ARG_Class) %>%
    summarise(mean_miz = mean(Class_Coverage, na.rm = TRUE), .groups = "drop") %>%
    arrange(desc(mean_miz)) %>%
    pull(ARG_Class)
  
  plot_data$ARG_Class <- factor(plot_data$ARG_Class, levels = class_order)
  
  # Pairwise comparison list for ggpubr
  my_comparisons <- lapply(other_locations, function(loc) c(as.character(loc), mizoram_label))
  
  # Plot
  p_mizoram_pairwise <- ggplot(plot_data, aes(x = Type, y = Class_Coverage, fill = Type)) +
    geom_violin(trim = FALSE, alpha = 0.5) +
    geom_boxplot(width = 0.12, size = 0.3, outlier.shape = NA) +
    facet_wrap(~ ARG_Class, scales = "free_y", ncol = 3) +
    stat_compare_means(
      comparisons = my_comparisons,
      method = "wilcox.test",
      label = "p.signif"
    ) +
    theme_minimal(base_size = 14) +
    labs(
      title = "ARG classes enriched in Mizoram compared with other locations",
      x = "Location",
      y = "Class-level coverage"
    ) +
    theme(
      axis.text.x = element_text(size = 10, angle = 45, hjust = 1),
      axis.text.y = element_text(size = 10),
      axis.title = element_text(size = 13),
      strip.text = element_text(size = 11, face = "bold"),
      plot.title = element_text(size = 16, face = "bold"),
      legend.position = "none"
    )
  
  print(p_mizoram_pairwise)
  
  ggsave(
    "ARG_classes_enriched_in_Mizoram_pairwise.svg",
    plot = p_mizoram_pairwise,
    width = 14,
    height = max(6, ceiling(length(classes_to_plot) / 3) * 3),
    device = "svg"
  )
}


# ------------------------------------------------------------
# STRICT: ARG classes significantly higher in Mizoram
# compared with ALL other locations individually
# ------------------------------------------------------------

library(readr)
library(dplyr)
library(tidyr)
library(stringr)
library(ggplot2)
library(ggpubr)

# Read data
arg_data <- read_csv("ARG.csv", show_col_types = FALSE)

# Check available locations
print(unique(arg_data$Type))

# Convert to long format and extract ARG class
arg_long <- arg_data %>%
  pivot_longer(
    cols = -(bin:Year),
    names_to = "Gene",
    values_to = "Coverage"
  ) %>%
  mutate(
    ARG_Class = str_split_fixed(Gene, "__", 2)[, 2],
    Type = as.factor(Type)
  ) %>%
  filter(ARG_Class != "")

# Summarize gene-level coverage into class-level coverage per sample
arg_class_sample <- arg_long %>%
  group_by(bin, Type, Time, Year, ARG_Class) %>%
  summarise(
    Class_Coverage = sum(Coverage, na.rm = TRUE),
    .groups = "drop"
  )

# Define Mizoram and other locations
mizoram_label <- "Mizoram"
other_locations <- setdiff(unique(arg_class_sample$Type), mizoram_label)

# Pairwise tests: Mizoram vs each other location for each ARG class
pairwise_results <- lapply(other_locations, function(loc) {
  
  subdat <- arg_class_sample %>%
    filter(Type %in% c(mizoram_label, loc))
  
  subdat %>%
    group_by(ARG_Class) %>%
    summarise(
      Other_Location = as.character(loc),
      mean_mizoram = mean(Class_Coverage[Type == mizoram_label], na.rm = TRUE),
      mean_other = mean(Class_Coverage[Type == loc], na.rm = TRUE),
      p_value = tryCatch(
        wilcox.test(
          Class_Coverage[Type == mizoram_label],
          Class_Coverage[Type == loc],
          alternative = "greater"
        )$p.value,
        error = function(e) NA_real_
      ),
      .groups = "drop"
    )
}) %>%
  bind_rows() %>%
  group_by(Other_Location) %>%
  mutate(p_adj = p.adjust(p_value, method = "BH")) %>%
  ungroup()

# Save all pairwise statistics
write.csv(
  pairwise_results,
  "ARG_classes_Mizoram_vs_each_location_statistics_strict.csv",
  row.names = FALSE
)

print(pairwise_results)

# STRICT filter:
# keep only ARG classes significantly higher in Mizoram vs ALL other locations
sig_classes_all <- pairwise_results %>%
  filter(!is.na(p_adj), mean_mizoram > mean_other, p_adj < 0.05) %>%
  group_by(ARG_Class) %>%
  summarise(n_sig = n_distinct(Other_Location), .groups = "drop") %>%
  filter(n_sig == length(other_locations)) %>%
  pull(ARG_Class)

cat("\nStrictly significant ARG classes in Mizoram vs ALL other locations:\n")
print(sig_classes_all)

if (length(sig_classes_all) == 0) {
  message("No ARG classes are significantly higher in Mizoram than all other locations after BH correction.")
} else {
  
  # Plot data for strict significant classes only
  plot_data <- arg_class_sample %>%
    filter(ARG_Class %in% sig_classes_all)
  
  # Order classes by mean abundance in Mizoram
  class_order <- plot_data %>%
    filter(Type == mizoram_label) %>%
    group_by(ARG_Class) %>%
    summarise(mean_miz = mean(Class_Coverage, na.rm = TRUE), .groups = "drop") %>%
    arrange(desc(mean_miz)) %>%
    pull(ARG_Class)
  
  plot_data$ARG_Class <- factor(plot_data$ARG_Class, levels = class_order)
  
  # Pairwise comparison list for plotting
  my_comparisons <- lapply(other_locations, function(loc) c(as.character(loc), mizoram_label))
  
  # Plot
  p_mizoram_strict <- ggplot(plot_data, aes(x = Type, y = Class_Coverage, fill = Type)) +
    geom_violin(trim = FALSE, alpha = 0.5) +
    geom_boxplot(width = 0.12, size = 0.3, outlier.shape = NA) +
    facet_wrap(~ ARG_Class, scales = "free_y", ncol = 3) +
    stat_compare_means(
      comparisons = my_comparisons,
      method = "wilcox.test",
      label = "p.signif"
    ) +
    theme_minimal(base_size = 14) +
    labs(
      title = "ARG classes significantly enriched in Mizoram vs all other locations",
      x = "Location",
      y = "Class-level coverage"
    ) +
    theme(
      axis.text.x = element_text(size = 10, angle = 45, hjust = 1),
      axis.text.y = element_text(size = 10),
      axis.title = element_text(size = 13),
      strip.text = element_text(size = 11, face = "bold"),
      plot.title = element_text(size = 16, face = "bold"),
      legend.position = "none"
    )
  
  print(p_mizoram_strict)
  
  ggsave(
    "ARG_classes_strictly_enriched_in_Mizoram.svg",
    plot = p_mizoram_strict,
    width = 14,
    height = max(6, ceiling(length(sig_classes_all) / 3) * 3),
    device = "svg"
  )
}

