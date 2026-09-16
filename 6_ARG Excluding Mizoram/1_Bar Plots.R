library(dplyr)
library(tidyr)
library(ggplot2)
library(readr)
library(stringr)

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
