library(dplyr)
library(tidyr)
library(ggplot2)
library(readr)
library(stringr)
library(ggpubr)

# Load the data
arg_data <- read_csv("ARG.csv")

# Long format and fix class extraction
arg_long <- arg_data %>%
  pivot_longer(cols = -(bin:Year), names_to = "Gene", values_to = "Coverage") %>%
  mutate(
    ARG_Class = str_extract(Gene, "(?<=__)[^_]+"),  # Extract full class name including hyphens
    Time = factor(Time, levels = c("Jan-Feb", "Mar-Apr-May", "Jul-Aug", "Sept-Oct", "Nov-Dec"), ordered = TRUE),
    Time_Order = as.numeric(Time)
  ) %>%
  filter(!is.na(ARG_Class), !is.na(Time))

# Mean coverage by class per time point
arg_class_summary <- arg_long %>%
  group_by(ARG_Class, Time, Time_Order) %>%
  summarise(mean_coverage = mean(Coverage, na.rm = TRUE), .groups = "drop")

# Spearman trend test
trend_tests <- arg_class_summary %>%
  group_by(ARG_Class) %>%
  summarise(
    rho = cor(mean_coverage, Time_Order, method = "spearman"),
    p_value = cor.test(mean_coverage, Time_Order, method = "spearman")$p.value,
    fdr_p = p.adjust(cor.test(mean_coverage, Time_Order, method = "spearman")$p.value, method = "fdr"),
    .groups = "drop"
  ) %>%
  mutate(significant = fdr_p < 0.05)

# Select significant classes
significant_classes <- trend_tests %>%
  filter(significant) %>%
  pull(ARG_Class)

# Filter for plotting
plot_data <- arg_class_summary %>%
  filter(ARG_Class %in% significant_classes)

# Join to bring p-values into plot_data
plot_data <- left_join(plot_data, trend_tests, by = "ARG_Class")

# Create individual plots with p-values
plot_list <- plot_data %>%
  split(.$ARG_Class) %>%
  lapply(function(df) {
    class_name <- unique(df$ARG_Class)
    p_val <- formatC(unique(df$fdr_p), digits = 3, format = "e")
    rho_val <- round(unique(df$rho), 2)
    
    ggplot(df, aes(x = Time, y = mean_coverage, group = 1)) +
      geom_line(color = "darkblue", size = 1) +
      geom_point(size = 2) +
      theme_minimal(base_size = 12) +
      labs(
        title = class_name,
        subtitle = paste0("Spearman rho = ", rho_val, ", FDR p = ", p_val),
        x = "Month Group",
        y = "Mean Coverage"
      ) +
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold"),
        plot.subtitle = element_text(size = 10),
        axis.text.x = element_text(angle = 45, hjust = 1)
      )
  })

# Arrange into panel
panel_plot <- ggarrange(plotlist = plot_list, ncol = 3, nrow = ceiling(length(plot_list) / 3))

# Add annotation for methods
annotated_plot <- annotate_figure(
  panel_plot,
  bottom = text_grob("Trend test: Spearman correlation | Post-hoc: FDR correction", 
                     size = 12, hjust = 0.5, face = "italic")
)

# Save as PDF
ggsave("ARG_Class_Temporal_Trends_Annotated.pdf", annotated_plot, width = 14, height = 10)
