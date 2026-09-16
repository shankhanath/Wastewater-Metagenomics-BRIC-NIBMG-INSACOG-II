# Load required packages
library(tidyverse)
library(lubridate)

# Read the CSV file
weather_data <- read.csv("Kalyani_Weather_2023.csv")

# Load required libraries
library(dplyr)
library(ggplot2)
library(lubridate)

# Parse Date column
weather_data$Date <- dmy_hm(weather_data$Date)

# Extract date only (drop time)
weather_data$Day <- as.Date(weather_data$Date)

# Summarize by day
daily_summary <- weather_data %>%
  group_by(Day) %>%
  summarise(
    Avg_Temp = mean(Temperature_C, na.rm = TRUE),
    Total_Precip = sum(Precipitation_kg_m2, na.rm = TRUE)
  )


# ============================================================
# Plot 1: Daily Average Temperature
# ============================================================

p_temp <- ggplot(daily_summary, aes(x = Day, y = Avg_Temp)) +
  geom_line(color = "tomato", size = 1) +
  labs(
    title = "Daily Average Temperature in Kalyani (2023)",
    x = "Date",
    y = "Average Temperature (°C)"
  ) +
  theme_minimal()

p_temp


# Save as SVG
ggsave(
  "Daily average temp in Kalyani.svg",
  plot = p_temp,
  width = 10,
  height = 6
)


# ============================================================
# Plot 2: Daily Cumulative Precipitation
# ============================================================

p_rain <- ggplot(daily_summary, aes(x = Day, y = Total_Precip)) +
  geom_col(fill = "skyblue") +
  labs(
    title = "Daily Cumulative Rainfall in Kalyani (2023)",
    x = "Date",
    y = "Total Precipitation (kg/m²)"
  ) +
  theme_minimal()

p_rain


# Save as SVG
ggsave(
  "Daily Cumulative Rainfall in Kalyani.svg",
  plot = p_rain,
  width = 10,
  height = 6
)