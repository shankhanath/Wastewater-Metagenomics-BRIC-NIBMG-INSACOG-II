library(vegan)
pc = read.csv("season.csv", header= TRUE)

#make community matrix - extract columns with abundance information
com = pc[,5:ncol(pc)]

#turn abundance data frame into a matrix
m_com = as.matrix(com)

set.seed(123)
nmds = metaMDS(m_com, distance = "bray")
nmds

plot(nmds)

#extract NMDS scores (x and y coordinates) for sites from newer versions of vegan package
data.scores = as.data.frame(scores(nmds)$sites)

#add columns to data frame 
data.scores$Sample = pc$Sample
data.scores$Time = pc$Time
data.scores$Type = pc$Type
data.scores$Year = pc$Year

head(data.scores)

library(ggplot2)

# Ensure 'Time' is treated as an ordered factor
data.scores$Time <- factor(data.scores$Time, 
                           levels = c("Jan-Feb" , "Mar-Apr-May" ,	"Jul-Aug" ,
                           "Sept-Oct" ,	"Nov-Dec"),
                           ordered = TRUE)



xz <- ggplot(data.scores, aes(x = NMDS1, y = NMDS2, colour = Year)) +
  geom_point(size = 2) +
  stat_ellipse(aes(group = Year), type = "norm", size = 0.8, linetype = "solid") +
  theme_minimal() +
  labs(title = "NMDS plot for Pre and Post Monsoon",
       x = "NMDS1", y = "NMDS2")


xz

ggsave("NMDS plot for Pre and Post Monsoon.svg")

xz <- ggplot(data.scores, aes(x = NMDS1, y = NMDS2, colour = Time)) +
  geom_point(size = 2) +
  stat_ellipse(aes(group = Time), type = "norm", size = 0.8, linetype = "solid") +
  theme_minimal() +
  labs(title = "NMDS plot for Months",
       x = "NMDS1", y = "NMDS2")


xz

ggsave("NMDS plot NMDS plot for Months.svg")


xz <- ggplot(data.scores, aes(x = NMDS1, y = NMDS2, colour = Type)) +
  geom_point(size = 2) +
  stat_ellipse(aes(group = Type), type = "norm", size = 0.8, linetype = "solid") +
  theme_minimal() +
  labs(title = "NMDS plot for Wards",
       x = "NMDS1", y = "NMDS2")


xz

ggsave("NMDS plot NMDS plot for Wards.svg")

# ---------------------------------------------------
# Quantitative temporal trend on NMDS
# ---------------------------------------------------

library(dplyr)
library(ggrepel)

# Compute centroids for each time group
time_centroids <- data.scores %>%
  group_by(Time) %>%
  summarise(
    NMDS1 = mean(NMDS1, na.rm = TRUE),
    NMDS2 = mean(NMDS2, na.rm = TRUE)
  )

# PERMANOVA for temporal effect
adonis_time <- adonis2(m_com ~ Time, data = pc, method = "bray", permutations = 999)
adonis_time

# Extract p-value and R2
perm_p <- adonis_time$`Pr(>F)`[1]
perm_r2 <- adonis_time$R2[1]

# New NMDS plot with temporal trajectory
p_time_trend <- ggplot(data.scores, aes(x = NMDS1, y = NMDS2, colour = Time)) +
  geom_point(size = 2.5, alpha = 0.8) +
  stat_ellipse(aes(group = Time), type = "norm", size = 0.8, linetype = "solid", alpha = 0.5) +
  geom_path(data = time_centroids,
            aes(x = NMDS1, y = NMDS2, group = 1),
            colour = "black", linewidth = 0.8,
            arrow = arrow(length = unit(0.18, "cm"))) +
  geom_point(data = time_centroids,
             aes(x = NMDS1, y = NMDS2),
             colour = "black", fill = "yellow",
             shape = 21, size = 4, stroke = 1) +
  geom_text_repel(data = time_centroids,
                  aes(x = NMDS1, y = NMDS2, label = Time),
                  colour = "black",
                  size = 4,
                  fontface = "bold",
                  show.legend = FALSE) +
  annotate("text",
           x = min(data.scores$NMDS1, na.rm = TRUE),
           y = max(data.scores$NMDS2, na.rm = TRUE),
           hjust = 0,
           label = paste0("PERMANOVA: R² = ", round(perm_r2, 3),
                          ", p = ", signif(perm_p, 3)),
           size = 4.5) +
  theme_minimal() +
  theme(
    axis.text = element_text(size = 13),
    axis.title = element_text(size = 15),
    plot.title = element_text(size = 17, face = "bold")
  ) +
  labs(title = "NMDS showing temporal trajectory of sewage microbiome",
       x = "NMDS1",
       y = "NMDS2")

p_time_trend

ggsave("NMDS_Temporal_Trajectory_with_PERMANOVA.svg",
       plot = p_time_trend, width = 9, height = 6, dpi = 300)



adonis_time <- adonis2(m_com ~ Time, data = pc, method = "bray", permutations = 999)

# Extract values
R2_time <- adonis_time$R2[1]
p_time <- adonis_time$`Pr(>F)`[1]
F_time <- adonis_time$F[1]

R2_time
p_time
F_time






