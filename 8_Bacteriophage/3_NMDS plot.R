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
data.scores$Sample = pc$Bin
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


