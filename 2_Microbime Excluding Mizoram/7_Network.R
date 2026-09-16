# Load required libraries
library(tidyverse)
library(igraph)
library(ggraph)
library(ggrepel)
library(viridis)
library(visNetwork)
library(htmlwidgets)
library(psych)   # For correlation p-values

# Load data
data <- read.csv("Season.csv", check.names = TRUE)

# Ensure unique column names
colnames(data) <- make.names(colnames(data), unique = TRUE)

# Filter based on "Year" column
data_pre <- data %>% filter(Year == "First_6_month_Pre_monsoon")
data_post <- data %>% filter(Year == "Last_6_month_Post_monsoon")

# Define a reusable function to build and save network plots
build_network <- function(data_subset, label_suffix, rho_cutoff) {
  
  metadata <- data_subset[, 1:4]
  bacteria_data <- data_subset[, 5:ncol(data_subset)]
  
  # Filter bacteria present in ≥10% of samples
  keep_cols <- colSums(bacteria_data > 0) >= nrow(bacteria_data) * 0.1
  bacteria_data_filtered <- bacteria_data[, keep_cols]
  
  # Compute Spearman correlation matrix
  cor_mat <- cor(bacteria_data_filtered, method = "spearman")
  
  # Compute p-values using psych::corr.test
  cor_p <- psych::corr.test(
    bacteria_data_filtered,
    method = "spearman",
    adjust = "none"
  )$p
  
  cor_p <- cor_p[
    rownames(cor_mat),
    colnames(cor_mat)
  ]  # Align names
  
  # Build adjacency matrix
  adjacency <- (abs(cor_mat) > rho_cutoff) & (cor_p < 0.05)
  diag(adjacency) <- 0
  
  # Create igraph object
  net <- graph_from_adjacency_matrix(
    adjacency,
    mode = "undirected",
    diag = FALSE
  )
  
  net <- simplify(net)
  
  net <- delete.vertices(
    net,
    degree(net) == 0
  )  # 🧹 Remove isolated nodes
  
  # Node attributes
  V(net)$degree <- degree(net)
  
  cl <- cluster_louvain(net)
  
  V(net)$cluster <- cl$membership
  
  V(net)$label <- V(net)$name
  
  V(net)$label_show <- V(net)$label # ⬅️ Show all labels
  
  # ------------------- Static plot (SVG) -------------------
  
  set.seed(42)
  
  p <- ggraph(net, layout = "fr") +
    
    geom_edge_link(
      aes(alpha = 0.5),
      color = "grey"
    ) +
    
    geom_node_point(
      aes(
        color = as.factor(cluster),
        size = degree
      )
    ) +
    
    geom_node_text(
      aes(label = label_show),
      repel = TRUE,
      size = 3,
      max.overlaps = Inf
    ) +
    
    scale_color_viridis_d(
      option = "plasma"
    ) +
    
    theme_void() +
    
    labs(
      title = paste(
        "Bacterial Co-occurrence Network -",
        label_suffix
      ),
      subtitle = "Only highly connected bacteria (degree > 10) are labeled"
    )
  
  
  ggsave(
    paste0(
      "bacteria_network_",
      label_suffix,
      ".svg"
    ),
    p,
    width = 15,
    height = 10,
    dpi = 300
  )
  
  
  # ------------------- Interactive HTML plot -------------------
  
  nodes <- data.frame(
    id = V(net)$name,
    label = V(net)$label,
    group = V(net)$cluster,
    value = V(net)$degree,
    font.size = 30
  )
  
  
  edges <- as_data_frame(
    net,
    what = "edges"
  )[, 1:2]
  
  
  colnames(edges) <- c(
    "from",
    "to"
  )
  
  
  vis <- visNetwork(
    nodes,
    edges,
    height = "100vh",
    width = "100%"
  ) %>%
    
    visOptions(
      highlightNearest = TRUE,
      nodesIdSelection = TRUE
    ) %>%
    
    visLegend() %>%
    
    visPhysics(
      stabilization = FALSE
    ) %>%
    
    visLayout(
      randomSeed = 123
    )
  
  
  saveWidget(
    vis,
    paste0(
      "bacteria_network_",
      label_suffix,
      ".html"
    ),
    selfcontained = TRUE
  )
}


# Run for both seasons

# Pre-monsoon: |rho| > 0.5
result_pre <- build_network(
  data_pre,
  "pre_monsoon",
  rho_cutoff = 0.5
)

# Post-monsoon: |rho| > 0.8
result_post <- build_network(
  data_post,
  "post_monsoon",
  rho_cutoff = 0.8
)