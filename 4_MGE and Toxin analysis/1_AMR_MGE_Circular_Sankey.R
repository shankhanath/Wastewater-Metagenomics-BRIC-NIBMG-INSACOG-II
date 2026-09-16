# Load required libraries
library(circlize)
library(dplyr)
library(readr)
library(htmltools)

# Load your data
data <- read_csv("AMR_MGE_Data.csv")

# Optional cleanup: replace underscores in ARG names for better readability
data$ARG <- gsub("_", "-", data$ARG)

# Helper function to color Bacteria red, MGE_prediction blue, others black
get_label_color <- function(sector_name, bacteria_list, mge_list) {
  if (sector_name %in% bacteria_list) {
    return("red")
  } else if (sector_name %in% mge_list) {
    return("blue")
  } else {
    return("black")
  }
}

# Define label groups for color mapping
bacteria_set <- unique(data$Bacteria)
mge_set <- unique(data$MGE_prediction)

# ==============================
# 1️⃣ Bacteria → ARG → MGE
# ==============================

# Create links for Bacteria → ARG and ARG → MGE
links1 <- data %>% count(Bacteria, ARG, name = "value") %>% rename(from = Bacteria, to = ARG)
links2 <- data %>% count(ARG, MGE_prediction, name = "value") %>% rename(from = ARG, to = MGE_prediction)
all_links1 <- bind_rows(links1, links2)

# Save as PNG
png("Chord_Bacteria_ARG_MGE.png", width = 2000, height = 2000, res = 300)
circos.clear()
circos.par(canvas.xlim = c(-1.5, 1.5), canvas.ylim = c(-1.5, 1.5))  # Prevent label cropping
chordDiagram(all_links1,
             transparency = 0.4,
             annotationTrack = "grid",
             preAllocateTracks = list(track.height = 0.12))

circos.trackPlotRegion(track.index = 1, panel.fun = function(x, y) {
  lab <- CELL_META$sector.index
  col <- get_label_color(lab, bacteria_set, mge_set)
  circos.text(CELL_META$xcenter, CELL_META$ylim[1], lab,
              facing = "clockwise", niceFacing = TRUE,
              adj = c(0, 0.5), cex = 0.75, col = col)
}, bg.border = NA)
dev.off()

# ==============================
# 2️⃣ Bacteria → AMR_category → MGE
# ==============================

# Create links for Bacteria → AMR_category and AMR_category → MGE
links3 <- data %>% count(Bacteria, AMR_category, name = "value") %>% rename(from = Bacteria, to = AMR_category)
links4 <- data %>% count(AMR_category, MGE_prediction, name = "value") %>% rename(from = AMR_category, to = MGE_prediction)
all_links2 <- bind_rows(links3, links4)

# Save as PNG
png("Chord_Bacteria_AMR_MGE.png", width = 2000, height = 2000, res = 300)
circos.clear()
circos.par(canvas.xlim = c(-1.5, 1.5), canvas.ylim = c(-1.5, 1.5))  # Prevent label cropping
chordDiagram(all_links2,
             transparency = 0.4,
             annotationTrack = "grid",
             preAllocateTracks = list(track.height = 0.12))

circos.trackPlotRegion(track.index = 1, panel.fun = function(x, y) {
  lab <- CELL_META$sector.index
  col <- get_label_color(lab, bacteria_set, mge_set)
  circos.text(CELL_META$xcenter, CELL_META$ylim[1], lab,
              facing = "clockwise", niceFacing = TRUE,
              adj = c(0, 0.5), cex = 0.75, col = col)
}, bg.border = NA)
dev.off()

# ==============================
# 🌐 Create HTML with both PNGs
# ==============================

html_page <- tags$html(
  tags$head(tags$title("AMR-MGE Circular Chord Diagrams")),
  tags$body(
    tags$h2("Chord Diagram 1: Bacteria → ARG → MGE_prediction"),
    tags$img(src = "Chord_Bacteria_ARG_MGE.png", style = "width:100%; max-width:1000px;"),
    tags$h2("Chord Diagram 2: Bacteria → AMR_category → MGE_prediction"),
    tags$img(src = "Chord_Bacteria_AMR_MGE.png", style = "width:100%; max-width:1000px;")
  )
)

save_html(html_page, "AMR_MGE_ChordDiagrams.html")
