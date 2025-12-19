# ================================
# Step 1: Load Required Libraries
# ================================
library(tidyverse)    # For data manipulation (dplyr, tidyr, ggplot2)
library(ggradar)      # For radar chart using ggplot2
library(scales)       # For percent format
library(tibble)       # For rownames_to_column()
library(patchwork)    # For combining multiple ggplots (faceting manually)

# ================================
# Step 2: Read and Inspect Data
# ================================
# Replace the path with your actual file location if necessary
data <- read.csv("directions.csv")

# Optional: View first few rows
head(data)
# ========================================
# Step 3: Prepare Directional Order Factor
# ========================================
# Set the compass directions in logical plotting order
direction_order <- c("North", "Northeast", "East", "Southeast", 
                     "South", "Southwest", "West", "Northwest")

# Convert to ordered factor for correct axis layout
data$Direction <- factor(data$Direction, levels = direction_order)

# ==============================================
# Step 4: Calculate Proportion of New Records per Direction within Each Order
# ==============================================
prop_data <- data %>%
  group_by(Order, Direction) %>%
  summarise(count = sum(New_record_counts), .groups = "drop") %>%
  group_by(Order) %>%
  mutate(prop = count / sum(count)) %>%
  ungroup()

# ========================================
# Step 5: Reshape Data to Wide Format for ggradar
# ========================================
# Convert to wide format, then scale to percentages (0–100)
radar_data <- prop_data %>%
  dplyr::select(Order, Direction, prop) %>%
  pivot_wider(names_from = Direction, values_from = prop, values_fill = 0) %>%
  mutate(across(where(is.numeric), ~ . * 100)) %>%
  rename(group = Order)  # ggradar requires the grouping column to be named "group"

# ===============================
# Step 6: Define Color Mapping for Each Order
# ===============================
color_map <- c(
  "Chiroptera"    = "#00bfc4",
  "Rodentia"      = "#be84db",
  "Eulipotyphla"  = "#f8766d",
  "Primates"      = "#7ad151",
  "Carnivora"     = "#f1b722",
  "Artiodactyla"  = "#619cff"
)

# ===================================================
# Step 7: Plot All Orders in a Single Radar Chart
# ===================================================
# Corrected single radar chart plotting
ggradar(
  radar_data,
  grid.min = 0, grid.mid = 50, grid.max = 100,
  values.radar = c("0%", "50%", "100%"),
  group.line.width = 1.2,
  group.point.size = 2.5,
  background.circle.colour = "white",
  gridline.mid.colour = "grey80",
  legend.position = "right",
  # Only use group.colours and make it semi-transparent
  group.colours = scales::alpha(color_map[radar_data$group], 0.7)
)

# ====================================================
# Step 8: Create Faceted Radar Charts (One per Order)
# ====================================================
# Split data by group (Order) and create radar chart for each

facet_plots <- radar_data %>%
  split(.$group) %>%
  lapply(function(order_data) {
    ggradar(order_data,
            grid.min = 0, grid.mid = 50, grid.max = 100,
            values.radar = c("0%", "50%", "100%"),
            group.line.width = 1.2,
            group.point.size = 2.5,
            background.circle.colour = "white",
            gridline.mid.colour = "grey80",
            legend.position = "none",
            #group.colours = scales::alpha(color_map[order_data$group], 0.7)) +
      group.colours = scales::alpha(color_map[order_data$group], 0.5)) +   # Transparent fill
      ggtitle(order_data$group[1]) +
      theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 12))
  })

# Combine the faceted radar charts using patchwork layout
wrap_plots(facet_plots, ncol = 3)


library(patchwork)

# Faceted radar charts with adjusted title size and alpha fill
facet_plots <- radar_data %>%
  split(.$group) %>%
  lapply(function(order_data) {
    ggradar(order_data,
            grid.min = 0, grid.mid = 50, grid.max = 100,
            values.radar = c("0%", "50%", "100%"),
            group.line.width = 1.2,
            group.point.size = 2.5,
            background.circle.colour = "white",
            gridline.mid.colour = "grey80",
            legend.position = "none",
            group.colours = scales::alpha(color_map[order_data$group], 0.5)) +   # Transparent fill
      ggtitle(order_data$group[1]) +
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold", size = 12)  # Smaller font
      )
  })

# Combine the plots
wrap_plots(facet_plots, ncol = 3)
