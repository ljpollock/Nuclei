# =============================================================================
# Extract Climate Axes at Different Scales
# Two axes: Hardiness (temperature) and Soil Water Balance (moisture)
# Combined into WarmDry metric, scaled at 10km, 20km, 100km
# =============================================================================

library(terra)
library(dplyr)
library(ggplot2)
library(tidyr)

# Set working directory
setwd("/Users/lpollock/Dropbox/Vibes/Nuclei/CodeClimateScaling")

# =============================================================================
# LOAD CLIMATE RASTERS
# =============================================================================

cat("Loading climate rasters...\n")

# WarmDry metric (combined hardiness * inverted SWB)
warmdry <- rast("WarmDry.tif")
cat("WarmDry loaded:", dim(warmdry), "\n")

# Scaled z-values at different spatial scales
scaled_10km <- rast("ScaledZvals_10km.tif")
scaled_20km <- rast("ScaledZvals_20km.tif")
scaled_100km <- rast("ScaledZvals_100km.tif")

cat("Scaled rasters loaded:\n")
cat("  10km:", dim(scaled_10km), "\n")
cat("  20km:", dim(scaled_20km), "\n")
cat("  100km:", dim(scaled_100km), "\n")

# =============================================================================
# VISUALIZE CLIMATE AXES
# =============================================================================

# Color palette: Blue (cold/wet) -> Grey -> Coral (warm/dry)
pal <- colorRampPalette(c("darkcyan", "grey95", "coral2"))

# Plot all scales
png("../climate_axes_comparison.png", width = 1600, height = 1200, res = 150)
par(mfrow = c(2, 2), mar = c(3, 3, 3, 4))

plot(warmdry, col = pal(100), main = "WarmDry Index (Global)")
plot(scaled_10km, col = pal(100), main = "Scaled Z-values (10km window)")
plot(scaled_20km, col = pal(100), main = "Scaled Z-values (20km window)")
plot(scaled_100km, col = pal(100), main = "Scaled Z-values (100km window)")

dev.off()
cat("\nPlot saved: ../climate_axes_comparison.png\n")

# =============================================================================
# EXTRACT VALUES FOR ANALYSIS
# =============================================================================

# Stack all layers
climate_stack <- c(warmdry, scaled_10km, scaled_20km, scaled_100km)
names(climate_stack) <- c("warmdry_global", "scaled_10km", "scaled_20km", "scaled_100km")

# Convert to data frame with coordinates
cat("\nExtracting climate values to data frame...\n")
climate_df <- as.data.frame(climate_stack, xy = TRUE, na.rm = TRUE)
colnames(climate_df) <- c("x", "y", "warmdry_global", "scaled_10km", "scaled_20km", "scaled_100km")

cat("Extracted", nrow(climate_df), "cells with data\n")

# Summary statistics
cat("\n=== Climate Summary Statistics ===\n")
climate_df %>%
  select(-x, -y) %>%
  pivot_longer(everything(), names_to = "scale", values_to = "value") %>%
  group_by(scale) %>%
  summarise(
    min = min(value, na.rm = TRUE),
    q25 = quantile(value, 0.25, na.rm = TRUE),
    median = median(value, na.rm = TRUE),
    mean = mean(value, na.rm = TRUE),
    q75 = quantile(value, 0.75, na.rm = TRUE),
    max = max(value, na.rm = TRUE),
    sd = sd(value, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  print()

# =============================================================================
# IDENTIFY CLIMATE NUCLEI (locally extreme warm/dry)
# =============================================================================

# Nuclei = cells that are unusually warm/dry relative to their neighborhood
# High values (>0.8) at local scale but not necessarily globally extreme

climate_df <- climate_df %>%
  mutate(
    # Nuclei at different scales (top 20% locally)
    nucleus_10km = scaled_10km > 0.8,
    nucleus_20km = scaled_20km > 0.8,
    nucleus_100km = scaled_100km > 0.8,
    
    # Multi-scale nuclei (high at multiple scales)
    nucleus_multiscale = nucleus_10km & nucleus_20km
  )

cat("\n=== Climate Nuclei Summary ===\n")
cat("Nuclei at 10km scale:", sum(climate_df$nucleus_10km, na.rm = TRUE), 
    "(", round(100 * mean(climate_df$nucleus_10km, na.rm = TRUE), 1), "%)\n")
cat("Nuclei at 20km scale:", sum(climate_df$nucleus_20km, na.rm = TRUE),
    "(", round(100 * mean(climate_df$nucleus_20km, na.rm = TRUE), 1), "%)\n")
cat("Nuclei at 100km scale:", sum(climate_df$nucleus_100km, na.rm = TRUE),
    "(", round(100 * mean(climate_df$nucleus_100km, na.rm = TRUE), 1), "%)\n")
cat("Multi-scale nuclei:", sum(climate_df$nucleus_multiscale, na.rm = TRUE),
    "(", round(100 * mean(climate_df$nucleus_multiscale, na.rm = TRUE), 1), "%)\n")

# =============================================================================
# PLOT NUCLEI LOCATIONS
# =============================================================================

# Sample for plotting (full dataset may be too large)
set.seed(42)
plot_sample <- climate_df %>%
  sample_n(min(50000, nrow(climate_df)))

# Plot nuclei at 20km scale
p1 <- ggplot(plot_sample, aes(x = x, y = y)) +
  geom_point(aes(color = scaled_20km), size = 0.3, alpha = 0.7) +
  geom_point(data = filter(plot_sample, nucleus_20km), 
             color = "red", size = 0.5, alpha = 0.8) +
  scale_color_gradientn(colors = c("darkcyan", "grey90", "coral2"),
                        name = "Scaled\nWarmDry") +
  labs(
    title = "Climate Nuclei at 20km Scale",
    subtitle = "Red = locally extreme warm/dry (top 20%)",
    x = "Longitude", y = "Latitude"
  ) +
  theme_minimal() +
  coord_fixed()

print(p1)
ggsave("../climate_nuclei_20km.png", p1, width = 10, height = 8)
cat("\nPlot saved: ../climate_nuclei_20km.png\n")

# =============================================================================
# CORRELATION BETWEEN SCALES
# =============================================================================

cat("\n=== Correlation Between Scales ===\n")
cor_matrix <- climate_df %>%
  select(warmdry_global, scaled_10km, scaled_20km, scaled_100km) %>%
  cor(use = "complete.obs")
print(round(cor_matrix, 3))

# =============================================================================
# SAVE EXTRACTED DATA
# =============================================================================

# Save as RDS for use in metapopulation model
saveRDS(climate_df, "../climate_axes_extracted.rds")
cat("\nData saved: ../climate_axes_extracted.rds\n")

# Also save climate stack
writeRaster(climate_stack, "../climate_stack_allscales.tif", overwrite = TRUE)
cat("Raster stack saved: ../climate_stack_allscales.tif\n")

cat("\n=== Done ===\n")
cat("Climate axes extracted at 3 scales (10km, 20km, 100km)\n")
cat("Use climate_df or load '../climate_axes_extracted.rds' for analysis\n")
