# =============================================================================
# Multi-Scale Hexagonal Grid Metapopulation Model
# Hex grids at 10km, 20km, and 100km scales
# =============================================================================

library(terra)
library(dplyr)
library(tidyr)
library(ggplot2)
library(sf)

# Source the metapopulation model functions
source("metapop_model.R")

# =============================================================================
# LOAD CLIMATE RASTERS
# =============================================================================

cat("Loading climate rasters...\n")
setwd("/Users/lpollock/Dropbox/Vibes/Nuclei/CodeClimateScaling")

warmdry <- rast("WarmDry.tif")
scaled_10km <- rast("ScaledZvals_10km.tif")
scaled_20km <- rast("ScaledZvals_20km.tif")
scaled_100km <- rast("ScaledZvals_100km.tif")

# Stack all layers
climate_stack <- c(warmdry, scaled_10km, scaled_20km, scaled_100km)
names(climate_stack) <- c("warmdry", "scaled_10km", "scaled_20km", "scaled_100km")

setwd("/Users/lpollock/Dropbox/Vibes/Nuclei")

# =============================================================================
# CLIMATE RESPONSE FUNCTIONS
# =============================================================================

calc_colonization_climate <- function(warmdry, optimum, tolerance, max_col = 0.4) {
  max_col * exp(-((warmdry - optimum)^2) / (2 * tolerance^2))
}

calc_extinction_climate <- function(warmdry, optimum, tolerance, 
                                     min_ext = 0.05, max_ext = 0.6) {
  distance <- abs(warmdry - optimum) / tolerance
  min_ext + (max_ext - min_ext) * pmin(distance^2, 1)
}

# =============================================================================
# SPECIES PARAMETERS
# =============================================================================

species_params <- tibble(
  species = c("warm_adapted", "cool_adapted", "generalist"),
  optimum = c(0.7, 0.2, 0.4),
  tolerance = c(0.15, 0.15, 0.3),
  max_col = c(0.35, 0.35, 0.25)
)

# =============================================================================
# FUNCTION: Create hex grid and run metapop at a given scale
# =============================================================================

run_hexgrid_at_scale <- function(climate_stack, scale_name, cellsize_deg, 
                                  species_params, seed = 42) {
  
  cat("\n=== Processing scale:", scale_name, "(cellsize =", cellsize_deg, "deg) ===\n")
  
  # Get extent from raster
  rast_ext <- ext(climate_stack)
  bbox <- st_bbox(c(xmin = as.numeric(rast_ext[1]), 
                    xmax = as.numeric(rast_ext[2]), 
                    ymin = as.numeric(rast_ext[3]), 
                    ymax = as.numeric(rast_ext[4])),
                  crs = st_crs(4326))
  
  # Create study area polygon
  study_area <- st_as_sfc(bbox)
  
  # Create hex grid
  hex_grid <- st_make_grid(study_area, cellsize = cellsize_deg, square = FALSE)
  hex_grid <- st_sf(patch_id = 1:length(hex_grid), geometry = hex_grid)
  cat("  Created", nrow(hex_grid), "hexagonal patches\n")
  
  # Extract climate values
  hex_vect <- vect(hex_grid)
  climate_extract <- terra::extract(climate_stack, hex_vect, fun = mean, na.rm = TRUE)
  
  # Combine with hex grid
  hex_data <- hex_grid %>%
    st_drop_geometry() %>%
    bind_cols(climate_extract %>% select(-ID))
  
  # Add centroids
  centroids <- st_centroid(hex_grid)
  coords <- st_coordinates(centroids)
  hex_data$x <- coords[, 1]
  hex_data$y <- coords[, 2]
  
  # Remove patches with no data
  hex_data <- hex_data %>%
    filter(!is.na(warmdry))
  
  cat("  Patches with climate data:", nrow(hex_data), "\n")
  
  # Run metapop for each species
  set.seed(seed)
  species_results <- list()
  
  for (i in 1:nrow(species_params)) {
    sp <- species_params$species[i]
    opt <- species_params$optimum[i]
    tol <- species_params$tolerance[i]
    mc <- species_params$max_col[i]
    
    result <- hex_data %>%
      mutate(
        species = sp,
        scale = scale_name,
        
        # Colonization and extinction
        colonization = calc_colonization_climate(warmdry, opt, tol, mc),
        extinction = calc_extinction_climate(warmdry, opt, tol),
        
        # Equilibrium
        p_equilibrium = calc_equilibrium(colonization, extinction),
        relaxation_time = calc_relaxation_time(colonization, extinction),
        
        # Simulate presence
        p_historical = calc_equilibrium(
          calc_colonization_climate(pmax(0, warmdry - 0.1), opt, tol, mc),
          calc_extinction_climate(pmax(0, warmdry - 0.1), opt, tol)
        ),
        present = rbinom(n(), 1, p_historical) == 1,
        
        # Classification
        state = classify_disequilibrium(colonization, extinction, present),
        is_nucleus = present & (p_equilibrium > 0.5)
      )
    
    species_results[[sp]] <- result
  }
  
  all_species <- bind_rows(species_results)
  
  # Add geometry back for plotting
  hex_sf <- hex_grid %>%
    filter(patch_id %in% hex_data$patch_id) %>%
    left_join(hex_data %>% select(patch_id, warmdry, x, y), by = "patch_id")
  
  return(list(
    data = all_species,
    hex_sf = hex_sf,
    scale = scale_name,
    cellsize = cellsize_deg,
    n_patches = nrow(hex_data)
  ))
}

# =============================================================================
# RUN AT ALL SCALES
# =============================================================================

# Define scales (approximate degrees for km at ~37°N latitude)
# 10km ≈ 0.1 degrees
# 20km ≈ 0.2 degrees  
# 100km ≈ 1.0 degrees

scales <- list(
  list(name = "10km", cellsize = 0.1),
  list(name = "20km", cellsize = 0.2),
  list(name = "100km", cellsize = 1.0)
)

results_by_scale <- list()

for (s in scales) {
  results_by_scale[[s$name]] <- run_hexgrid_at_scale(
    climate_stack, 
    scale_name = s$name,
    cellsize_deg = s$cellsize,
    species_params = species_params
  )
}

# =============================================================================
# COMBINE AND SUMMARIZE
# =============================================================================

cat("\n=== Combining results across scales ===\n")

# Combine all data
all_data <- bind_rows(lapply(results_by_scale, function(x) x$data))

# Summary by scale and species
summary_multiscale <- all_data %>%
  group_by(scale, species) %>%
  summarise(
    n_patches = n(),
    n_present = sum(present, na.rm = TRUE),
    n_nuclei = sum(is_nucleus, na.rm = TRUE),
    pct_nuclei = 100 * mean(is_nucleus, na.rm = TRUE),
    mean_p_eq = mean(p_equilibrium, na.rm = TRUE),
    n_extinction_debt = sum(state == "extinction_debt", na.rm = TRUE),
    n_colonization_credit = sum(state == "colonization_credit", na.rm = TRUE),
    .groups = "drop"
  )

cat("\n=== Summary by Scale and Species ===\n")
print(summary_multiscale)

# =============================================================================
# VISUALIZATIONS
# =============================================================================

cat("\nGenerating visualizations...\n")

# --- Plot 1: Hex grids at different scales (climate) ---
library(gridExtra)

plot_list <- list()
for (s in names(results_by_scale)) {
  hex_sf <- results_by_scale[[s]]$hex_sf
  n_patches <- results_by_scale[[s]]$n_patches
  
  p <- ggplot(hex_sf) +
    geom_sf(aes(fill = warmdry), color = "gray50", linewidth = 0.1) +
    scale_fill_viridis_c(option = "plasma", name = "WarmDry", limits = c(0, 0.8)) +
    labs(title = paste0(s, " scale (", n_patches, " patches)")) +
    theme_minimal() +
    theme(axis.text = element_blank(), axis.ticks = element_blank(),
          legend.position = "none")
  
  plot_list[[s]] <- p
}

# Add legend from one plot
p_legend <- ggplot(results_by_scale[["20km"]]$hex_sf) +
  geom_sf(aes(fill = warmdry), color = NA) +
  scale_fill_viridis_c(option = "plasma", name = "WarmDry") +
  theme_minimal()

p1_combined <- grid.arrange(
  plot_list[["10km"]], plot_list[["20km"]], plot_list[["100km"]],
  ncol = 3,
  top = "Hexagonal Habitat Patches at Multiple Scales"
)
ggsave("hex_multiscale_climate.png", p1_combined, width = 15, height = 5)
cat("Saved: hex_multiscale_climate.png\n")

# --- Plot 2: Nuclei comparison by scale (warm-adapted) ---
warm_data <- filter(all_data, species == "warm_adapted")

plot_list_warm <- list()
for (s in names(results_by_scale)) {
  hex_sf <- results_by_scale[[s]]$hex_sf
  warm_scale <- filter(warm_data, scale == s)
  
  hex_warm <- hex_sf %>%
    left_join(warm_scale %>% select(patch_id, is_nucleus, p_equilibrium), 
              by = "patch_id")
  
  p <- ggplot(hex_warm) +
    geom_sf(aes(fill = is_nucleus), color = "gray60", linewidth = 0.1) +
    scale_fill_manual(values = c("FALSE" = "gray90", "TRUE" = "coral2"),
                      na.value = "white") +
    labs(title = paste0(s, " (", sum(warm_scale$is_nucleus, na.rm = TRUE), " nuclei)")) +
    theme_minimal() +
    theme(axis.text = element_blank(), axis.ticks = element_blank(),
          legend.position = "none")
  
  plot_list_warm[[s]] <- p
}

p2_combined <- grid.arrange(
  plot_list_warm[["10km"]], plot_list_warm[["20km"]], plot_list_warm[["100km"]],
  ncol = 3,
  top = "Warm-Adapted Species: Nuclei at Multiple Scales"
)
ggsave("hex_multiscale_warm_nuclei.png", p2_combined, width = 15, height = 5)
cat("Saved: hex_multiscale_warm_nuclei.png\n")

# --- Plot 3: Nuclei comparison by scale (cool-adapted) ---
cool_data <- filter(all_data, species == "cool_adapted")

plot_list_cool <- list()
for (s in names(results_by_scale)) {
  hex_sf <- results_by_scale[[s]]$hex_sf
  cool_scale <- filter(cool_data, scale == s)
  
  hex_cool <- hex_sf %>%
    left_join(cool_scale %>% select(patch_id, is_nucleus, p_equilibrium), 
              by = "patch_id")
  
  p <- ggplot(hex_cool) +
    geom_sf(aes(fill = is_nucleus), color = "gray60", linewidth = 0.1) +
    scale_fill_manual(values = c("FALSE" = "gray90", "TRUE" = "darkcyan"),
                      na.value = "white") +
    labs(title = paste0(s, " (", sum(cool_scale$is_nucleus, na.rm = TRUE), " nuclei)")) +
    theme_minimal() +
    theme(axis.text = element_blank(), axis.ticks = element_blank(),
          legend.position = "none")
  
  plot_list_cool[[s]] <- p
}

p3_combined <- grid.arrange(
  plot_list_cool[["10km"]], plot_list_cool[["20km"]], plot_list_cool[["100km"]],
  ncol = 3,
  top = "Cool-Adapted Species: Nuclei at Multiple Scales"
)
ggsave("hex_multiscale_cool_nuclei.png", p3_combined, width = 15, height = 5)
cat("Saved: hex_multiscale_cool_nuclei.png\n")

# --- Plot 4: Bar chart comparing scales ---
p4 <- ggplot(summary_multiscale, aes(x = scale, y = n_nuclei, fill = species)) +
  geom_col(position = "dodge") +
  labs(
    title = "Number of Nuclei by Patch Scale",
    subtitle = "Larger patches = fewer but larger habitat units",
    x = "Patch Scale",
    y = "Number of Nuclei",
    fill = "Species"
  ) +
  theme_minimal() +
  scale_fill_manual(values = c("warm_adapted" = "coral2",
                                "cool_adapted" = "darkcyan",
                                "generalist" = "purple"))

print(p4)
ggsave("hex_multiscale_nuclei_barplot.png", p4, width = 10, height = 6)
cat("Saved: hex_multiscale_nuclei_barplot.png\n")

# --- Plot 5: Percent nuclei by scale ---
p5 <- ggplot(summary_multiscale, aes(x = scale, y = pct_nuclei, fill = species)) +
  geom_col(position = "dodge") +
  labs(
    title = "Percent of Patches that are Nuclei",
    subtitle = "What proportion of habitat patches are favorable?",
    x = "Patch Scale",
    y = "Percent Nuclei",
    fill = "Species"
  ) +
  theme_minimal() +
  scale_fill_manual(values = c("warm_adapted" = "coral2",
                                "cool_adapted" = "darkcyan",
                                "generalist" = "purple"))

print(p5)
ggsave("hex_multiscale_pct_nuclei.png", p5, width = 10, height = 6)
cat("Saved: hex_multiscale_pct_nuclei.png\n")

# --- Plot 6: Equilibrium by scale ---
p6 <- ggplot(all_data, aes(x = scale, y = p_equilibrium, fill = species)) +
  geom_boxplot(alpha = 0.7, outlier.size = 0.5) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "gray40") +
  labs(
    title = "Equilibrium Probability Distribution by Scale",
    x = "Patch Scale",
    y = "Equilibrium Probability p*",
    fill = "Species"
  ) +
  theme_minimal() +
  scale_fill_manual(values = c("warm_adapted" = "coral2",
                                "cool_adapted" = "darkcyan",
                                "generalist" = "purple"))

print(p6)
ggsave("hex_multiscale_equilibrium_boxplot.png", p6, width = 10, height = 6)
cat("Saved: hex_multiscale_equilibrium_boxplot.png\n")

# =============================================================================
# SAVE RESULTS
# =============================================================================

cat("\nSaving results...\n")

# Save combined data
saveRDS(all_data, "metapop_hexgrid_multiscale_results.rds")
cat("Results saved: metapop_hexgrid_multiscale_results.rds\n")

# Save hex grids as geopackages
for (s in names(results_by_scale)) {
  hex_sf <- results_by_scale[[s]]$hex_sf
  filename <- paste0("hex_patches_", s, ".gpkg")
  st_write(hex_sf, filename, delete_dsn = TRUE, quiet = TRUE)
  cat("Hex grid saved:", filename, "\n")
}

# Save summary
write.csv(summary_multiscale, "metapop_hexgrid_multiscale_summary.csv", row.names = FALSE)
cat("Summary saved: metapop_hexgrid_multiscale_summary.csv\n")

# Print final summary
cat("\n=== Multi-Scale Hex Grid Analysis Complete ===\n")
cat("\nPatch counts by scale:\n")
for (s in names(results_by_scale)) {
  cat("  ", s, ":", results_by_scale[[s]]$n_patches, "patches\n")
}

cat("\nOutput files:\n")
cat("- hex_multiscale_climate.png\n")
cat("- hex_multiscale_warm_nuclei.png\n")
cat("- hex_multiscale_cool_nuclei.png\n")
cat("- hex_multiscale_nuclei_barplot.png\n")
cat("- hex_multiscale_pct_nuclei.png\n")
cat("- hex_multiscale_equilibrium_boxplot.png\n")
cat("- hex_patches_10km.gpkg\n")
cat("- hex_patches_20km.gpkg\n")
cat("- hex_patches_100km.gpkg\n")
cat("- metapop_hexgrid_multiscale_results.rds\n")
cat("- metapop_hexgrid_multiscale_summary.csv\n")
