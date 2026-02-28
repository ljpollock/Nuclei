# =============================================================================
# Multi-Scale Hexagonal Grid with Future Climate Projections
# Combines hex patches at 10km, 20km, 100km with 2011-2040 climate scenarios
# =============================================================================

library(terra)
library(dplyr)
library(tidyr)
library(ggplot2)
library(sf)

# Source the metapopulation model functions
source("metapop_model.R")

# =============================================================================
# LOAD CLIMATE RASTERS (CURRENT AND FUTURE)
# =============================================================================

cat("Loading climate rasters...\n")
setwd("/Users/lpollock/Dropbox/Vibes/Nuclei/CodeClimateScaling")

# Current climate
warmdry_current <- rast("WarmDry.tif")
scaled_10km <- rast("ScaledZvals_10km.tif")
scaled_20km <- rast("ScaledZvals_20km.tif")
scaled_100km <- rast("ScaledZvals_100km.tif")

# Future climate projection (2011-2040)
future_temp <- rast("CHELSA_bio10_2011-2040_mpi-esm1-2-hr_ssp126_V.2.1.tif")
cat("Future temp raster loaded\n")

# Process future climate to match current
future_temp <- crop(future_temp, warmdry_current)
future_temp <- resample(future_temp, warmdry_current, method = "bilinear")

# Convert to Celsius and scale
future_temp_c <- future_temp / 10
temp_min <- global(future_temp_c, "min", na.rm = TRUE)[1,1]
temp_max <- global(future_temp_c, "max", na.rm = TRUE)[1,1]
future_temp_scaled <- (future_temp_c - temp_min) / (temp_max - temp_min)

# Estimate future WarmDry
warmdry_future <- warmdry_current + 0.1 * (future_temp_scaled - 0.5)
warmdry_future <- clamp(warmdry_future, lower = 0, upper = 1)

# Stack current and future
climate_stack <- c(warmdry_current, warmdry_future, scaled_10km, scaled_20km, scaled_100km)
names(climate_stack) <- c("warmdry_current", "warmdry_future", "scaled_10km", "scaled_20km", "scaled_100km")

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
# FUNCTION: Create hex grid with current + future climate
# =============================================================================

run_hexgrid_future <- function(climate_stack, scale_name, cellsize_deg, 
                                species_params, seed = 42) {
  
  cat("\n=== Processing scale:", scale_name, "(cellsize =", cellsize_deg, "deg) ===\n")
  
  # Get extent from raster
  rast_ext <- ext(climate_stack)
  bbox <- st_bbox(c(xmin = as.numeric(rast_ext[1]), 
                    xmax = as.numeric(rast_ext[2]), 
                    ymin = as.numeric(rast_ext[3]), 
                    ymax = as.numeric(rast_ext[4])),
                  crs = st_crs(4326))
  
  # Create hex grid
  study_area <- st_as_sfc(bbox)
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
    filter(!is.na(warmdry_current))
  
  cat("  Patches with climate data:", nrow(hex_data), "\n")
  
  # Calculate climate change
  hex_data <- hex_data %>%
    mutate(
      climate_change = warmdry_future - warmdry_current
    )
  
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
        
        # CURRENT: Colonization and extinction
        col_current = calc_colonization_climate(warmdry_current, opt, tol, mc),
        ext_current = calc_extinction_climate(warmdry_current, opt, tol),
        p_eq_current = calc_equilibrium(col_current, ext_current),
        
        # FUTURE: Colonization and extinction (2011-2040)
        col_future = calc_colonization_climate(warmdry_future, opt, tol, mc),
        ext_future = calc_extinction_climate(warmdry_future, opt, tol),
        p_eq_future = calc_equilibrium(col_future, ext_future),
        
        # Change in equilibrium
        p_eq_change = p_eq_future - p_eq_current,
        
        # Simulate current presence (based on historical)
        p_historical = calc_equilibrium(
          calc_colonization_climate(pmax(0, warmdry_current - 0.1), opt, tol, mc),
          calc_extinction_climate(pmax(0, warmdry_current - 0.1), opt, tol)
        ),
        present = rbinom(n(), 1, p_historical) == 1,
        
        # CURRENT classification
        state_current = classify_disequilibrium(col_current, ext_current, present),
        nucleus_current = present & (p_eq_current > 0.5),
        
        # FUTURE classification
        state_future = classify_disequilibrium(col_future, ext_future, present),
        nucleus_future = present & (p_eq_future > 0.5),
        
        # CLIMATE CHANGE NUCLEI
        # Present + favorable now + improving in future
        nucleus_cc = present & (p_eq_current > 0.5) & (p_eq_future > p_eq_current),
        
        # EXPANSION NUCLEI: strongly improving
        nucleus_expansion = present & (p_eq_current > 0.5) & (p_eq_change > 0.1),
        
        # AT-RISK: present + favorable now + declining
        at_risk = present & (p_eq_current > 0.5) & (p_eq_change < -0.1),
        
        # Trajectory
        trajectory = case_when(
          p_eq_current < 0.5 & p_eq_future >= 0.5 ~ "improving",
          p_eq_current >= 0.5 & p_eq_future < 0.5 ~ "declining",
          p_eq_current >= 0.5 & p_eq_future >= 0.5 ~ "stable_favorable",
          TRUE ~ "stable_unfavorable"
        )
      )
    
    species_results[[sp]] <- result
  }
  
  all_species <- bind_rows(species_results)
  
  # Add geometry back
  hex_sf <- hex_grid %>%
    filter(patch_id %in% hex_data$patch_id) %>%
    left_join(hex_data %>% select(patch_id, warmdry_current, warmdry_future, 
                                   climate_change, x, y), by = "patch_id")
  
  return(list(
    data = all_species,
    hex_sf = hex_sf,
    scale = scale_name,
    n_patches = nrow(hex_data)
  ))
}

# =============================================================================
# RUN AT ALL SCALES
# =============================================================================

scales <- list(
  list(name = "10km", cellsize = 0.1),
  list(name = "20km", cellsize = 0.2),
  list(name = "100km", cellsize = 1.0)
)

results_by_scale <- list()

for (s in scales) {
  results_by_scale[[s$name]] <- run_hexgrid_future(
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

all_data <- bind_rows(lapply(results_by_scale, function(x) x$data))

# Summary by scale and species
summary_future <- all_data %>%
  group_by(scale, species) %>%
  summarise(
    n_patches = n(),
    n_present = sum(present, na.rm = TRUE),
    
    # Current nuclei
    n_nucleus_current = sum(nucleus_current, na.rm = TRUE),
    mean_p_eq_current = mean(p_eq_current, na.rm = TRUE),
    
    # Future nuclei
    n_nucleus_future = sum(nucleus_future, na.rm = TRUE),
    mean_p_eq_future = mean(p_eq_future, na.rm = TRUE),
    
    # Climate change metrics
    n_nucleus_cc = sum(nucleus_cc, na.rm = TRUE),
    n_expansion = sum(nucleus_expansion, na.rm = TRUE),
    n_at_risk = sum(at_risk, na.rm = TRUE),
    mean_p_eq_change = mean(p_eq_change, na.rm = TRUE),
    
    # Trajectories
    n_improving = sum(trajectory == "improving", na.rm = TRUE),
    n_declining = sum(trajectory == "declining", na.rm = TRUE),
    
    .groups = "drop"
  )

cat("\n=== Summary by Scale and Species ===\n")
print(summary_future)

# =============================================================================
# VISUALIZATIONS
# =============================================================================

cat("\nGenerating visualizations...\n")
library(gridExtra)

# --- Plot 1: Climate change on hex grids ---
plot_list_cc <- list()
for (s in names(results_by_scale)) {
  hex_sf <- results_by_scale[[s]]$hex_sf
  
  p <- ggplot(hex_sf) +
    geom_sf(aes(fill = climate_change), color = "gray50", linewidth = 0.1) +
    scale_fill_gradient2(low = "blue", mid = "white", high = "red",
                         midpoint = 0, name = "Change",
                         limits = c(-0.05, 0.05)) +
    labs(title = paste0(s, " scale")) +
    theme_minimal() +
    theme(axis.text = element_blank(), axis.ticks = element_blank(),
          legend.position = "none")
  
  plot_list_cc[[s]] <- p
}

p1_combined <- grid.arrange(
  plot_list_cc[["10km"]], plot_list_cc[["20km"]], plot_list_cc[["100km"]],
  ncol = 3,
  top = "Climate Change (WarmDry Future - Current) by Patch Scale"
)
ggsave("hex_future_climate_change.png", p1_combined, width = 15, height = 5)
cat("Saved: hex_future_climate_change.png\n")

# --- Plot 2: Climate change nuclei (warm-adapted) ---
warm_data <- filter(all_data, species == "warm_adapted")

plot_list_warm_cc <- list()
for (s in names(results_by_scale)) {
  hex_sf <- results_by_scale[[s]]$hex_sf
  warm_scale <- filter(warm_data, scale == s)
  
  hex_warm <- hex_sf %>%
    left_join(warm_scale %>% select(patch_id, nucleus_cc, p_eq_change), 
              by = "patch_id")
  
  n_cc <- sum(warm_scale$nucleus_cc, na.rm = TRUE)
  
  p <- ggplot(hex_warm) +
    geom_sf(aes(fill = nucleus_cc), color = "gray60", linewidth = 0.1) +
    scale_fill_manual(values = c("FALSE" = "gray90", "TRUE" = "darkgreen"),
                      na.value = "white") +
    labs(title = paste0(s, " (", n_cc, " CC nuclei)")) +
    theme_minimal() +
    theme(axis.text = element_blank(), axis.ticks = element_blank(),
          legend.position = "none")
  
  plot_list_warm_cc[[s]] <- p
}

p2_combined <- grid.arrange(
  plot_list_warm_cc[["10km"]], plot_list_warm_cc[["20km"]], plot_list_warm_cc[["100km"]],
  ncol = 3,
  top = "Warm-Adapted: Climate Change Nuclei (present + favorable + improving)"
)
ggsave("hex_future_warm_cc_nuclei.png", p2_combined, width = 15, height = 5)
cat("Saved: hex_future_warm_cc_nuclei.png\n")

# --- Plot 3: At-risk populations (cool-adapted) ---
cool_data <- filter(all_data, species == "cool_adapted")

plot_list_cool_risk <- list()
for (s in names(results_by_scale)) {
  hex_sf <- results_by_scale[[s]]$hex_sf
  cool_scale <- filter(cool_data, scale == s)
  
  hex_cool <- hex_sf %>%
    left_join(cool_scale %>% select(patch_id, at_risk, p_eq_change), 
              by = "patch_id")
  
  n_risk <- sum(cool_scale$at_risk, na.rm = TRUE)
  
  p <- ggplot(hex_cool) +
    geom_sf(aes(fill = at_risk), color = "gray60", linewidth = 0.1) +
    scale_fill_manual(values = c("FALSE" = "gray90", "TRUE" = "red3"),
                      na.value = "white") +
    labs(title = paste0(s, " (", n_risk, " at-risk)")) +
    theme_minimal() +
    theme(axis.text = element_blank(), axis.ticks = element_blank(),
          legend.position = "none")
  
  plot_list_cool_risk[[s]] <- p
}

p3_combined <- grid.arrange(
  plot_list_cool_risk[["10km"]], plot_list_cool_risk[["20km"]], plot_list_cool_risk[["100km"]],
  ncol = 3,
  top = "Cool-Adapted: At-Risk Populations (present + favorable now + declining)"
)
ggsave("hex_future_cool_at_risk.png", p3_combined, width = 15, height = 5)
cat("Saved: hex_future_cool_at_risk.png\n")

# --- Plot 4: Trajectory maps ---
plot_list_traj <- list()
for (s in names(results_by_scale)) {
  hex_sf <- results_by_scale[[s]]$hex_sf
  cool_scale <- filter(cool_data, scale == s)
  
  hex_traj <- hex_sf %>%
    left_join(cool_scale %>% select(patch_id, trajectory), by = "patch_id")
  
  p <- ggplot(hex_traj) +
    geom_sf(aes(fill = trajectory), color = "gray60", linewidth = 0.1) +
    scale_fill_manual(values = c(
      "improving" = "green3",
      "declining" = "red3",
      "stable_favorable" = "blue",
      "stable_unfavorable" = "gray80"
    ), na.value = "white") +
    labs(title = s) +
    theme_minimal() +
    theme(axis.text = element_blank(), axis.ticks = element_blank(),
          legend.position = "none")
  
  plot_list_traj[[s]] <- p
}

p4_combined <- grid.arrange(
  plot_list_traj[["10km"]], plot_list_traj[["20km"]], plot_list_traj[["100km"]],
  ncol = 3,
  top = "Cool-Adapted: Climate Trajectory by Patch"
)
ggsave("hex_future_cool_trajectory.png", p4_combined, width = 15, height = 5)
cat("Saved: hex_future_cool_trajectory.png\n")

# --- Plot 5: Bar chart - nuclei types by scale ---
nuclei_summary <- summary_future %>%
  select(scale, species, n_nucleus_current, n_nucleus_future, n_nucleus_cc, n_at_risk) %>%
  pivot_longer(cols = starts_with("n_"), names_to = "type", values_to = "count") %>%
  mutate(type = gsub("n_", "", type))

p5 <- ggplot(filter(nuclei_summary, species == "cool_adapted"), 
             aes(x = scale, y = count, fill = type)) +
  geom_col(position = "dodge") +
  labs(
    title = "Cool-Adapted Species: Nuclei Types by Scale",
    subtitle = "Current vs Future vs Climate Change nuclei",
    x = "Patch Scale",
    y = "Number of Patches",
    fill = "Type"
  ) +
  theme_minimal() +
  scale_fill_manual(values = c("nucleus_current" = "blue",
                                "nucleus_future" = "purple",
                                "nucleus_cc" = "green3",
                                "at_risk" = "red"))

print(p5)
ggsave("hex_future_nuclei_types_cool.png", p5, width = 10, height = 6)
cat("Saved: hex_future_nuclei_types_cool.png\n")

# --- Plot 6: Current vs Future equilibrium ---
p6 <- ggplot(all_data, aes(x = p_eq_current, y = p_eq_future, color = species)) +
  geom_point(alpha = 0.3, size = 1) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray40") +
  facet_wrap(~scale) +
  labs(
    title = "Current vs Future Equilibrium by Patch Scale",
    subtitle = "Points above diagonal = improving conditions",
    x = "Current p*",
    y = "Future p* (2011-2040)",
    color = "Species"
  ) +
  theme_minimal() +
  coord_fixed() +
  scale_color_manual(values = c("warm_adapted" = "coral2",
                                 "cool_adapted" = "darkcyan",
                                 "generalist" = "purple"))

print(p6)
ggsave("hex_future_current_vs_future.png", p6, width = 12, height = 5)
cat("Saved: hex_future_current_vs_future.png\n")

# =============================================================================
# SAVE RESULTS
# =============================================================================

cat("\nSaving results...\n")

saveRDS(all_data, "metapop_hexgrid_future_results.rds")
cat("Results saved: metapop_hexgrid_future_results.rds\n")

write.csv(summary_future, "metapop_hexgrid_future_summary.csv", row.names = FALSE)
cat("Summary saved: metapop_hexgrid_future_summary.csv\n")

# Save hex grids with future data
for (s in names(results_by_scale)) {
  hex_sf <- results_by_scale[[s]]$hex_sf
  filename <- paste0("hex_patches_future_", s, ".gpkg")
  st_write(hex_sf, filename, delete_dsn = TRUE, quiet = TRUE)
  cat("Hex grid saved:", filename, "\n")
}

cat("\n=== Multi-Scale Hex Grid with Future Climate Complete ===\n")
cat("\nOutput files:\n")
cat("- hex_future_climate_change.png\n")
cat("- hex_future_warm_cc_nuclei.png\n")
cat("- hex_future_cool_at_risk.png\n")
cat("- hex_future_cool_trajectory.png\n")
cat("- hex_future_nuclei_types_cool.png\n")
cat("- hex_future_current_vs_future.png\n")
cat("- hex_patches_future_10km.gpkg\n")
cat("- hex_patches_future_20km.gpkg\n")
cat("- hex_patches_future_100km.gpkg\n")
cat("- metapop_hexgrid_future_results.rds\n")
cat("- metapop_hexgrid_future_summary.csv\n")

cat("\nKey metrics:\n")
print(summary_future %>% select(scale, species, n_nucleus_current, n_nucleus_future, 
                                 n_nucleus_cc, n_at_risk, mean_p_eq_change))
