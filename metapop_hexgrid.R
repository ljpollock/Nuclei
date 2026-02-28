# =============================================================================
# Metapopulation Model on Hexagonal Grid
# Each hex cell = one habitat patch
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
# CREATE HEXAGONAL GRID
# =============================================================================

cat("\nCreating hexagonal grid...\n")

# Get extent from raster
rast_ext <- ext(warmdry)
bbox <- st_bbox(c(xmin = as.numeric(rast_ext[1]), 
                  xmax = as.numeric(rast_ext[2]), 
                  ymin = as.numeric(rast_ext[3]), 
                  ymax = as.numeric(rast_ext[4])),
                crs = st_crs(4326))

# Create study area polygon
study_area <- st_as_sfc(bbox)

# Create hex grid - adjust cellsize for desired resolution
# Smaller = more hexes, larger = fewer hexes
# ~20km hexes (roughly 0.2 degrees at this latitude)
hex_grid <- st_make_grid(study_area, cellsize = 0.2, square = FALSE)
hex_grid <- st_sf(patch_id = 1:length(hex_grid), geometry = hex_grid)

cat("Created", nrow(hex_grid), "hexagonal patches\n")

# =============================================================================
# EXTRACT CLIMATE VALUES FOR EACH HEX PATCH
# =============================================================================

cat("Extracting climate values for each patch...\n")

# Convert hex grid to terra vector
hex_vect <- vect(hex_grid)

# Extract mean climate values for each hex
climate_extract <- terra::extract(climate_stack, hex_vect, fun = mean, na.rm = TRUE)

# Combine with hex grid
hex_data <- hex_grid %>%
  st_drop_geometry() %>%
  bind_cols(climate_extract %>% select(-ID))

# Add centroids for plotting
centroids <- st_centroid(hex_grid)
coords <- st_coordinates(centroids)
hex_data$x <- coords[, 1]
hex_data$y <- coords[, 2]

# Remove patches with no climate data
hex_data <- hex_data %>%
  filter(!is.na(warmdry))

cat("Patches with climate data:", nrow(hex_data), "\n")

# Add geometry back for plotting
hex_sf <- hex_grid %>%
  filter(patch_id %in% hex_data$patch_id) %>%
  left_join(hex_data, by = "patch_id")

# =============================================================================
# SPECIES PARAMETERS
# =============================================================================

calc_colonization_climate <- function(warmdry, optimum, tolerance, max_col = 0.4) {
  max_col * exp(-((warmdry - optimum)^2) / (2 * tolerance^2))
}

calc_extinction_climate <- function(warmdry, optimum, tolerance, 
                                     min_ext = 0.05, max_ext = 0.6) {
  distance <- abs(warmdry - optimum) / tolerance
  min_ext + (max_ext - min_ext) * pmin(distance^2, 1)
}

species_params <- tibble(
  species = c("warm_adapted", "cool_adapted", "generalist"),
  optimum = c(0.7, 0.2, 0.4),
  tolerance = c(0.15, 0.15, 0.3),
  max_col = c(0.35, 0.35, 0.25)
)

# =============================================================================
# RUN METAPOPULATION MODEL ON HEX PATCHES
# =============================================================================

cat("\nRunning metapopulation model on hex patches...\n")

# Process each species
species_results <- list()

for (i in 1:nrow(species_params)) {
  sp <- species_params$species[i]
  opt <- species_params$optimum[i]
  tol <- species_params$tolerance[i]
  mc <- species_params$max_col[i]
  
  cat("  Processing:", sp, "\n")
  
  result <- hex_data %>%
    mutate(
      species = sp,
      
      # Colonization and extinction based on WarmDry
      colonization = calc_colonization_climate(warmdry, opt, tol, mc),
      extinction = calc_extinction_climate(warmdry, opt, tol),
      
      # Equilibrium
      p_equilibrium = calc_equilibrium(colonization, extinction),
      relaxation_time = calc_relaxation_time(colonization, extinction)
    )
  
  species_results[[sp]] <- result
}

all_species <- bind_rows(species_results)

# =============================================================================
# SIMULATE PRESENCE AND CLASSIFY
# =============================================================================

cat("Simulating presence and classifying patches...\n")
set.seed(42)

all_species <- all_species %>%
  mutate(
    # Simulate presence based on equilibrium (with some lag)
    p_historical = calc_equilibrium(
      calc_colonization_climate(pmax(0, warmdry - 0.1), 
                                 case_when(species == "warm_adapted" ~ 0.7,
                                           species == "cool_adapted" ~ 0.2,
                                           TRUE ~ 0.4),
                                 case_when(species == "warm_adapted" ~ 0.15,
                                           species == "cool_adapted" ~ 0.15,
                                           TRUE ~ 0.3)),
      calc_extinction_climate(pmax(0, warmdry - 0.1),
                               case_when(species == "warm_adapted" ~ 0.7,
                                         species == "cool_adapted" ~ 0.2,
                                         TRUE ~ 0.4),
                               case_when(species == "warm_adapted" ~ 0.15,
                                         species == "cool_adapted" ~ 0.15,
                                         TRUE ~ 0.3))
    ),
    present = rbinom(n(), 1, p_historical) == 1,
    
    # Classification
    state = classify_disequilibrium(colonization, extinction, present),
    is_nucleus = present & (p_equilibrium > 0.5)
  )

# =============================================================================
# SUMMARY
# =============================================================================

cat("\n=== Hex Patch Summary by Species ===\n")
all_species %>%
  group_by(species) %>%
  summarise(
    n_patches = n(),
    n_present = sum(present),
    n_nuclei = sum(is_nucleus),
    mean_p_eq = mean(p_equilibrium),
    n_extinction_debt = sum(state == "extinction_debt"),
    n_colonization_credit = sum(state == "colonization_credit"),
    .groups = "drop"
  ) %>%
  print()

# =============================================================================
# VISUALIZATIONS
# =============================================================================

cat("\nGenerating hex grid visualizations...\n")

# Join results back to sf for plotting
hex_warm <- hex_sf %>%
  left_join(
    filter(all_species, species == "warm_adapted") %>% 
      select(patch_id, p_equilibrium, present, state, is_nucleus),
    by = "patch_id"
  )

hex_cool <- hex_sf %>%
  left_join(
    filter(all_species, species == "cool_adapted") %>% 
      select(patch_id, p_equilibrium, present, state, is_nucleus),
    by = "patch_id"
  )

hex_gen <- hex_sf %>%
  left_join(
    filter(all_species, species == "generalist") %>% 
      select(patch_id, p_equilibrium, present, state, is_nucleus),
    by = "patch_id"
  )

# --- Plot 1: Climate on hex grid ---
p1 <- ggplot(hex_sf) +
  geom_sf(aes(fill = warmdry), color = NA) +
  scale_fill_viridis_c(option = "plasma", name = "WarmDry") +
  labs(
    title = "Hexagonal Habitat Patches",
    subtitle = paste(nrow(hex_data), "patches, colored by WarmDry climate index")
  ) +
  theme_minimal() +
  theme(axis.text = element_blank(), axis.ticks = element_blank())

print(p1)
ggsave("hex_climate.png", p1, width = 10, height = 8)

# --- Plot 2: Warm-adapted equilibrium ---
p2 <- ggplot(hex_warm) +
  geom_sf(aes(fill = p_equilibrium), color = NA) +
  scale_fill_gradient2(low = "gray90", mid = "lightyellow", high = "coral2",
                       midpoint = 0.5, name = "p*") +
  labs(
    title = "Warm-Adapted Species: Equilibrium Probability",
    subtitle = "Each hexagon = one habitat patch"
  ) +
  theme_minimal() +
  theme(axis.text = element_blank(), axis.ticks = element_blank())

print(p2)
ggsave("hex_warm_equilibrium.png", p2, width = 10, height = 8)

# --- Plot 3: Warm-adapted nuclei ---
p3 <- ggplot(hex_warm) +
  geom_sf(aes(fill = is_nucleus), color = "gray50", linewidth = 0.1) +
  scale_fill_manual(values = c("FALSE" = "gray90", "TRUE" = "coral2"),
                    name = "Nucleus", labels = c("No", "Yes")) +
  labs(
    title = "Warm-Adapted Species: Nuclei (Habitat Patches)",
    subtitle = "Red = occupied patches with favorable conditions"
  ) +
  theme_minimal() +
  theme(axis.text = element_blank(), axis.ticks = element_blank())

print(p3)
ggsave("hex_warm_nuclei.png", p3, width = 10, height = 8)

# --- Plot 4: Cool-adapted equilibrium ---
p4 <- ggplot(hex_cool) +
  geom_sf(aes(fill = p_equilibrium), color = NA) +
  scale_fill_gradient2(low = "gray90", mid = "lightyellow", high = "darkcyan",
                       midpoint = 0.5, name = "p*") +
  labs(
    title = "Cool-Adapted Species: Equilibrium Probability",
    subtitle = "Each hexagon = one habitat patch"
  ) +
  theme_minimal() +
  theme(axis.text = element_blank(), axis.ticks = element_blank())

print(p4)
ggsave("hex_cool_equilibrium.png", p4, width = 10, height = 8)

# --- Plot 5: Cool-adapted nuclei ---
p5 <- ggplot(hex_cool) +
  geom_sf(aes(fill = is_nucleus), color = "gray50", linewidth = 0.1) +
  scale_fill_manual(values = c("FALSE" = "gray90", "TRUE" = "darkcyan"),
                    name = "Nucleus", labels = c("No", "Yes")) +
  labs(
    title = "Cool-Adapted Species: Nuclei (Habitat Patches)",
    subtitle = "Teal = occupied patches with favorable conditions"
  ) +
  theme_minimal() +
  theme(axis.text = element_blank(), axis.ticks = element_blank())

print(p5)
ggsave("hex_cool_nuclei.png", p5, width = 10, height = 8)

# --- Plot 6: Disequilibrium states ---
p6 <- ggplot(hex_warm) +
  geom_sf(aes(fill = state), color = "gray70", linewidth = 0.05) +
  scale_fill_manual(values = c(
    "extinction_debt" = "red",
    "colonization_credit" = "green3",
    "stable_presence" = "blue",
    "stable_absence" = "gray85"
  ), name = "State") +
  labs(
    title = "Warm-Adapted Species: Disequilibrium States",
    subtitle = "Red = extinction debt, Green = colonization credit"
  ) +
  theme_minimal() +
  theme(axis.text = element_blank(), axis.ticks = element_blank())

print(p6)
ggsave("hex_warm_states.png", p6, width = 10, height = 8)

# --- Plot 7: All three species comparison ---
hex_all <- bind_rows(
  hex_warm %>% mutate(species = "Warm-adapted"),
  hex_cool %>% mutate(species = "Cool-adapted"),
  hex_gen %>% mutate(species = "Generalist")
)

p7 <- ggplot(hex_all) +
  geom_sf(aes(fill = is_nucleus), color = NA) +
  facet_wrap(~species) +
  scale_fill_manual(values = c("FALSE" = "gray90", "TRUE" = "forestgreen"),
                    name = "Nucleus") +
  labs(
    title = "Nuclei Comparison Across Species",
    subtitle = "Green = occupied patches with favorable conditions"
  ) +
  theme_minimal() +
  theme(axis.text = element_blank(), axis.ticks = element_blank())

print(p7)
ggsave("hex_all_species_nuclei.png", p7, width = 14, height = 5)

# =============================================================================
# SAVE RESULTS
# =============================================================================

cat("\nSaving results...\n")

# Save hex data
saveRDS(all_species, "metapop_hexgrid_results.rds")
cat("Results saved: metapop_hexgrid_results.rds\n")

# Save hex sf object for GIS
st_write(hex_sf, "hex_patches.gpkg", delete_dsn = TRUE)
cat("Hex grid saved: hex_patches.gpkg\n")

# Summary
summary_hex <- all_species %>%
  group_by(species) %>%
  summarise(
    n_patches = n(),
    n_present = sum(present),
    n_nuclei = sum(is_nucleus),
    pct_nuclei = 100 * mean(is_nucleus),
    mean_p_eq = mean(p_equilibrium),
    .groups = "drop"
  )

write.csv(summary_hex, "metapop_hexgrid_summary.csv", row.names = FALSE)
cat("Summary saved: metapop_hexgrid_summary.csv\n")

cat("\n=== Hex Grid Analysis Complete ===\n")
cat("
Output files:
- hex_climate.png
- hex_warm_equilibrium.png
- hex_warm_nuclei.png
- hex_cool_equilibrium.png
- hex_cool_nuclei.png
- hex_warm_states.png
- hex_all_species_nuclei.png
- metapop_hexgrid_results.rds
- hex_patches.gpkg (GIS file)
- metapop_hexgrid_summary.csv

Each hexagon represents one habitat patch.
Patch size: ~20km (0.2 degrees)
Total patches:", nrow(hex_data), "
")
