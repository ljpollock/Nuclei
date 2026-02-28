# =============================================================================
# Metapopulation Model with Future Climate Projections
# Extends current model to include 2011-2040 climate scenarios
# =============================================================================

library(terra)
library(dplyr)
library(tidyr)
library(ggplot2)

# Source the metapopulation model functions
source("metapop_model.R")

# =============================================================================
# LOAD CURRENT CLIMATE DATA
# =============================================================================

cat("Loading current climate data...\n")
climate_df <- readRDS("climate_axes_extracted.rds")
cat("Loaded", nrow(climate_df), "cells\n")

# =============================================================================
# LOAD AND PROCESS FUTURE CLIMATE PROJECTION
# =============================================================================

cat("\nProcessing future climate projection (2011-2040, SSP126)...\n")

setwd("/Users/lpollock/Dropbox/Vibes/Nuclei/CodeClimateScaling")

# Load future temperature projection (bio10 = mean temp of warmest quarter)
future_temp <- rast("CHELSA_bio10_2011-2040_mpi-esm1-2-hr_ssp126_V.2.1.tif")
cat("Future temp raster loaded:", dim(future_temp), "\n")

# Load current WarmDry for reference
warmdry_current <- rast("WarmDry.tif")

# Crop future to match current extent
future_temp <- crop(future_temp, warmdry_current)
future_temp <- resample(future_temp, warmdry_current, method = "bilinear")

# Calculate temperature change (future - current baseline)
# bio10 is in 0.1°C units, so divide by 10
future_temp_c <- future_temp / 10

# For the WarmDry metric, we need to estimate how it changes
# Assume: warming increases WarmDry proportionally
# Scale future temp to 0-1 range matching current WarmDry

# Get current hardiness (proxy from WarmDry)
# Estimate future WarmDry by scaling current based on temperature change
# Simple approach: add scaled temperature anomaly to current WarmDry

# Calculate temperature anomaly relative to current
# Use the future temp directly scaled to 0-1 as a proxy
temp_min <- global(future_temp_c, "min", na.rm = TRUE)[1,1]
temp_max <- global(future_temp_c, "max", na.rm = TRUE)[1,1]
future_temp_scaled <- (future_temp_c - temp_min) / (temp_max - temp_min)

# Combine with current WarmDry to estimate future WarmDry
# Future = Current + 0.1 * (warming signal)
# This assumes moderate warming shifts the WarmDry index
warmdry_future <- warmdry_current + 0.1 * (future_temp_scaled - 0.5)
warmdry_future <- clamp(warmdry_future, lower = 0, upper = 1)

# Extract future values at same locations
cat("Extracting future climate values...\n")

# Create points from current data
pts <- vect(climate_df, geom = c("x", "y"), crs = crs(warmdry_future))

# Extract future WarmDry (use terra::extract explicitly)
future_vals <- terra::extract(warmdry_future, pts)
climate_df$warmdry_future <- future_vals[, 2]

# Calculate climate change magnitude
climate_df <- climate_df %>%
  mutate(
    climate_change = warmdry_future - warmdry_global,
    warming_category = case_when(
      climate_change > 0.05 ~ "warming",
      climate_change < -0.05 ~ "cooling",
      TRUE ~ "stable"
    )
  )

cat("\n=== Climate Change Summary ===\n")
cat("Mean WarmDry change:", round(mean(climate_df$climate_change, na.rm = TRUE), 4), "\n")
table(climate_df$warming_category)

setwd("/Users/lpollock/Dropbox/Vibes/Nuclei")

# =============================================================================
# SPECIES PARAMETERS (same as before)
# =============================================================================

species_params <- tibble(
  species = c("warm_adapted", "cool_adapted", "generalist"),
  optimum = c(0.7, 0.2, 0.4),
  tolerance = c(0.15, 0.15, 0.3),
  max_col = c(0.35, 0.35, 0.25),
  description = c(
    "Warm/dry specialist (e.g., desert shrub)",
    "Cool/wet specialist (e.g., coastal conifer)",
    "Generalist (e.g., widespread oak)"
  )
)

# =============================================================================
# CALCULATE CURRENT AND FUTURE EQUILIBRIUM
# =============================================================================

cat("\nCalculating current and future equilibrium for each species...\n")

# Climate response functions (from previous script)
calc_colonization_climate <- function(warmdry, optimum, tolerance, max_col = 0.4) {
  max_col * exp(-((warmdry - optimum)^2) / (2 * tolerance^2))
}

calc_extinction_climate <- function(warmdry, optimum, tolerance, 
                                     min_ext = 0.05, max_ext = 0.6) {
  distance <- abs(warmdry - optimum) / tolerance
  min_ext + (max_ext - min_ext) * pmin(distance^2, 1)
}

# Process each species
species_results <- list()

for (i in 1:nrow(species_params)) {
  sp <- species_params$species[i]
  opt <- species_params$optimum[i]
  tol <- species_params$tolerance[i]
  mc <- species_params$max_col[i]
  
  cat("  Processing:", sp, "\n")
  
  result <- climate_df %>%
    mutate(
      species = sp,
      
      # CURRENT climate conditions
      col_current = calc_colonization_climate(warmdry_global, opt, tol, mc),
      ext_current = calc_extinction_climate(warmdry_global, opt, tol),
      p_eq_current = calc_equilibrium(col_current, ext_current),
      
      # FUTURE climate conditions (2011-2040)
      col_future = calc_colonization_climate(warmdry_future, opt, tol, mc),
      ext_future = calc_extinction_climate(warmdry_future, opt, tol),
      p_eq_future = calc_equilibrium(col_future, ext_future),
      
      # Change in equilibrium
      p_eq_change = p_eq_future - p_eq_current,
      
      # Relaxation times
      relax_current = calc_relaxation_time(col_current, ext_current),
      relax_future = calc_relaxation_time(col_future, ext_future)
    )
  
  species_results[[sp]] <- result
}

all_species <- bind_rows(species_results)

# =============================================================================
# SIMULATE CURRENT PRESENCE (based on historical climate)
# =============================================================================

cat("\nSimulating current presence...\n")
set.seed(42)

all_species <- all_species %>%
  mutate(
    # Historical equilibrium (0.1 units cooler than current)
    warmdry_historical = pmax(0, warmdry_global - 0.1),
    col_historical = calc_colonization_climate(
      warmdry_historical,
      case_when(species == "warm_adapted" ~ 0.7,
                species == "cool_adapted" ~ 0.2,
                TRUE ~ 0.4),
      case_when(species == "warm_adapted" ~ 0.15,
                species == "cool_adapted" ~ 0.15,
                TRUE ~ 0.3)
    ),
    ext_historical = calc_extinction_climate(
      warmdry_historical,
      case_when(species == "warm_adapted" ~ 0.7,
                species == "cool_adapted" ~ 0.2,
                TRUE ~ 0.4),
      case_when(species == "warm_adapted" ~ 0.15,
                species == "cool_adapted" ~ 0.15,
                TRUE ~ 0.3)
    ),
    p_eq_historical = calc_equilibrium(col_historical, ext_historical),
    
    # Current presence based on historical equilibrium
    present = rbinom(n(), 1, p_eq_historical) == 1
  )

# =============================================================================
# CLASSIFY DISEQUILIBRIUM STATES (CURRENT AND FUTURE)
# =============================================================================

cat("Classifying disequilibrium states...\n")

all_species <- all_species %>%
  mutate(
    # Current state classification
    state_current = classify_disequilibrium(col_current, ext_current, present),
    diseq_current = calc_disequilibrium(col_current, ext_current, present),
    
    # Future state classification (if presence unchanged)
    state_future = classify_disequilibrium(col_future, ext_future, present),
    diseq_future = calc_disequilibrium(col_future, ext_future, present),
    
    # Trajectory categories
    trajectory = case_when(
      # Improving: unfavorable now -> favorable future
      p_eq_current < 0.5 & p_eq_future >= 0.5 ~ "improving",
      # Declining: favorable now -> unfavorable future
      p_eq_current >= 0.5 & p_eq_future < 0.5 ~ "declining",
      # Stable favorable
      p_eq_current >= 0.5 & p_eq_future >= 0.5 ~ "stable_favorable",
      # Stable unfavorable
      TRUE ~ "stable_unfavorable"
    )
  )

# =============================================================================
# IDENTIFY NUCLEI (CURRENT, FUTURE, AND CLIMATE CHANGE NUCLEI)
# =============================================================================

cat("Identifying nuclei across time periods...\n")

all_species <- all_species %>%
  mutate(
    # CURRENT NUCLEI: present + currently favorable
    nucleus_current = present & (p_eq_current > 0.5),
    
    # FUTURE NUCLEI: present + favorable in future
    nucleus_future = present & (p_eq_future > 0.5),
    
    # CLIMATE CHANGE NUCLEI: present + favorable now + IMPROVING in future
    # These are the key sites for climate adaptation
    nucleus_climate_change = present & 
                             (p_eq_current > 0.5) & 
                             (p_eq_future > p_eq_current),
    
    # EXPANSION NUCLEI: present + favorable now + much better in future
    nucleus_expansion = present & 
                        (p_eq_current > 0.5) & 
                        (p_eq_change > 0.1),
    
    # AT-RISK POPULATIONS: present + favorable now + declining in future
    at_risk = present & 
              (p_eq_current > 0.5) & 
              (p_eq_change < -0.1),
    
    # Multi-scale climate nuclei (combining spatial and temporal)
    nucleus_multiscale_cc = nucleus_climate_change & 
                            (scaled_20km > 0.7)
  )

# =============================================================================
# SUMMARY STATISTICS
# =============================================================================

cat("\n=== Trajectory Summary by Species ===\n")
all_species %>%
  group_by(species, trajectory) %>%
  summarise(n = n(), .groups = "drop") %>%
  pivot_wider(names_from = trajectory, values_from = n, values_fill = 0) %>%
  print()

cat("\n=== Nuclei Summary (Current vs Future vs Climate Change) ===\n")
all_species %>%
  group_by(species) %>%
  summarise(
    total = n(),
    present = sum(present),
    nucleus_current = sum(nucleus_current),
    nucleus_future = sum(nucleus_future),
    nucleus_climate_change = sum(nucleus_climate_change),
    nucleus_expansion = sum(nucleus_expansion),
    at_risk = sum(at_risk),
    .groups = "drop"
  ) %>%
  print()

cat("\n=== Mean Equilibrium Change by Species ===\n")
all_species %>%
  group_by(species) %>%
  summarise(
    mean_p_eq_current = mean(p_eq_current),
    mean_p_eq_future = mean(p_eq_future),
    mean_change = mean(p_eq_change),
    pct_improving = 100 * mean(p_eq_change > 0),
    pct_declining = 100 * mean(p_eq_change < 0),
    .groups = "drop"
  ) %>%
  print()

# =============================================================================
# VISUALIZATIONS
# =============================================================================

cat("\nGenerating visualizations...\n")

# Sample for plotting
set.seed(123)
plot_sample <- all_species %>%
  group_by(species) %>%
  sample_n(min(30000, n())) %>%
  ungroup()

# --- Plot 1: Current vs Future Equilibrium ---
p1 <- ggplot(plot_sample, aes(x = p_eq_current, y = p_eq_future, color = species)) +
  geom_point(alpha = 0.1, size = 0.3) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray40") +
  geom_smooth(method = "lm", se = FALSE, linewidth = 1) +
  facet_wrap(~species) +
  labs(
    title = "Current vs Future Equilibrium Probability",
    subtitle = "Points above diagonal = improving conditions under climate change",
    x = "Current p* (equilibrium)",
    y = "Future p* (2011-2040)",
    color = "Species"
  ) +
  theme_minimal() +
  coord_fixed() +
  scale_color_manual(values = c("warm_adapted" = "coral2",
                                 "cool_adapted" = "darkcyan",
                                 "generalist" = "purple"))

print(p1)
ggsave("future_current_vs_future_equilibrium.png", p1, width = 12, height = 5)

# --- Plot 2: Trajectory Map for Warm-Adapted Species ---
warm_sample <- filter(plot_sample, species == "warm_adapted")

p2 <- ggplot(warm_sample, aes(x = x, y = y, color = trajectory)) +
  geom_point(size = 0.4, alpha = 0.7) +
  scale_color_manual(values = c(
    "improving" = "green3",
    "declining" = "red3",
    "stable_favorable" = "blue",
    "stable_unfavorable" = "gray70"
  )) +
  labs(
    title = "Climate Trajectory: Warm-Adapted Species",
    subtitle = "Green = improving, Red = declining, Blue = stable favorable",
    x = "Longitude", y = "Latitude",
    color = "Trajectory"
  ) +
  theme_minimal() +
  coord_fixed()

print(p2)
ggsave("future_trajectory_warm.png", p2, width = 10, height = 8)

# --- Plot 3: Trajectory Map for Cool-Adapted Species ---
cool_sample <- filter(plot_sample, species == "cool_adapted")

p3 <- ggplot(cool_sample, aes(x = x, y = y, color = trajectory)) +
  geom_point(size = 0.4, alpha = 0.7) +
  scale_color_manual(values = c(
    "improving" = "green3",
    "declining" = "red3",
    "stable_favorable" = "blue",
    "stable_unfavorable" = "gray70"
  )) +
  labs(
    title = "Climate Trajectory: Cool-Adapted Species",
    subtitle = "Green = improving, Red = declining, Blue = stable favorable",
    x = "Longitude", y = "Latitude",
    color = "Trajectory"
  ) +
  theme_minimal() +
  coord_fixed()

print(p3)
ggsave("future_trajectory_cool.png", p3, width = 10, height = 8)

# --- Plot 4: Climate Change Nuclei ---
p4 <- ggplot(warm_sample, aes(x = x, y = y)) +
  geom_point(aes(color = p_eq_change), size = 0.4, alpha = 0.6) +
  geom_point(data = filter(warm_sample, nucleus_climate_change),
             color = "black", shape = 17, size = 1.5) +
  scale_color_gradient2(low = "red", mid = "gray90", high = "green",
                        midpoint = 0, name = "p* change") +
  labs(
    title = "Climate Change Nuclei: Warm-Adapted Species",
    subtitle = "Black triangles = nuclei (present + favorable + improving)",
    x = "Longitude", y = "Latitude"
  ) +
  theme_minimal() +
  coord_fixed()

print(p4)
ggsave("future_nuclei_climate_change_warm.png", p4, width = 10, height = 8)

# --- Plot 5: At-Risk Populations ---
p5 <- ggplot(cool_sample, aes(x = x, y = y)) +
  geom_point(aes(color = p_eq_change), size = 0.4, alpha = 0.6) +
  geom_point(data = filter(cool_sample, at_risk),
             color = "red", shape = 4, size = 1.5) +
  scale_color_gradient2(low = "red", mid = "gray90", high = "green",
                        midpoint = 0, name = "p* change") +
  labs(
    title = "At-Risk Populations: Cool-Adapted Species",
    subtitle = "Red X = at-risk (present + favorable now + declining)",
    x = "Longitude", y = "Latitude"
  ) +
  theme_minimal() +
  coord_fixed()

print(p5)
ggsave("future_at_risk_cool.png", p5, width = 10, height = 8)

# --- Plot 6: Comparison of Nuclei Types ---
nuclei_summary <- all_species %>%
  group_by(species) %>%
  summarise(
    `Current Nuclei` = sum(nucleus_current),
    `Future Nuclei` = sum(nucleus_future),
    `Climate Change Nuclei` = sum(nucleus_climate_change),
    `Expansion Nuclei` = sum(nucleus_expansion),
    `At-Risk` = sum(at_risk),
    .groups = "drop"
  ) %>%
  pivot_longer(-species, names_to = "type", values_to = "count")

p6 <- ggplot(nuclei_summary, aes(x = type, y = count/1000, fill = species)) +
  geom_col(position = "dodge") +
  labs(
    title = "Comparison of Nuclei Types Across Species",
    subtitle = "Climate change creates winners and losers",
    x = "Nuclei Type",
    y = "Count (thousands)",
    fill = "Species"
  ) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_fill_manual(values = c("warm_adapted" = "coral2",
                                "cool_adapted" = "darkcyan",
                                "generalist" = "purple"))

print(p6)
ggsave("future_nuclei_comparison.png", p6, width = 10, height = 6)

# --- Plot 7: Equilibrium shift along climate gradient ---
p7 <- ggplot(plot_sample, aes(x = warmdry_global)) +
  geom_smooth(aes(y = p_eq_current, color = "Current"), 
              method = "loess", se = FALSE, linewidth = 1.2) +
  geom_smooth(aes(y = p_eq_future, color = "Future (2011-2040)"), 
              method = "loess", se = FALSE, linewidth = 1.2, linetype = "dashed") +
  facet_wrap(~species) +
  geom_hline(yintercept = 0.5, linetype = "dotted", color = "gray40") +
  labs(
    title = "Range Shift Under Climate Change",
    subtitle = "Dashed = future equilibrium; species ranges shift along climate gradient",
    x = "WarmDry Index (current)",
    y = "Equilibrium Probability p*",
    color = "Time Period"
  ) +
  theme_minimal() +
  scale_color_manual(values = c("Current" = "blue", "Future (2011-2040)" = "red"))

print(p7)
ggsave("future_range_shift.png", p7, width = 12, height = 5)

# =============================================================================
# SAVE RESULTS
# =============================================================================

cat("\nSaving results...\n")

# Save full results
saveRDS(all_species, "metapop_future_climate_results.rds")
cat("Results saved: metapop_future_climate_results.rds\n")

# Summary table
summary_future <- all_species %>%
  group_by(species) %>%
  summarise(
    n_sites = n(),
    n_present = sum(present),
    
    # Current state
    n_nucleus_current = sum(nucleus_current),
    mean_p_eq_current = mean(p_eq_current),
    
    # Future state
    n_nucleus_future = sum(nucleus_future),
    mean_p_eq_future = mean(p_eq_future),
    
    # Climate change metrics
    n_nucleus_cc = sum(nucleus_climate_change),
    n_expansion = sum(nucleus_expansion),
    n_at_risk = sum(at_risk),
    mean_p_eq_change = mean(p_eq_change),
    
    # Trajectories
    n_improving = sum(trajectory == "improving"),
    n_declining = sum(trajectory == "declining"),
    n_stable_fav = sum(trajectory == "stable_favorable"),
    n_stable_unfav = sum(trajectory == "stable_unfavorable"),
    
    .groups = "drop"
  )

write.csv(summary_future, "metapop_future_climate_summary.csv", row.names = FALSE)
cat("Summary saved: metapop_future_climate_summary.csv\n")

print(summary_future)

cat("\n=== Future Climate Integration Complete ===\n")
cat("
Output files:
- future_current_vs_future_equilibrium.png
- future_trajectory_warm.png
- future_trajectory_cool.png
- future_nuclei_climate_change_warm.png
- future_at_risk_cool.png
- future_nuclei_comparison.png
- future_range_shift.png
- metapop_future_climate_results.rds
- metapop_future_climate_summary.csv

Key concepts:
- CURRENT NUCLEI: present + favorable now
- FUTURE NUCLEI: present + favorable in 2011-2040
- CLIMATE CHANGE NUCLEI: present + favorable now + improving
- EXPANSION NUCLEI: present + favorable + strongly improving (p* change > 0.1)
- AT-RISK: present + favorable now + declining (p* change < -0.1)
")
