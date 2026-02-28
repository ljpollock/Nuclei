# =============================================================================
# Metapopulation Model Integration with Climate Axes
# Combines Talluto et al. 2017 framework with multi-scale climate data
# =============================================================================

library(terra)
library(dplyr)
library(tidyr)
library(ggplot2)

# Source the metapopulation model functions
source("metapop_model.R")

# =============================================================================
# LOAD CLIMATE DATA
# =============================================================================

cat("Loading climate data...\n")
climate_df <- readRDS("climate_axes_extracted.rds")
cat("Loaded", nrow(climate_df), "cells\n")

# Preview
head(climate_df)

# =============================================================================
# DEFINE SPECIES-SPECIFIC CLIMATE RESPONSES
# =============================================================================
# 
# Species have different responses to the WarmDry gradient:
#   - Warm-adapted species: higher colonization in warm/dry areas
#   - Cool-adapted species: higher colonization in cool/wet areas
#   - Generalist species: broad tolerance
#
# We'll model 3 example species representing different climate niches
# =============================================================================

#' Define colonization probability as function of climate
#' @param warmdry WarmDry climate index (0-1, higher = warmer/drier)
#' @param optimum Species' optimal WarmDry value
#' @param tolerance Species' niche breadth (SD of Gaussian response)
#' @param max_col Maximum colonization probability at optimum
#' @return Colonization probability
calc_colonization_climate <- function(warmdry, optimum, tolerance, max_col = 0.4) {
  max_col * exp(-((warmdry - optimum)^2) / (2 * tolerance^2))
}

#' Define extinction probability as function of climate
#' @param warmdry WarmDry climate index
#' @param optimum Species' optimal WarmDry value
#' @param tolerance Species' niche breadth
#' @param min_ext Minimum extinction probability at optimum
#' @param max_ext Maximum extinction probability at range edge
#' @return Extinction probability
calc_extinction_climate <- function(warmdry, optimum, tolerance, 
                                     min_ext = 0.05, max_ext = 0.6) {
  # Extinction increases away from optimum
  distance <- abs(warmdry - optimum) / tolerance
  min_ext + (max_ext - min_ext) * pmin(distance^2, 1)
}

# Define 3 species with different climate niches
species_params <- tibble(
  species = c("warm_adapted", "cool_adapted", "generalist"),
  optimum = c(0.7, 0.2, 0.4),      # Optimal WarmDry value
  tolerance = c(0.15, 0.15, 0.3),  # Niche breadth
  max_col = c(0.35, 0.35, 0.25),   # Max colonization rate
  description = c(
    "Warm/dry specialist (e.g., desert shrub)",
    "Cool/wet specialist (e.g., coastal conifer)",
    "Generalist (e.g., widespread oak)"
  )
)

print(species_params)

# =============================================================================
# CALCULATE COLONIZATION & EXTINCTION FOR EACH SPECIES
# =============================================================================

cat("\nCalculating colonization/extinction probabilities...\n")

# Function to run metapop analysis for one species
analyze_species <- function(climate_data, sp_name, optimum, tolerance, max_col) {
  
  result <- climate_data %>%
    mutate(
      species = sp_name,
      
      # Colonization and extinction based on global WarmDry
      colonization = calc_colonization_climate(warmdry_global, optimum, tolerance, max_col),
      extinction = calc_extinction_climate(warmdry_global, optimum, tolerance),
      
      # Equilibrium occupancy
      p_equilibrium = calc_equilibrium(colonization, extinction),
      
      # Relaxation time
      relaxation_time = calc_relaxation_time(colonization, extinction)
    )
  
  return(result)
}

# Run for all species
species_results <- list()

for (i in 1:nrow(species_params)) {
  sp <- species_params$species[i]
  cat("  Processing:", sp, "\n")
  
  species_results[[sp]] <- analyze_species(
    climate_df,
    sp_name = sp,
    optimum = species_params$optimum[i],
    tolerance = species_params$tolerance[i],
    max_col = species_params$max_col[i]
  )
}

# Combine all species
all_species <- bind_rows(species_results)

# =============================================================================
# SIMULATE CURRENT PRESENCE (with disequilibrium)
# =============================================================================

cat("\nSimulating current presence with climate lag...\n")

# Simulate presence based on historical climate (shifted optimum)
# This creates disequilibrium - species haven't caught up to current climate
set.seed(42)

all_species <- all_species %>%
  mutate(
    # Historical equilibrium (assume climate was 0.1 units cooler/wetter)
    warmdry_historical = pmax(0, warmdry_global - 0.1),
    col_historical = calc_colonization_climate(
      warmdry_historical, 
      case_when(
        species == "warm_adapted" ~ 0.7,
        species == "cool_adapted" ~ 0.2,
        TRUE ~ 0.4
      ),
      case_when(
        species == "warm_adapted" ~ 0.15,
        species == "cool_adapted" ~ 0.15,
        TRUE ~ 0.3
      )
    ),
    ext_historical = calc_extinction_climate(
      warmdry_historical,
      case_when(
        species == "warm_adapted" ~ 0.7,
        species == "cool_adapted" ~ 0.2,
        TRUE ~ 0.4
      ),
      case_when(
        species == "warm_adapted" ~ 0.15,
        species == "cool_adapted" ~ 0.15,
        TRUE ~ 0.3
      )
    ),
    p_eq_historical = calc_equilibrium(col_historical, ext_historical),
    
    # Current presence based on historical equilibrium (with stochasticity)
    present = rbinom(n(), 1, p_eq_historical) == 1
  )

# =============================================================================
# CLASSIFY DISEQUILIBRIUM STATES
# =============================================================================

cat("Classifying disequilibrium states...\n")

all_species <- all_species %>%
  mutate(
    # Classification based on current climate
    state = classify_disequilibrium(colonization, extinction, present),
    
    # Disequilibrium magnitude
    disequilibrium = calc_disequilibrium(colonization, extinction, present),
    
    # Identify nuclei (present + favorable conditions)
    is_nucleus = identify_nuclei(colonization, extinction, present = present)
  )

# Summary by species
cat("\n=== Disequilibrium Summary by Species ===\n")
all_species %>%
  group_by(species, state) %>%
  summarise(n = n(), .groups = "drop") %>%
  pivot_wider(names_from = state, values_from = n, values_fill = 0) %>%
  print()

# =============================================================================
# IDENTIFY NUCLEI AT DIFFERENT SPATIAL SCALES
# =============================================================================

cat("\nIdentifying nuclei at multiple scales...\n")

# Nuclei are sites that are:
# 1. Currently occupied (present = TRUE)
# 2. Favorable conditions (p_equilibrium > 0.5)
# 3. Locally extreme climate (high scaled values)

all_species <- all_species %>%
  mutate(
    # Basic nuclei (metapop definition)
    nucleus_metapop = present & (p_equilibrium > 0.5),
    
    # Climate nuclei at different scales
    # Sites that are nuclei AND locally extreme warm/dry
    nucleus_10km = nucleus_metapop & (scaled_10km > 0.7),
    nucleus_20km = nucleus_metapop & (scaled_20km > 0.7),
    nucleus_100km = nucleus_metapop & (scaled_100km > 0.7),
    
    # Multi-scale nuclei (robust across scales)
    nucleus_multiscale = nucleus_metapop & (scaled_10km > 0.7) & (scaled_20km > 0.7)
  )

# Summary
cat("\n=== Nuclei Summary by Species and Scale ===\n")
all_species %>%
  group_by(species) %>%
  summarise(
    total_sites = n(),
    present = sum(present),
    nucleus_metapop = sum(nucleus_metapop),
    nucleus_10km = sum(nucleus_10km),
    nucleus_20km = sum(nucleus_20km),
    nucleus_100km = sum(nucleus_100km),
    nucleus_multiscale = sum(nucleus_multiscale),
    .groups = "drop"
  ) %>%
  print()

# =============================================================================
# VISUALIZATIONS
# =============================================================================

cat("\nGenerating visualizations...\n")

# Sample for plotting (full dataset too large)
set.seed(123)
plot_sample <- all_species %>%
  group_by(species) %>%
  sample_n(min(30000, n())) %>%
  ungroup()

# --- Plot 1: Equilibrium probability across climate gradient ---
p1 <- ggplot(plot_sample, aes(x = warmdry_global, y = p_equilibrium, color = species)) +
  geom_point(alpha = 0.1, size = 0.5) +
  geom_smooth(method = "loess", se = FALSE, linewidth = 1.5) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "gray40") +
  labs(
    title = "Equilibrium Occupancy Across Climate Gradient",
    subtitle = "Each species has different optimal climate conditions",
    x = "WarmDry Index (0 = cool/wet, 1 = warm/dry)",
    y = "Equilibrium Probability p*",
    color = "Species"
  ) +
  theme_minimal() +
  scale_color_manual(values = c("warm_adapted" = "coral2", 
                                 "cool_adapted" = "darkcyan",
                                 "generalist" = "purple"))

print(p1)
ggsave("metapop_equilibrium_climate.png", p1, width = 10, height = 6)

# --- Plot 2: Spatial distribution of disequilibrium states ---
p2 <- ggplot(filter(plot_sample, species == "warm_adapted"), 
             aes(x = x, y = y, color = state)) +
  geom_point(size = 0.3, alpha = 0.6) +
  scale_color_manual(values = c(
    "extinction_debt" = "red",
    "colonization_credit" = "green",
    "stable_presence" = "blue",
    "stable_absence" = "gray70"
  )) +
  labs(
    title = "Disequilibrium States: Warm-Adapted Species",
    subtitle = "Red = extinction debt, Green = colonization credit",
    x = "Longitude", y = "Latitude",
    color = "State"
  ) +
  theme_minimal() +
  coord_fixed()

print(p2)
ggsave("metapop_states_warm_species.png", p2, width = 10, height = 8)

# --- Plot 3: Nuclei at different scales ---
warm_nuclei <- filter(plot_sample, species == "warm_adapted")

p3 <- ggplot(warm_nuclei, aes(x = x, y = y)) +
  geom_point(aes(color = p_equilibrium), size = 0.3, alpha = 0.5) +
  geom_point(data = filter(warm_nuclei, nucleus_20km),
             color = "red", size = 1, alpha = 0.8) +
  scale_color_gradientn(colors = c("gray90", "lightblue", "blue"),
                        name = "p*") +
  labs(
    title = "Nuclei for Warm-Adapted Species (20km scale)",
    subtitle = "Red points = nuclei (present + favorable + locally extreme)",
    x = "Longitude", y = "Latitude"
  ) +
  theme_minimal() +
  coord_fixed()

print(p3)
ggsave("metapop_nuclei_warm_20km.png", p3, width = 10, height = 8)

# --- Plot 4: Compare nuclei across species ---
nuclei_comparison <- all_species %>%
  group_by(species) %>%
  summarise(
    pct_present = 100 * mean(present),
    pct_nucleus_metapop = 100 * mean(nucleus_metapop),
    pct_nucleus_10km = 100 * mean(nucleus_10km),
    pct_nucleus_20km = 100 * mean(nucleus_20km),
    pct_nucleus_100km = 100 * mean(nucleus_100km),
    .groups = "drop"
  ) %>%
  pivot_longer(cols = starts_with("pct_"), 
               names_to = "metric", values_to = "percent") %>%
  mutate(metric = gsub("pct_", "", metric))

p4 <- ggplot(nuclei_comparison, aes(x = metric, y = percent, fill = species)) +
  geom_col(position = "dodge") +
  labs(
    title = "Comparison of Nuclei Across Species and Scales",
    x = "Metric",
    y = "Percent of Landscape",
    fill = "Species"
  ) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_fill_manual(values = c("warm_adapted" = "coral2",
                                "cool_adapted" = "darkcyan",
                                "generalist" = "purple"))

print(p4)
ggsave("metapop_nuclei_comparison.png", p4, width = 10, height = 6)

# --- Plot 5: Cool-adapted species nuclei ---
cool_nuclei <- filter(plot_sample, species == "cool_adapted")

p5 <- ggplot(cool_nuclei, aes(x = x, y = y)) +
  geom_point(aes(color = p_equilibrium), size = 0.3, alpha = 0.5) +
  geom_point(data = filter(cool_nuclei, nucleus_20km),
             color = "darkgreen", size = 1, alpha = 0.8) +
  scale_color_gradientn(colors = c("gray90", "lightgreen", "darkgreen"),
                        name = "p*") +
  labs(
    title = "Nuclei for Cool-Adapted Species (20km scale)",
    subtitle = "Green points = nuclei (present + favorable + locally cool/wet)",
    x = "Longitude", y = "Latitude"
  ) +
  theme_minimal() +
  coord_fixed()

print(p5)
ggsave("metapop_nuclei_cool_20km.png", p5, width = 10, height = 8)

# =============================================================================
# SAVE RESULTS
# =============================================================================

cat("\nSaving results...\n")

# Save full results
saveRDS(all_species, "metapop_climate_results.rds")
cat("Results saved: metapop_climate_results.rds\n")

# Summary table
summary_table <- all_species %>%
  group_by(species) %>%
  summarise(
    n_sites = n(),
    n_present = sum(present),
    n_extinction_debt = sum(state == "extinction_debt"),
    n_colonization_credit = sum(state == "colonization_credit"),
    n_stable_presence = sum(state == "stable_presence"),
    n_stable_absence = sum(state == "stable_absence"),
    n_nucleus_metapop = sum(nucleus_metapop),
    n_nucleus_10km = sum(nucleus_10km),
    n_nucleus_20km = sum(nucleus_20km),
    n_nucleus_100km = sum(nucleus_100km),
    mean_p_equilibrium = mean(p_equilibrium),
    mean_relaxation_time = mean(relaxation_time),
    .groups = "drop"
  )

write.csv(summary_table, "metapop_climate_summary.csv", row.names = FALSE)
cat("Summary saved: metapop_climate_summary.csv\n")

print(summary_table)

cat("\n=== Integration Complete ===\n")
cat("
Output files:
- metapop_equilibrium_climate.png
- metapop_states_warm_species.png
- metapop_nuclei_warm_20km.png
- metapop_nuclei_cool_20km.png
- metapop_nuclei_comparison.png
- metapop_climate_results.rds
- metapop_climate_summary.csv
")
