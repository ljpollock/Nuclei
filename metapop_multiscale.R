# =============================================================================
# Multi-Scale Metapopulation Model
# Colonization/extinction depend on SCALED climate values at each spatial scale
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

# Check available scales
cat("\nAvailable climate scales:\n")
cat("  - warmdry_global: Raw WarmDry index\n")
cat("  - scaled_10km: Z-score scaled within 10km window\n")
cat("  - scaled_20km: Z-score scaled within 20km window\n")
cat("  - scaled_100km: Z-score scaled within 100km window\n")

# =============================================================================
# CLIMATE RESPONSE FUNCTIONS
# =============================================================================

calc_colonization_climate <- function(climate_val, optimum, tolerance, max_col = 0.4) {
  max_col * exp(-((climate_val - optimum)^2) / (2 * tolerance^2))
}

calc_extinction_climate <- function(climate_val, optimum, tolerance, 
                                     min_ext = 0.05, max_ext = 0.6) {
  distance <- abs(climate_val - optimum) / tolerance
  min_ext + (max_ext - min_ext) * pmin(distance^2, 1)
}

# =============================================================================
# SPECIES PARAMETERS
# =============================================================================
# For scaled values (0-1 range, 0.5 = average for neighborhood):
#   - Warm-adapted: optimum at high scaled values (locally warmer than surroundings)
#   - Cool-adapted: optimum at low scaled values (locally cooler than surroundings)
#   - Generalist: optimum near average (0.5)
# =============================================================================

species_params <- tibble(
  species = c("warm_adapted", "cool_adapted", "generalist"),
  # Optimum on scaled 0-1 range (0.5 = neighborhood average)
  optimum = c(0.75, 0.25, 0.5),
  tolerance = c(0.2, 0.2, 0.35),
  max_col = c(0.35, 0.35, 0.25),
  description = c(
    "Prefers locally warm/dry microsites",
    "Prefers locally cool/wet microsites", 
    "Tolerates average conditions"
  )
)

cat("\n=== Species Parameters (for scaled climate) ===\n")
print(species_params)

# =============================================================================
# FUNCTION: Run metapop analysis at a given scale
# =============================================================================

run_metapop_at_scale <- function(climate_data, scale_name, scale_col, species_params) {
  
  cat("\n  Processing scale:", scale_name, "\n")
  
  results_list <- list()
  
  for (i in 1:nrow(species_params)) {
    sp <- species_params$species[i]
    opt <- species_params$optimum[i]
    tol <- species_params$tolerance[i]
    mc <- species_params$max_col[i]
    
    # Get climate values for this scale
    climate_vals <- climate_data[[scale_col]]
    
    result <- climate_data %>%
      mutate(
        species = sp,
        scale = scale_name,
        climate_value = .data[[scale_col]],
        
        # Colonization and extinction based on scaled climate
        colonization = calc_colonization_climate(climate_value, opt, tol, mc),
        extinction = calc_extinction_climate(climate_value, opt, tol),
        
        # Equilibrium
        p_equilibrium = calc_equilibrium(colonization, extinction),
        relaxation_time = calc_relaxation_time(colonization, extinction)
      )
    
    results_list[[sp]] <- result
  }
  
  bind_rows(results_list)
}

# =============================================================================
# RUN MODEL AT ALL SCALES
# =============================================================================

cat("\n=== Running metapopulation model at multiple scales ===\n")

scales <- list(
  list(name = "global", col = "warmdry_global"),
  list(name = "10km", col = "scaled_10km"),
  list(name = "20km", col = "scaled_20km"),
  list(name = "100km", col = "scaled_100km")
)

all_results <- list()

for (s in scales) {
  all_results[[s$name]] <- run_metapop_at_scale(
    climate_df, 
    scale_name = s$name, 
    scale_col = s$col,
    species_params = species_params
  )
}

# Combine all scales
multiscale_results <- bind_rows(all_results)

cat("\nTotal rows:", nrow(multiscale_results), "\n")
cat("Scales:", unique(multiscale_results$scale), "\n")
cat("Species:", unique(multiscale_results$species), "\n")

# =============================================================================
# SIMULATE CURRENT PRESENCE
# =============================================================================

cat("\nSimulating current presence...\n")
set.seed(42)

# Use global scale equilibrium for presence (species distributed based on absolute climate)
# Then assess how they perform at different local scales
global_presence <- climate_df %>%
  mutate(
    # Warm-adapted presence
    p_warm = calc_colonization_climate(warmdry_global, 0.7, 0.15, 0.35) /
             (calc_colonization_climate(warmdry_global, 0.7, 0.15, 0.35) + 
              calc_extinction_climate(warmdry_global, 0.7, 0.15)),
    present_warm = rbinom(n(), 1, p_warm) == 1,
    
    # Cool-adapted presence
    p_cool = calc_colonization_climate(warmdry_global, 0.2, 0.15, 0.35) /
             (calc_colonization_climate(warmdry_global, 0.2, 0.15, 0.35) + 
              calc_extinction_climate(warmdry_global, 0.2, 0.15)),
    present_cool = rbinom(n(), 1, p_cool) == 1,
    
    # Generalist presence
    p_gen = calc_colonization_climate(warmdry_global, 0.4, 0.3, 0.25) /
            (calc_colonization_climate(warmdry_global, 0.4, 0.3, 0.25) + 
             calc_extinction_climate(warmdry_global, 0.4, 0.3)),
    present_gen = rbinom(n(), 1, p_gen) == 1
  ) %>%
  select(x, y, present_warm, present_cool, present_gen)

# Join presence to multiscale results
multiscale_results <- multiscale_results %>%
  left_join(global_presence, by = c("x", "y")) %>%
  mutate(
    present = case_when(
      species == "warm_adapted" ~ present_warm,
      species == "cool_adapted" ~ present_cool,
      species == "generalist" ~ present_gen
    )
  ) %>%
  select(-present_warm, -present_cool, -present_gen)

# =============================================================================
# CLASSIFY DISEQUILIBRIUM AND IDENTIFY NUCLEI
# =============================================================================

cat("Classifying disequilibrium states...\n")

multiscale_results <- multiscale_results %>%
  mutate(
    # Classification
    state = classify_disequilibrium(colonization, extinction, present),
    disequilibrium = calc_disequilibrium(colonization, extinction, present),
    
    # Nuclei: present + favorable at this scale
    is_nucleus = present & (p_equilibrium > 0.5),
    
    # Strong nuclei: present + very favorable
    is_strong_nucleus = present & (p_equilibrium > 0.7)
  )

# =============================================================================
# SUMMARY BY SCALE AND SPECIES
# =============================================================================

cat("\n=== Summary by Scale and Species ===\n")

summary_by_scale <- multiscale_results %>%
  group_by(scale, species) %>%
  summarise(
    n_sites = n(),
    n_present = sum(present, na.rm = TRUE),
    n_favorable = sum(p_equilibrium > 0.5, na.rm = TRUE),
    n_nuclei = sum(is_nucleus, na.rm = TRUE),
    n_strong_nuclei = sum(is_strong_nucleus, na.rm = TRUE),
    mean_p_eq = mean(p_equilibrium, na.rm = TRUE),
    sd_p_eq = sd(p_equilibrium, na.rm = TRUE),
    n_extinction_debt = sum(state == "extinction_debt", na.rm = TRUE),
    n_colonization_credit = sum(state == "colonization_credit", na.rm = TRUE),
    .groups = "drop"
  )

print(summary_by_scale)

# =============================================================================
# SCALE COMPARISON: How do nuclei differ across scales?
# =============================================================================

cat("\n=== Nuclei Comparison Across Scales ===\n")

# For each species, compare nuclei at different scales
nuclei_comparison <- summary_by_scale %>%
  select(scale, species, n_nuclei, n_strong_nuclei, mean_p_eq) %>%
  pivot_wider(
    names_from = scale,
    values_from = c(n_nuclei, n_strong_nuclei, mean_p_eq),
    names_sep = "_"
  )

print(nuclei_comparison)

# =============================================================================
# IDENTIFY SCALE-CONSISTENT NUCLEI
# =============================================================================

cat("\nIdentifying scale-consistent nuclei...\n")

# Reshape to wide format to compare across scales
nuclei_wide <- multiscale_results %>%
  select(x, y, species, scale, is_nucleus, p_equilibrium) %>%
  pivot_wider(
    names_from = scale,
    values_from = c(is_nucleus, p_equilibrium),
    names_sep = "_"
  )

# Sites that are nuclei at multiple scales
nuclei_wide <- nuclei_wide %>%
  mutate(
    # Count how many scales this site is a nucleus at
    n_scales_nucleus = is_nucleus_global + is_nucleus_10km + 
                       is_nucleus_20km + is_nucleus_100km,
    
    # Consistent nuclei: nucleus at 3+ scales
    consistent_nucleus = n_scales_nucleus >= 3,
    
    # Fine-scale only: nucleus at 10km but not 100km
    fine_scale_only = is_nucleus_10km & !is_nucleus_100km,
    
    # Broad-scale only: nucleus at 100km but not 10km
    broad_scale_only = is_nucleus_100km & !is_nucleus_10km
  )

cat("\n=== Scale-Consistent Nuclei Summary ===\n")
nuclei_wide %>%
  group_by(species) %>%
  summarise(
    total_sites = n(),
    nucleus_any_scale = sum(n_scales_nucleus > 0, na.rm = TRUE),
    nucleus_all_scales = sum(n_scales_nucleus == 4, na.rm = TRUE),
    consistent_nucleus = sum(consistent_nucleus, na.rm = TRUE),
    fine_scale_only = sum(fine_scale_only, na.rm = TRUE),
    broad_scale_only = sum(broad_scale_only, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  print()

# =============================================================================
# VISUALIZATIONS
# =============================================================================

cat("\nGenerating visualizations...\n")

# Sample for plotting
set.seed(123)
plot_sample <- multiscale_results %>%
  group_by(species, scale) %>%
  sample_n(min(15000, n())) %>%
  ungroup()

# --- Plot 1: Equilibrium distribution by scale ---
p1 <- ggplot(plot_sample, aes(x = p_equilibrium, fill = scale)) +
  geom_density(alpha = 0.5) +
  facet_wrap(~species, scales = "free_y") +
  geom_vline(xintercept = 0.5, linetype = "dashed", color = "gray40") +
  labs(
    title = "Equilibrium Probability Distribution by Scale",
    subtitle = "Different scales reveal different patterns of habitat suitability",
    x = "Equilibrium Probability p*",
    y = "Density",
    fill = "Scale"
  ) +
  theme_minimal() +
  scale_fill_manual(values = c("global" = "gray50", "10km" = "coral",
                                "20km" = "purple", "100km" = "steelblue"))

print(p1)
ggsave("multiscale_equilibrium_density.png", p1, width = 12, height = 6)

# --- Plot 2: Nuclei count by scale ---
p2 <- ggplot(summary_by_scale, aes(x = scale, y = n_nuclei/1000, fill = species)) +
  geom_col(position = "dodge") +
  labs(
    title = "Number of Nuclei by Spatial Scale",
    subtitle = "Scale affects how many sites are identified as nuclei",
    x = "Spatial Scale",
    y = "Number of Nuclei (thousands)",
    fill = "Species"
  ) +
  theme_minimal() +
  scale_fill_manual(values = c("warm_adapted" = "coral2",
                                "cool_adapted" = "darkcyan",
                                "generalist" = "purple"))

print(p2)
ggsave("multiscale_nuclei_count.png", p2, width = 10, height = 6)

# --- Plot 3: Spatial map of nuclei at different scales (warm-adapted) ---
warm_nuclei_wide <- filter(nuclei_wide, species == "warm_adapted")

# Sample for mapping
set.seed(456)
warm_sample <- warm_nuclei_wide %>%
  sample_n(min(30000, nrow(warm_nuclei_wide)))

p3a <- ggplot(warm_sample, aes(x = x, y = y, color = is_nucleus_10km)) +
  geom_point(size = 0.3, alpha = 0.6) +
  scale_color_manual(values = c("FALSE" = "gray80", "TRUE" = "coral2")) +
  labs(title = "Warm-Adapted Nuclei: 10km Scale", x = "Longitude", y = "Latitude") +
  theme_minimal() + coord_fixed() + theme(legend.position = "none")

p3b <- ggplot(warm_sample, aes(x = x, y = y, color = is_nucleus_100km)) +
  geom_point(size = 0.3, alpha = 0.6) +
  scale_color_manual(values = c("FALSE" = "gray80", "TRUE" = "steelblue")) +
  labs(title = "Warm-Adapted Nuclei: 100km Scale", x = "Longitude", y = "Latitude") +
  theme_minimal() + coord_fixed() + theme(legend.position = "none")

p3c <- ggplot(warm_sample, aes(x = x, y = y, color = consistent_nucleus)) +
  geom_point(size = 0.3, alpha = 0.6) +
  scale_color_manual(values = c("FALSE" = "gray80", "TRUE" = "darkgreen")) +
  labs(title = "Warm-Adapted: Consistent Nuclei (3+ scales)", x = "Longitude", y = "Latitude") +
  theme_minimal() + coord_fixed() + theme(legend.position = "none")

library(gridExtra)
p3_combined <- grid.arrange(p3a, p3b, p3c, ncol = 3,
                             top = "Scale-Dependent Nuclei: Warm-Adapted Species")
ggsave("multiscale_nuclei_maps_warm.png", p3_combined, width = 15, height = 5)

# --- Plot 4: Cool-adapted nuclei maps ---
cool_nuclei_wide <- filter(nuclei_wide, species == "cool_adapted")
cool_sample <- cool_nuclei_wide %>%
  sample_n(min(30000, nrow(cool_nuclei_wide)))

p4a <- ggplot(cool_sample, aes(x = x, y = y, color = is_nucleus_10km)) +
  geom_point(size = 0.3, alpha = 0.6) +
  scale_color_manual(values = c("FALSE" = "gray80", "TRUE" = "darkcyan")) +
  labs(title = "Cool-Adapted Nuclei: 10km Scale", x = "Longitude", y = "Latitude") +
  theme_minimal() + coord_fixed() + theme(legend.position = "none")

p4b <- ggplot(cool_sample, aes(x = x, y = y, color = is_nucleus_100km)) +
  geom_point(size = 0.3, alpha = 0.6) +
  scale_color_manual(values = c("FALSE" = "gray80", "TRUE" = "steelblue")) +
  labs(title = "Cool-Adapted Nuclei: 100km Scale", x = "Longitude", y = "Latitude") +
  theme_minimal() + coord_fixed() + theme(legend.position = "none")

p4c <- ggplot(cool_sample, aes(x = x, y = y, color = consistent_nucleus)) +
  geom_point(size = 0.3, alpha = 0.6) +
  scale_color_manual(values = c("FALSE" = "gray80", "TRUE" = "darkgreen")) +
  labs(title = "Cool-Adapted: Consistent Nuclei (3+ scales)", x = "Longitude", y = "Latitude") +
  theme_minimal() + coord_fixed() + theme(legend.position = "none")

p4_combined <- grid.arrange(p4a, p4b, p4c, ncol = 3,
                             top = "Scale-Dependent Nuclei: Cool-Adapted Species")
ggsave("multiscale_nuclei_maps_cool.png", p4_combined, width = 15, height = 5)

# --- Plot 5: Scale consistency ---
consistency_summary <- nuclei_wide %>%
  group_by(species) %>%
  summarise(
    `0 scales` = sum(n_scales_nucleus == 0, na.rm = TRUE),
    `1 scale` = sum(n_scales_nucleus == 1, na.rm = TRUE),
    `2 scales` = sum(n_scales_nucleus == 2, na.rm = TRUE),
    `3 scales` = sum(n_scales_nucleus == 3, na.rm = TRUE),
    `4 scales` = sum(n_scales_nucleus == 4, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  pivot_longer(-species, names_to = "n_scales", values_to = "count")

p5 <- ggplot(consistency_summary, aes(x = n_scales, y = count/1000, fill = species)) +
  geom_col(position = "dodge") +
  labs(
    title = "Scale Consistency of Nuclei",
    subtitle = "How many scales identify each site as a nucleus?",
    x = "Number of Scales as Nucleus",
    y = "Count (thousands)",
    fill = "Species"
  ) +
  theme_minimal() +
  scale_fill_manual(values = c("warm_adapted" = "coral2",
                                "cool_adapted" = "darkcyan",
                                "generalist" = "purple"))

print(p5)
ggsave("multiscale_consistency.png", p5, width = 10, height = 6)

# =============================================================================
# SAVE RESULTS
# =============================================================================

cat("\nSaving results...\n")

# Save full multiscale results
saveRDS(multiscale_results, "metapop_multiscale_results.rds")
cat("Results saved: metapop_multiscale_results.rds\n")

# Save nuclei comparison
saveRDS(nuclei_wide, "metapop_multiscale_nuclei.rds")
cat("Nuclei comparison saved: metapop_multiscale_nuclei.rds\n")

# Save summary
write.csv(summary_by_scale, "metapop_multiscale_summary.csv", row.names = FALSE)
cat("Summary saved: metapop_multiscale_summary.csv\n")

cat("\n=== Multi-Scale Analysis Complete ===\n")
cat("
Output files:
- multiscale_equilibrium_density.png
- multiscale_nuclei_count.png
- multiscale_nuclei_maps_warm.png
- multiscale_nuclei_maps_cool.png
- multiscale_consistency.png
- metapop_multiscale_results.rds
- metapop_multiscale_nuclei.rds
- metapop_multiscale_summary.csv

Key findings:
- Equilibrium probability varies by scale
- Nuclei identified at fine scales (10km) may differ from broad scales (100km)
- Consistent nuclei (3+ scales) are most robust for conservation prioritization
- Fine-scale-only nuclei = microhabitat refugia
- Broad-scale-only nuclei = regional expansion fronts
")
