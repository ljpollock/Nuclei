# =============================================================================
# Response Curves for Species Climate Niches
# Shows colonization, extinction, and equilibrium as function of climate
# =============================================================================

library(ggplot2)
library(dplyr)
library(tidyr)
library(gridExtra)

# Source model functions
source("metapop_model.R")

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
# WARM-ADAPTED SPECIES RESPONSE CURVE
# =============================================================================

# Species parameters
warm_params <- list(
  optimum = 0.7,      # Optimal WarmDry value
  tolerance = 0.15,   # Niche breadth
  max_col = 0.35      # Maximum colonization rate
)

# Generate response curve data
warmdry_gradient <- seq(0, 1, by = 0.01)

warm_response <- tibble(
  warmdry = warmdry_gradient,
  colonization = calc_colonization_climate(warmdry, warm_params$optimum, 
                                            warm_params$tolerance, warm_params$max_col),
  extinction = calc_extinction_climate(warmdry, warm_params$optimum, 
                                        warm_params$tolerance),
  p_equilibrium = calc_equilibrium(colonization, extinction),
  net_growth = colonization - extinction
)

# =============================================================================
# PLOT 1: COLONIZATION AND EXTINCTION CURVES
# =============================================================================

p1 <- ggplot(warm_response, aes(x = warmdry)) +
  geom_line(aes(y = colonization, color = "Colonization (c)"), linewidth = 1.2) +
  geom_line(aes(y = extinction, color = "Extinction (e)"), linewidth = 1.2) +
  geom_vline(xintercept = warm_params$optimum, linetype = "dashed", color = "gray40") +
  annotate("text", x = warm_params$optimum + 0.02, y = 0.55, 
           label = paste0("Optimum = ", warm_params$optimum), hjust = 0, size = 3.5) +
  scale_color_manual(values = c("Colonization (c)" = "forestgreen", 
                                 "Extinction (e)" = "firebrick")) +
  labs(
    title = "Warm-Adapted Species: Colonization & Extinction Rates",
    subtitle = paste0("Optimum WarmDry = ", warm_params$optimum, 
                      ", Tolerance = ", warm_params$tolerance),
    x = "WarmDry Index (0 = cool/wet, 1 = warm/dry)",
    y = "Probability per time step",
    color = NULL
  ) +
  theme_minimal() +
  theme(legend.position = "top") +
  scale_y_continuous(limits = c(0, 0.65))

# =============================================================================
# PLOT 2: EQUILIBRIUM PROBABILITY
# =============================================================================

p2 <- ggplot(warm_response, aes(x = warmdry, y = p_equilibrium)) +
  geom_ribbon(aes(ymin = 0, ymax = p_equilibrium), fill = "coral", alpha = 0.3) +
  geom_line(color = "coral2", linewidth = 1.5) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "gray40") +
  geom_vline(xintercept = warm_params$optimum, linetype = "dashed", color = "gray40") +
  annotate("text", x = 0.05, y = 0.52, label = "p* = 0.5 threshold", hjust = 0, size = 3) +
  labs(
    title = "Equilibrium Occupancy Probability",
    subtitle = "p* = c / (c + e) - expected long-term presence probability",
    x = "WarmDry Index",
    y = "Equilibrium Probability p*"
  ) +
  theme_minimal() +
  scale_y_continuous(limits = c(0, 1))

# =============================================================================
# PLOT 3: NET GROWTH (c - e)
# =============================================================================

p3 <- ggplot(warm_response, aes(x = warmdry, y = net_growth)) +
  geom_ribbon(aes(ymin = pmin(net_growth, 0), ymax = pmax(net_growth, 0)), 
              fill = "steelblue", alpha = 0.3) +
  geom_line(color = "steelblue", linewidth = 1.2) +
  geom_hline(yintercept = 0, linetype = "solid", color = "gray20") +
  geom_vline(xintercept = warm_params$optimum, linetype = "dashed", color = "gray40") +
  labs(
    title = "Net Population Growth (c - e)",
    subtitle = "Positive = population expanding, Negative = declining",
    x = "WarmDry Index",
    y = "Net Growth Rate"
  ) +
  theme_minimal()

# =============================================================================
# COMBINED PLOT
# =============================================================================

# Combine plots using gridExtra
combined <- grid.arrange(p1, p2, p3, ncol = 1,
  top = "WARM-ADAPTED SPECIES RESPONSE CURVES\n(e.g., Desert shrub, chaparral species)")

ggsave("warm_adapted_response_curves.png", combined, width = 10, height = 12)
cat("Plot saved: warm_adapted_response_curves.png\n")

# =============================================================================
# COMPARISON: ALL THREE SPECIES
# =============================================================================

# Define all species
species_params <- tibble(
  species = c("Warm-adapted", "Cool-adapted", "Generalist"),
  optimum = c(0.7, 0.2, 0.4),
  tolerance = c(0.15, 0.15, 0.3),
  max_col = c(0.35, 0.35, 0.25)
)

# Generate curves for all species
all_curves <- list()
for (i in 1:nrow(species_params)) {
  sp <- species_params$species[i]
  all_curves[[sp]] <- tibble(
    species = sp,
    warmdry = warmdry_gradient,
    colonization = calc_colonization_climate(warmdry_gradient, 
                                              species_params$optimum[i],
                                              species_params$tolerance[i],
                                              species_params$max_col[i]),
    extinction = calc_extinction_climate(warmdry_gradient,
                                          species_params$optimum[i],
                                          species_params$tolerance[i]),
    p_equilibrium = calc_equilibrium(colonization, extinction)
  )
}

all_species_curves <- bind_rows(all_curves)

# Plot comparison
p_compare <- ggplot(all_species_curves, aes(x = warmdry, y = p_equilibrium, color = species)) +
  geom_line(linewidth = 1.3) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "gray40") +
  scale_color_manual(values = c("Warm-adapted" = "coral2",
                                 "Cool-adapted" = "darkcyan",
                                 "Generalist" = "purple")) +
  labs(
    title = "Equilibrium Probability: All Species Comparison",
    subtitle = "Each species has different optimal climate conditions",
    x = "WarmDry Index (0 = cool/wet, 1 = warm/dry)",
    y = "Equilibrium Probability p*",
    color = "Species"
  ) +
  theme_minimal() +
  theme(legend.position = "top")

print(p_compare)
ggsave("all_species_response_comparison.png", p_compare, width = 10, height = 6)
cat("Plot saved: all_species_response_comparison.png\n")

# =============================================================================
# PRINT SUMMARY
# =============================================================================

cat("\n=== Warm-Adapted Species Parameters ===\n")
cat("Optimum WarmDry:", warm_params$optimum, "(prefers warm/dry conditions)\n")
cat("Tolerance:", warm_params$tolerance, "(narrow niche)\n")
cat("Max colonization:", warm_params$max_col, "\n")

cat("\n=== Key Climate Thresholds ===\n")
# Find where p* crosses 0.5
threshold_low <- warm_response %>% 
  filter(p_equilibrium >= 0.5) %>% 
  slice_min(warmdry) %>% 
  pull(warmdry)

threshold_high <- warm_response %>% 
  filter(p_equilibrium >= 0.5) %>% 
  slice_max(warmdry) %>% 
  pull(warmdry)

cat("Favorable range (p* > 0.5): WarmDry", threshold_low, "to", threshold_high, "\n")
cat("Peak equilibrium:", max(warm_response$p_equilibrium), "at WarmDry =", warm_params$optimum, "\n")
