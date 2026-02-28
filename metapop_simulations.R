# =============================================================================
# Metapopulation Model Simulations
# Demonstrating Talluto et al. 2017 Framework
# =============================================================================

source("metapop_model.R")
library(ggplot2)

# =============================================================================
# SIMULATION 1: Single Site Dynamics
# Show how occupancy probability converges to equilibrium
# =============================================================================

cat("\n========================================\n")
cat("SIMULATION 1: Single Site Dynamics\n")
cat("========================================\n")

# Three scenarios with different c/e ratios
scenarios <- tibble(
  scenario = c("Favorable (c > e)", "Unfavorable (c < e)", "Balanced (c ≈ e)"),
  colonization = c(0.3, 0.1, 0.2),
  extinction = c(0.1, 0.3, 0.2)
)

# Calculate equilibria
scenarios <- scenarios %>%
  mutate(
    p_equilibrium = calc_equilibrium(colonization, extinction),
    relaxation_time = calc_relaxation_time(colonization, extinction)
  )

cat("\nScenario Parameters:\n")
print(scenarios)

# Simulate dynamics for each scenario
n_steps <- 50
dynamics_list <- list()

for (i in 1:nrow(scenarios)) {
  # Start from absence (p0 = 0)
  p_from_absent <- simulate_dynamics(
    p0 = 0, 
    colonization = scenarios$colonization[i],
    extinction = scenarios$extinction[i],
    n_steps = n_steps
  )
  
  # Start from presence (p0 = 1)
  p_from_present <- simulate_dynamics(
    p0 = 1,
    colonization = scenarios$colonization[i],
    extinction = scenarios$extinction[i],
    n_steps = n_steps
  )
  
  dynamics_list[[i]] <- tibble(
    time = rep(0:n_steps, 2),
    occupancy = c(p_from_absent, p_from_present),
    start = rep(c("From Absent", "From Present"), each = n_steps + 1),
    scenario = scenarios$scenario[i],
    equilibrium = scenarios$p_equilibrium[i]
  )
}

dynamics_df <- bind_rows(dynamics_list)

# Plot
p1 <- ggplot(dynamics_df, aes(x = time, y = occupancy, color = start)) +
  geom_line(linewidth = 1) +
  geom_hline(aes(yintercept = equilibrium), linetype = "dashed", color = "gray40") +
  facet_wrap(~scenario) +
  labs(
    title = "Simulation 1: Convergence to Equilibrium",
    subtitle = "Dashed line = equilibrium p* = c/(c+e)",
    x = "Time Steps",
    y = "Occupancy Probability",
    color = "Initial State"
  ) +
  theme_minimal() +
  theme(legend.position = "bottom") +
  scale_y_continuous(limits = c(0, 1))

print(p1)
ggsave("sim1_dynamics.png", p1, width = 10, height = 4)
cat("\nPlot saved: sim1_dynamics.png\n")

# =============================================================================
# SIMULATION 2: Landscape Classification
# Show distribution of disequilibrium states across environmental gradient
# =============================================================================

cat("\n========================================\n")
cat("SIMULATION 2: Landscape Classification\n")
cat("========================================\n")

set.seed(123)
n_sites <- 500

# Create landscape with environmental gradient
landscape <- tibble(
  site_id = 1:n_sites,
  # Temperature gradient (e.g., latitude or elevation) with noise
  temperature = seq(0, 30, length.out = n_sites) + rnorm(n_sites, 0, 1)
)

# Define species with thermal optimum at 20°C
# Colonization peaks at optimum, extinction increases away from optimum
landscape <- landscape %>%
  mutate(
    # Colonization: bell curve centered at 20°C
    colonization = 0.4 * exp(-0.02 * (temperature - 20)^2),
    # Extinction: U-shaped, minimum at 20°C
    extinction = 0.1 + 0.01 * (temperature - 20)^2,
    # Cap probabilities
    colonization = pmin(pmax(colonization, 0.01), 0.99),
    extinction = pmin(pmax(extinction, 0.01), 0.99)
  )

# Calculate equilibrium
landscape <- landscape %>%
  mutate(
    p_equilibrium = calc_equilibrium(colonization, extinction)
  )

# Simulate current presence with some disequilibrium
# Species is "lagging" behind - present in cooler areas, absent in warmer
landscape <- landscape %>%
  mutate(
    # Historical distribution centered at 15°C (cooler)
    historical_prob = 0.8 * exp(-0.03 * (temperature - 12)^2),
    present = rbinom(n_sites, 1, historical_prob) == 1
  )

# Classify
landscape <- landscape %>%
  mutate(
    state = classify_disequilibrium(colonization, extinction, present),
    disequilibrium = calc_disequilibrium(colonization, extinction, present),
    is_nucleus = identify_nuclei(colonization, extinction, present = present)
  )

# Summary
cat("\nState Distribution:\n")
print(table(landscape$state))

cat("\nState by Temperature Zone:\n")
landscape %>%
  mutate(temp_zone = cut(temperature, breaks = c(-Inf, 10, 20, Inf),
                          labels = c("Cold (<10°C)", "Optimal (10-20°C)", "Warm (>20°C)"))) %>%
  count(temp_zone, state) %>%
  pivot_wider(names_from = state, values_from = n, values_fill = 0) %>%
  print()

# Plot landscape
p2a <- ggplot(landscape, aes(x = temperature, y = p_equilibrium)) +
  geom_line(color = "blue", linewidth = 1) +
  geom_point(aes(y = as.numeric(present), color = state), alpha = 0.5, size = 2) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "gray50") +
  labs(
    title = "Simulation 2: Species Distribution Along Temperature Gradient",
    subtitle = "Blue line = equilibrium probability; Points = current presence (1) or absence (0)",
    x = "Temperature (°C)",
    y = "Probability / Presence",
    color = "State"
  ) +
  theme_minimal() +
  scale_color_manual(values = c(
    "extinction_debt" = "red",
    "colonization_credit" = "green",
    "stable_presence" = "blue",
    "stable_absence" = "gray"
  ))

print(p2a)
ggsave("sim2_landscape.png", p2a, width = 10, height = 5)
cat("\nPlot saved: sim2_landscape.png\n")

# =============================================================================
# SIMULATION 3: Climate Change Scenario
# Show how range shifts create extinction debt and colonization credit
# =============================================================================

cat("\n========================================\n")
cat("SIMULATION 3: Climate Change Scenario\n")
cat("========================================\n")

set.seed(456)
n_sites <- 200

# Create spatial gradient (e.g., latitude)
climate_data <- tibble(
  site_id = 1:n_sites,
  latitude = seq(30, 50, length.out = n_sites)
)

# Historical climate (before warming)
climate_data <- climate_data %>%
  mutate(
    temp_historical = 25 - 0.5 * (latitude - 30),  # Cooler at higher latitudes
    # Species optimum at 15°C
    col_historical = 0.3 * exp(-0.05 * (temp_historical - 15)^2),
    ext_historical = 0.1 + 0.005 * (temp_historical - 15)^2,
    p_eq_historical = calc_equilibrium(col_historical, ext_historical)
  )

# Current climate (+2°C warming)
climate_data <- climate_data %>%
  mutate(
    temp_current = temp_historical + 2,
    col_current = 0.3 * exp(-0.05 * (temp_current - 15)^2),
    ext_current = 0.1 + 0.005 * (temp_current - 15)^2,
    p_eq_current = calc_equilibrium(col_current, ext_current)
  )

# Historical presence (at equilibrium with historical climate)
climate_data <- climate_data %>%
  mutate(
    present = rbinom(n_sites, 1, p_eq_historical) == 1
  )

# Classify based on current climate
climate_data <- climate_data %>%
  mutate(
    state = classify_disequilibrium(col_current, ext_current, present),
    disequilibrium = calc_disequilibrium(col_current, ext_current, present)
  )

cat("\nClimate Change Impact:\n")
print(table(climate_data$state))

cat("\nDisequilibrium by Latitude:\n")
climate_data %>%
  mutate(lat_zone = cut(latitude, breaks = c(30, 37, 43, 50),
                         labels = c("South (30-37°)", "Central (37-43°)", "North (43-50°)"))) %>%
  group_by(lat_zone) %>%
  summarise(
    n_sites = n(),
    extinction_debt = sum(state == "extinction_debt"),
    colonization_credit = sum(state == "colonization_credit"),
    mean_diseq = mean(disequilibrium),
    .groups = "drop"
  ) %>%
  print()

# Plot
p3 <- ggplot(climate_data, aes(x = latitude)) +
  geom_ribbon(aes(ymin = 0, ymax = p_eq_historical), fill = "lightblue", alpha = 0.5) +
  geom_line(aes(y = p_eq_historical, color = "Historical Equilibrium"), linewidth = 1) +
  geom_line(aes(y = p_eq_current, color = "Current Equilibrium"), linewidth = 1) +
  geom_point(aes(y = as.numeric(present), shape = state), size = 2, alpha = 0.7) +
  labs(
    title = "Simulation 3: Climate Change Creates Disequilibrium",
    subtitle = "Species distribution lags behind shifting climate optimum",
    x = "Latitude (°N)",
    y = "Equilibrium Probability / Presence",
    color = "Climate",
    shape = "Current State"
  ) +
  theme_minimal() +
  scale_color_manual(values = c("Historical Equilibrium" = "blue", 
                                 "Current Equilibrium" = "red")) +
  theme(legend.position = "right")

print(p3)
ggsave("sim3_climate_change.png", p3, width = 10, height = 5)
cat("\nPlot saved: sim3_climate_change.png\n")

# =============================================================================
# SIMULATION 4: Relaxation Time and Lag Effects
# Show how slow dynamics lead to persistent disequilibrium
# =============================================================================

cat("\n========================================\n")
cat("SIMULATION 4: Relaxation Time Effects\n")
cat("========================================\n")

# Compare fast vs slow dynamics
fast_dynamics <- tibble(
  type = "Fast (annual plants)",
  colonization = 0.4,
  extinction = 0.3
)

slow_dynamics <- tibble(
  type = "Slow (trees)",
  colonization = 0.05,
  extinction = 0.02
)

dynamics_comparison <- bind_rows(fast_dynamics, slow_dynamics) %>%
  mutate(
    p_equilibrium = calc_equilibrium(colonization, extinction),
    relaxation_time = calc_relaxation_time(colonization, extinction)
  )

cat("\nDynamics Comparison:\n")
print(dynamics_comparison)

# Simulate both starting from 0
n_steps <- 100
sim_fast <- simulate_dynamics(0, 0.4, 0.3, n_steps)
sim_slow <- simulate_dynamics(0, 0.05, 0.02, n_steps)

relax_df <- tibble(
  time = rep(0:n_steps, 2),
  occupancy = c(sim_fast, sim_slow),
  type = rep(c("Fast (τ = 1.4 years)", "Slow (τ = 14 years)"), each = n_steps + 1)
)

p4 <- ggplot(relax_df, aes(x = time, y = occupancy, color = type)) +
  geom_line(linewidth = 1.2) +
  geom_hline(yintercept = 0.4/0.7, linetype = "dashed", color = "purple", alpha = 0.7) +
  geom_hline(yintercept = 0.05/0.07, linetype = "dashed", color = "darkgreen", alpha = 0.7) +
  annotate("text", x = 80, y = 0.4/0.7 + 0.05, label = "Fast equilibrium", size = 3) +
  annotate("text", x = 80, y = 0.05/0.07 + 0.05, label = "Slow equilibrium", size = 3) +
  labs(
    title = "Simulation 4: Relaxation Time Determines Lag Duration",
    subtitle = "Slow dynamics (trees) take much longer to reach equilibrium",
    x = "Time (years)",
    y = "Occupancy Probability",
    color = "Species Type"
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")

print(p4)
ggsave("sim4_relaxation.png", p4, width = 8, height = 5)
cat("\nPlot saved: sim4_relaxation.png\n")

# =============================================================================
# SIMULATION 5: Identifying Nuclei for Conservation
# =============================================================================

cat("\n========================================\n")
cat("SIMULATION 5: Identifying Nuclei\n")
cat("========================================\n")

set.seed(789)
n_sites <- 300

# Create landscape with current and future climate
nuclei_data <- tibble(
  site_id = 1:n_sites,
  x = runif(n_sites, 0, 100),
  y = runif(n_sites, 0, 100)
)

# Temperature increases from south to north
nuclei_data <- nuclei_data %>%
  mutate(
    temp_current = 10 + 0.15 * y + rnorm(n_sites, 0, 1),
    temp_future = temp_current + 3  # +3°C warming
  )

# Species with optimum at 18°C
nuclei_data <- nuclei_data %>%
  mutate(
    # Current conditions
    col_current = 0.25 * exp(-0.03 * (temp_current - 18)^2),
    ext_current = 0.08 + 0.003 * (temp_current - 18)^2,
    p_eq_current = calc_equilibrium(col_current, ext_current),
    
    # Future conditions
    col_future = 0.25 * exp(-0.03 * (temp_future - 18)^2),
    ext_future = 0.08 + 0.003 * (temp_future - 18)^2,
    p_eq_future = calc_equilibrium(col_future, ext_future)
  )

# Current presence (some disequilibrium)
nuclei_data <- nuclei_data %>%
  mutate(
    present = rbinom(n_sites, 1, pmin(p_eq_current * 1.2, 1)) == 1
  )

# Identify nuclei
nuclei_data <- nuclei_data %>%
  mutate(
    is_nucleus = identify_nuclei(
      col_current, ext_current,
      col_future, ext_future,
      present
    ),
    state = classify_disequilibrium(col_current, ext_current, present)
  )

cat("\nNuclei Summary:\n")
cat("Total sites:", n_sites, "\n")
cat("Currently present:", sum(nuclei_data$present), "\n
")
cat("Identified as nuclei:", sum(nuclei_data$is_nucleus), "\n")

cat("\nNuclei characteristics:\n")
nuclei_data %>%
  group_by(is_nucleus) %>%
  summarise(
    n = n(),
    mean_p_eq_current = mean(p_eq_current),
    mean_p_eq_future = mean(p_eq_future),
    mean_y = mean(y),  # Latitude proxy
    .groups = "drop"
  ) %>%
  print()

# Plot spatial distribution
p5 <- ggplot(nuclei_data, aes(x = x, y = y)) +
  geom_point(aes(color = state, shape = is_nucleus), size = 2, alpha = 0.7) +
  scale_shape_manual(values = c("FALSE" = 1, "TRUE" = 17),
                     labels = c("Not Nucleus", "Nucleus")) +
  scale_color_manual(values = c(
    "extinction_debt" = "red",
    "colonization_credit" = "green", 
    "stable_presence" = "blue",
    "stable_absence" = "gray70"
  )) +
  labs(
    title = "Simulation 5: Spatial Distribution of Nuclei",
    subtitle = "Triangles = nuclei (present, favorable now, improving in future)",
    x = "Easting",
    y = "Northing (warmer →)",
    color = "State",
    shape = "Nucleus"
  ) +
  theme_minimal() +
  theme(legend.position = "right")

print(p5)
ggsave("sim5_nuclei_map.png", p5, width = 9, height = 7)
cat("\nPlot saved: sim5_nuclei_map.png\n")

# Plot temperature on landscape
p5b <- ggplot(nuclei_data, aes(x = x, y = y, color = temp_current)) +
  geom_point(size = 2.5) +
  scale_color_viridis_c(option = "plasma", name = "Temperature\n(current)") +
  labs(
    title = "Temperature Distribution Across Landscape",
    subtitle = "Warmer temperatures at higher latitudes (northward)",
    x = "Easting",
    y = "Northing"
  ) +
  theme_minimal()

print(p5b)
ggsave("sim5_temperature_map.png", p5b, width = 8, height = 7)
cat("\nPlot saved: sim5_temperature_map.png\n")

# Combined plot: temperature + nuclei overlay
p5c <- ggplot(nuclei_data, aes(x = x, y = y)) +
  geom_point(aes(color = temp_current), size = 2.5, alpha = 0.7) +
  geom_point(data = filter(nuclei_data, is_nucleus), 
             shape = 17, size = 3, color = "black") +
  scale_color_viridis_c(option = "plasma", name = "Temperature") +
  labs(
    title = "Nuclei Locations on Temperature Landscape",
    subtitle = "Black triangles = nuclei (favorable now and improving)",
    x = "Easting",
    y = "Northing"
  ) +
  theme_minimal()

print(p5c)
ggsave("sim5_temp_nuclei_combined.png", p5c, width = 8, height = 7)
cat("\nPlot saved: sim5_temp_nuclei_combined.png\n")

# =============================================================================
# SUMMARY
# =============================================================================

cat("\n========================================\n")
cat("SIMULATION SUMMARY\n")
cat("========================================\n")
cat("
Key Insights from Talluto et al. 2017 Framework:

1. EQUILIBRIUM: p* = c/(c+e) determines expected long-term occupancy
   
2. DISEQUILIBRIUM STATES:
   - Extinction debt: Species present where conditions are unfavorable
   - Colonization credit: Species absent where conditions are favorable
   
3. RELAXATION TIME: τ = 1/(c+e) determines how fast equilibrium is reached
   - Trees have slow dynamics → long-lasting disequilibrium
   - Annual plants have fast dynamics → quick equilibration
   
4. CLIMATE CHANGE creates disequilibrium:
   - Southern range: extinction debt (too warm now)
   - Northern range: colonization credit (newly suitable)
   
5. NUCLEI: Key sites for range expansion
   - Currently occupied
   - Favorable conditions now (c > e)
   - Conditions improving in future

Output files created:
- sim1_dynamics.png
- sim2_landscape.png  
- sim3_climate_change.png
- sim4_relaxation.png
- sim5_nuclei_map.png
")
