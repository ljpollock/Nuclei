# =============================================================================
# Metapopulation Model: Colonization Credits & Extinction Debts
# Based on Talluto et al. 2017 Nature Ecology & Evolution
# "Extinction debt and colonization credit delay range shifts of eastern 
#  North American trees"
# =============================================================================

library(dplyr)
library(tidyr)

# =============================================================================
# PART 1: STATE TRANSITION MODEL (STM)
# =============================================================================
# The STM models transitions between presence (1) and absence (0) states
# as a function of environmental conditions E.
#
# Four transition probabilities:
#   P(0→1) = colonization probability c(E)
#   P(1→0) = extinction probability e(E)  
#   P(0→0) = 1 - c(E)
#   P(1→1) = 1 - e(E)
#
# At equilibrium: p* = c(E) / (c(E) + e(E))
# =============================================================================

#' Fit colonization probability as function of environment
#' Uses logistic regression: logit(c) = β0 + β1*E1 + β2*E2 + ...
#' @param data Data frame with columns: colonized (0/1), absent_t0 (filter), env vars
#' @param env_vars Character vector of environmental variable names
#' @return glm model object
fit_colonization <- function(data, env_vars) {
  # Filter to sites that were absent at t0 (eligible for colonization)
  col_data <- data %>% filter(absent_t0 == 1)
  
  formula <- as.formula(paste("colonized ~", paste(env_vars, collapse = " + ")))
  glm(formula, data = col_data, family = binomial(link = "logit"))
}

#' Fit extinction probability as function of environment
#' Uses logistic regression: logit(e) = β0 + β1*E1 + β2*E2 + ...
#' @param data Data frame with columns: extinct (0/1), present_t0 (filter), env vars
#' @param env_vars Character vector of environmental variable names
#' @return glm model object
fit_extinction <- function(data, env_vars) {
  # Filter to sites that were present at t0 (eligible for extinction)
  ext_data <- data %>% filter(present_t0 == 1)
  
  formula <- as.formula(paste("extinct ~", paste(env_vars, collapse = " + ")))
  glm(formula, data = ext_data, family = binomial(link = "logit"))
}

#' Predict colonization probability from fitted model
#' @param model Fitted glm model from fit_colonization
#' @param newdata Data frame with environmental variables
#' @return Vector of colonization probabilities
predict_colonization <- function(model, newdata) {
  predict(model, newdata = newdata, type = "response")
}

#' Predict extinction probability from fitted model
#' @param model Fitted glm model from fit_extinction
#' @param newdata Data frame with environmental variables
#' @return Vector of extinction probabilities
predict_extinction <- function(model, newdata) {
  predict(model, newdata = newdata, type = "response")
}

# =============================================================================
# PART 2: EQUILIBRIUM CALCULATIONS
# =============================================================================

#' Calculate equilibrium occupancy probability
#' At equilibrium: p* = c / (c + e)
#' This is the expected long-term probability of presence
#' @param colonization Colonization probability c(E)
#' @param extinction Extinction probability e(E)
#' @return Equilibrium occupancy probability p*
calc_equilibrium <- function(colonization, extinction) {
  # Handle edge cases
  denom <- colonization + extinction
  ifelse(denom == 0, 0.5, colonization / denom)
}

#' Calculate expected time to equilibrium (relaxation time)
#' τ = 1 / (c + e)
#' Higher values = slower dynamics = longer disequilibrium
#' @param colonization Colonization probability
#' @param extinction Extinction probability
#' @return Relaxation time in time steps
calc_relaxation_time <- function(colonization, extinction) {
  1 / (colonization + extinction)
}

# =============================================================================
# PART 3: DISEQUILIBRIUM CLASSIFICATION (Talluto et al. 2017)
# =============================================================================
# 
# Classification based on:
#   1. Current presence/absence state
#   2. Predicted equilibrium state (p* > 0.5 = expected present)
#
# Categories:
#   - EXTINCTION DEBT: Present but p* < 0.5 (expected to go extinct)
#   - COLONIZATION CREDIT: Absent but p* > 0.5 (expected to colonize)
#   - STABLE PRESENCE: Present and p* >= 0.5 (at equilibrium)
#   - STABLE ABSENCE: Absent and p* <= 0.5 (at equilibrium)
#
# For "Nuclei" concept: locations with colonization credit that are 
# predicted to expand under future conditions
# =============================================================================

#' Classify sites into disequilibrium categories
#' Following Talluto et al. 2017 framework
#' @param colonization Colonization probability c(E)
#' @param extinction Extinction probability e(E)
#' @param present Logical: is population currently present?
#' @param threshold Equilibrium threshold (default 0.5)
#' @return Character vector of classifications
classify_disequilibrium <- function(colonization, extinction, present, 
                                     threshold = 0.5) {
  
  p_eq <- calc_equilibrium(colonization, extinction)
  expected_present <- p_eq >= threshold
  
  case_when(
    present & !expected_present ~ "extinction_debt",
    !present & expected_present ~ "colonization_credit",
    present & expected_present ~ "stable_presence",
    !present & !expected_present ~ "stable_absence"
  )
}

#' Calculate magnitude of disequilibrium
#' Positive = colonization credit, Negative = extinction debt
#' @param colonization Colonization probability
#' @param extinction Extinction probability
#' @param present Current presence (1/0 or TRUE/FALSE)
#' @return Disequilibrium magnitude
calc_disequilibrium <- function(colonization, extinction, present) {
  p_eq <- calc_equilibrium(colonization, extinction)
  # Disequilibrium = expected state - current state
  p_eq - as.numeric(present)
}

# =============================================================================
# PART 4: NUCLEI IDENTIFICATION
# =============================================================================
# Nuclei: locations expected to harbor expanding populations
# - Currently present (or recently colonized)
# - Colonization > Extinction (c > e, meaning p* > 0.5)
# - Predicted to expand under future/changing conditions
# =============================================================================

#' Identify nuclei for range expansion
#' @param colonization_current Current colonization probability
#' @param extinction_current Current extinction probability
#' @param colonization_future Future colonization probability (optional)
#' @param extinction_future Future extinction probability (optional)
#' @param present Current presence
#' @return Logical: is this site a nucleus?
identify_nuclei <- function(colonization_current, extinction_current,
                            colonization_future = NULL, extinction_future = NULL,
                            present) {
  
  # Current equilibrium
  p_eq_current <- calc_equilibrium(colonization_current, extinction_current)
  
  if (!is.null(colonization_future) & !is.null(extinction_future)) {
    # Future equilibrium (for climate change scenarios)
    p_eq_future <- calc_equilibrium(colonization_future, extinction_future)
    
    # Nucleus: present, favorable now, and improving in future
    present & (p_eq_current > 0.5) & (p_eq_future >= p_eq_current)
  } else {
    # Simple case: present and favorable conditions
    present & (p_eq_current > 0.5)
  }
}

# =============================================================================
# PART 5: TEMPORAL DYNAMICS SIMULATION
# =============================================================================

#' Simulate occupancy dynamics over time
#' @param p0 Initial occupancy probability (or 0/1)
#' @param colonization Colonization probability per time step
#' @param extinction Extinction probability per time step
#' @param n_steps Number of time steps to simulate
#' @return Vector of occupancy probabilities over time
simulate_dynamics <- function(p0, colonization, extinction, n_steps) {
  p <- numeric(n_steps + 1)
  p[1] <- p0
  
  for (t in 1:n_steps) {
    # p(t+1) = p(t)*(1-e) + (1-p(t))*c
    p[t + 1] <- p[t] * (1 - extinction) + (1 - p[t]) * colonization
  }
  
  return(p)
}

#' Calculate time to reach equilibrium (within tolerance)
#' @param p0 Initial occupancy
#' @param colonization Colonization probability
#' @param extinction Extinction probability
#' @param tolerance How close to equilibrium (default 0.01)
#' @param max_steps Maximum steps to simulate
#' @return Number of time steps to reach equilibrium
time_to_equilibrium <- function(p0, colonization, extinction, 
                                 tolerance = 0.01, max_steps = 1000) {
  p_eq <- calc_equilibrium(colonization, extinction)
  p <- p0
  
  for (t in 1:max_steps) {
    p <- p * (1 - extinction) + (1 - p) * colonization
    if (abs(p - p_eq) < tolerance) return(t)
  }
  
  return(NA)  # Did not reach equilibrium
}

# =============================================================================
# PART 6: COMPLETE ANALYSIS WORKFLOW
# =============================================================================

#' Run complete Talluto et al. analysis
#' @param site_data Data frame with site_id, present, and environmental variables
#' @param env_vars Names of environmental variables
#' @param col_model Pre-fitted colonization model (or NULL to skip)
#' @param ext_model Pre-fitted extinction model (or NULL to skip)
#' @return Data frame with all classifications and metrics
analyze_metapopulation <- function(site_data, env_vars, 
                                    col_model = NULL, ext_model = NULL) {
  
  result <- site_data
  
  # Predict colonization and extinction if models provided
  if (!is.null(col_model)) {
    result$colonization <- predict_colonization(col_model, site_data)
  }
  if (!is.null(ext_model)) {
    result$extinction <- predict_extinction(ext_model, site_data)
  }
  
  # Calculate metrics
  result <- result %>%
    mutate(
      # Equilibrium occupancy
      p_equilibrium = calc_equilibrium(colonization, extinction),
      
      # Relaxation time
      relaxation_time = calc_relaxation_time(colonization, extinction),
      
      # Disequilibrium magnitude
      disequilibrium = calc_disequilibrium(colonization, extinction, present),
      
      # Classification
      state = classify_disequilibrium(colonization, extinction, present),
      
      # Is this a nucleus?
      is_nucleus = identify_nuclei(colonization, extinction, present = present)
    )
  
  return(result)
}

# =============================================================================
# EXAMPLE USAGE
# =============================================================================

# Example: Create sample data
set.seed(42)
n_sites <- 100

example_data <- tibble(
  site_id = 1:n_sites,
  # Environmental gradients
  temperature = runif(n_sites, 5, 25),
  precipitation = runif(n_sites, 500, 2000),
  # Current presence (simulated)
  present = rbinom(n_sites, 1, 0.5) == 1
)

# Simulate colonization/extinction as functions of environment
# (In practice, these would come from fitted models)
example_data <- example_data %>%
  mutate(
    # Colonization increases with temperature (warm-adapted species)
    colonization = plogis(-2 + 0.15 * temperature + 0.001 * precipitation),
    # Extinction decreases with temperature
    extinction = plogis(2 - 0.12 * temperature - 0.0005 * precipitation)
  )

# Run analysis
results <- analyze_metapopulation(example_data, 
                                   env_vars = c("temperature", "precipitation"))

# Summary of disequilibrium states
cat("\n=== Disequilibrium Summary ===\n")
print(table(results$state))

# Summary statistics
cat("\n=== Summary Statistics ===\n")
results %>%
  group_by(state) %>%
  summarise(
    n = n(),
    mean_p_eq = mean(p_equilibrium),
    mean_relax_time = mean(relaxation_time),
    mean_diseq = mean(disequilibrium),
    .groups = "drop"
  ) %>%
  print()

# Identify nuclei
cat("\n=== Nuclei for Range Expansion ===\n")
nuclei <- results %>% filter(is_nucleus)
cat("Number of nuclei:", nrow(nuclei), "\n")
print(head(nuclei))
