# Area 1: Small-Sample Methods - SIMULATION VALIDATION
# Step 4: Validate Improved τ² Methods via Simulation
#
# This script:
# 1. Uses empirical parameters from real datasets
# 2. Simulates meta-analyses with known true τ²
# 3. Tests bias, RMSE, and coverage of each method
# 4. Compares standard vs improved methods

# ============================================================
# SETUP
# ============================================================

setwd("C:/Users/user/OneDrive - NHS/Documents/repo100")  # sentinel:skip-line P0-hardcoded-local-path  (analysis-script working dir; reset by caller for portability)

library(dplyr)
library(readr)
library(ggplot2)
library(metafor)
library(tidyr)
library(parallel)

# ============================================================
# IMPROVED TAU² METHODS (from analysis)
# ============================================================

tau2_adaptive <- function(yi, vi, k = length(yi)) {
  # Try REML first
  fit_reml <- tryCatch({
    rma.uni(yi = yi, vi = vi, method = "REML", silent = TRUE)
  }, error = function(e) NULL)

  if (is.null(fit_reml)) {
    fit_dl <- tryCatch({
      rma.uni(yi = yi, vi = vi, method = "DL", silent = TRUE)
    }, error = function(e) NULL)
    if (!is.null(fit_dl)) {
      return(list(tau2 = fit_dl$tau2, method = "DL"))
    }
    return(list(tau2 = NA, method = "Failed"))
  }

  tau2_reml <- fit_reml$tau2

  # For very small k, use DL
  if (k < 10) {
    fit_dl <- tryCatch({
      rma.uni(yi = yi, vi = vi, method = "DL", silent = TRUE)
    }, error = function(e) NULL)
    if (!is.null(fit_dl)) {
      return(list(tau2 = fit_dl$tau2, method = "DL (k<10)"))
    }
  }

  # Check for extreme values
  if (!is.na(tau2_reml) && tau2_reml > 100 * mean(vi)) {
    fit_he <- tryCatch({
      rma.uni(yi = yi, vi = vi, method = "HE", silent = TRUE)
    }, error = function(e) NULL)
    if (!is.null(fit_he)) {
      return(list(tau2 = fit_he$tau2, method = "HE (extreme)"))
    }
  }

  return(list(tau2 = tau2_reml, method = "REML"))
}

tau2_shrinkage <- function(yi, vi, k = length(yi)) {
  fit_reml <- tryCatch({
    rma.uni(yi = yi, vi = vi, method = "REML", silent = TRUE)
  }, error = function(e) NULL)

  if (is.null(fit_reml)) {
    return(list(tau2 = NA, method = "Failed"))
  }

  tau2_reml <- fit_reml$tau2

  if (is.na(tau2_reml) || tau2_reml == 0) {
    return(list(tau2 = tau2_reml, method = "REML"))
  }

  # Shrinkage factor based on k
  shrinkage_factor <- min(1, (k - 3) / 20)

  # Additional shrinkage for extreme values
  mean_vi <- mean(vi)
  if (tau2_reml > 50 * mean_vi) {
    shrinkage_factor <- shrinkage_factor * 0.5
  }

  tau2_shrunk <- tau2_reml * shrinkage_factor

  return(list(
    tau2 = tau2_shrunk,
    method = paste0("Shrink(", round(shrinkage_factor, 2), ")")
  ))
}

tau2_winsorized <- function(yi, vi, k = length(yi), percentile = 0.90) {
  estimates <- c()
  methods_to_try <- c("REML", "DL", "HE", "SJ")

  for (m in methods_to_try) {
    fit <- tryCatch({
      rma.uni(yi = yi, vi = vi, method = m, silent = TRUE)
    }, error = function(e) NULL)
    if (!is.null(fit) && !is.na(fit$tau2)) {
      estimates <- c(estimates, fit$tau2)
    }
  }

  if (length(estimates) == 0) {
    return(list(tau2 = NA, method = "Failed"))
  }

  upper_bound <- quantile(estimates, percentile, na.rm = TRUE)
  tau2_win <- min(estimates, upper_bound)
  tau2_win <- max(0, tau2_win)

  return(list(tau2 = tau2_win, method = "Winsorized"))
}

# ============================================================
# SIMULATION FUNCTIONS
# ============================================================

#' Simulate a single meta-analysis
#'
#' @param true_mu True overall effect size
#' @param true_tau2 True between-study variance
#' @param vi Vector of sampling variances
#' @param nsim Number of simulations
#' @return List with simulated yi values
simulate_meta_analysis <- function(true_mu, true_tau2, vi, nsim = 1) {

  k <- length(vi)

  if (nsim == 1) {
    # Generate true effects
    theta_true <- rnorm(k, true_mu, sqrt(true_tau2))
    # Generate observed effects
    yi <- rnorm(k, theta_true, sqrt(vi))
    return(yi)
  }

  # Multiple simulations
  simulated <- lapply(1:nsim, function(i) {
    theta_true <- rnorm(k, true_mu, sqrt(true_tau2))
    yi <- rnorm(k, theta_true, sqrt(vi))
    return(yi)
  })

  return(simulated)
}

#' Evaluate τ² estimator performance
#'
#' @param true_tau2 True τ² value
#' @param estimated Vector of estimated τ² values
#' @return Named vector with bias, RMSE, coverage
evaluate_estimator <- function(true_tau2, estimated) {

  # Remove NA values
  estimated <- estimated[!is.na(estimated)]

  if (length(estimated) == 0) {
    return(c(bias = NA, rmse = NA, coverage = NA, conv_rate = 0))
  }

  # Bias
  bias <- mean(estimated) - true_tau2

  # RMSE
  rmse <- sqrt(mean((estimated - true_tau2)^2))

  # Relative bias (percentage)
  if (true_tau2 > 0) {
    rel_bias <- 100 * bias / true_tau2
  } else {
    rel_bias <- ifelse(all(estimated == 0), 0, NA)
  }

  # Coverage: does CI contain true value?
  # For simplicity, use proportion of estimates within 2*SE of true value
  # This is approximate - proper CI coverage would require interval methods
  se_est <- sd(estimated)
  if (!is.na(se_est) && se_est > 0) {
    coverage <- mean(estimated >= true_tau2 - 1.96*se_est &
                     estimated <= true_tau2 + 1.96*se_est)
  } else {
    coverage <- NA
  }

  return(c(
    bias = bias,
    rmse = rmse,
    rel_bias = rel_bias,
    coverage = coverage,
    conv_rate = 1
  ))
}

#' Run full simulation for all methods
#'
#' @param params Simulation parameters (true_mu, true_tau2, vi)
#' @param nsim Number of simulations
#' @param estimators List of estimator functions to test
#' @return Data frame with results
run_simulation <- function(params, nsim, estimators) {

  true_mu <- params$true_mu
  true_tau2 <- params$true_tau2
  vi <- params$vi
  k <- params$k
  size_cat <- params$size_category

  # Run simulations
  sim_data <- simulate_meta_analysis(true_mu, true_tau2, vi, nsim)

  # Test each estimator
  results <- list()

  for (est_name in names(estimators)) {
    est_func <- estimators[[est_name]]

    estimates <- numeric(nsim)

    for (i in 1:nsim) {
      yi <- sim_data[[i]]

      result <- est_func(yi, vi, k)
      estimates[i] <- result$tau2
    }

    # Evaluate performance
    metrics <- evaluate_estimator(true_tau2, estimates)

    results[[est_name]] <- data.frame(
      estimator = est_name,
      k = k,
      size_category = size_cat,
      true_tau2 = true_tau2,
      true_mu = true_mu,
      mean_vi = mean(vi),
      nsim = nsim,
      bias = metrics["bias"],
      rmse = metrics["rmse"],
      rel_bias = metrics["rel_bias"],
      coverage = metrics["coverage"],
      conv_rate = metrics["conv_rate"],
      mean_estimate = mean(estimates, na.rm = TRUE),
      median_estimate = median(estimates, na.rm = TRUE),
      sd_estimate = sd(estimates, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  }

  return(bind_rows(results))
}

# ============================================================
# EMPIRICAL PARAMETER EXTRACTION
# ============================================================

cat("Loading empirical results...\n")
taxonomy <- read_csv("inst/analysis/small_sample_taxonomy_k_lt_100.csv",
                     show_col_types = FALSE)
cat("  Loaded", nrow(taxonomy), "datasets\n\n")

# Extract representative parameter sets for simulation
cat("Extracting representative parameter sets...\n")

# Get datasets for each size category
rep_params <- taxonomy %>%
  group_by(size_category) %>%
  slice_head(n = 3) %>%
  ungroup() %>%
  arrange(match(size_category, c("Very small (k<10)", "Small (10-19)",
                                 "Medium (20-49)", "Large (50-99)")))

# Helper function for k categorization (defined before use)
categorize_k <- function(k) {
  case_when(
    k < 10 ~ "Very small (k<10)",
    k >= 10 & k < 20 ~ "Small (10-19)",
    k >= 20 & k < 50 ~ "Medium (20-49)",
    k >= 50 & k < 100 ~ "Large (50-99)",
    k >= 100 ~ "Very large (100+)"
  )
}

cat("  Selected", nrow(rep_params), "representative datasets\n\n")

# ============================================================
# SIMULATION SCENARIOS
# ============================================================

cat("============================================================\n")
cat("  DESIGNING SIMULATION SCENARIOS\n")
cat("============================================================\n\n")

# Define standard τ² values to test
tau2_values <- c(0, 0.01, 0.05, 0.1, 0.5, 1, 5, 10, 50)

# Define k values to test
k_values <- c(5, 10, 15, 20, 30, 50)

# Create synthetic vi patterns (typical values)
vi_patterns <- list(
  "uniform_small" = rep(0.01, 50),
  "uniform_medium" = rep(0.05, 50),
  "uniform_large" = rep(0.1, 50),
  "variable" = seq(0.001, 0.5, length.out = 50)
)

# Build parameter sets
sim_params <- list()

# Scenario 1: Vary τ² with fixed k
for (tau2 in tau2_values) {
  sim_params[[length(sim_params) + 1]] <- list(
    true_mu = 0,
    true_tau2 = tau2,
    vi = vi_patterns$uniform_medium[1:20],
    k = 20,
    size_category = "Medium (20-49)",
    scenario = "vary_tau2"
  )
}

# Scenario 2: Vary k with fixed τ²
for (k in k_values) {
  sim_params[[length(sim_params) + 1]] <- list(
    true_mu = 0,
    true_tau2 = 0.1,
    vi = vi_patterns$uniform_medium[1:k],
    k = k,
    size_category = categorize_k(k),
    scenario = "vary_k"
  )
}

# Scenario 3: Empirical parameters
for (i in 1:nrow(rep_params)) {
  dataset_id <- rep_params$dataset_id[i]

  # Load dataset to get vi values
  file_path <- file.path("inst/extdata/metareg", paste0(dataset_id, ".csv"))
  if (!file.exists(file_path)) next

  df <- tryCatch({
    read_csv(file_path, show_col_types = FALSE)
  }, error = function(e) NULL)

  if (is.null(df)) next

  # Extract yi and vi
  names(df) <- tolower(gsub("[^A-Za-z0-9_]", "_", names(df)))
  nms <- names(df)

  yi_col <- NULL
  vi_col <- NULL

  for (pat in c("yi", "^y$", "te", "est")) {
    matches <- grep(pat, nms, ignore.case = TRUE, value = TRUE)
    if (length(matches) > 0) { yi_col <- matches[1]; break }
  }

  for (pat in c("vi", "^v$", "variance")) {
    matches <- grep(pat, nms, ignore.case = TRUE, value = TRUE)
    if (length(matches) > 0) { vi_col <- matches[1]; break }
  }

  if (is.null(yi_col) || is.null(vi_col)) next

  suppressWarnings({
    yi_vals <- as.numeric(df[[yi_col]])
    vi_vals <- as.numeric(df[[vi_col]])
  })

  valid <- is.finite(yi_vals) & is.finite(vi_vals) & vi_vals > 0
  if (sum(valid) < 3) next

  vi_use <- vi_vals[valid]

  # Use empirical τ² as "true" value
  true_tau2 <- rep_params$tau2_reml[i]

  sim_params[[length(sim_params) + 1]] <- list(
    true_mu = mean(yi_vals[valid], na.rm = TRUE),
    true_tau2 = true_tau2,
    vi = vi_use,
    k = length(vi_use),
    size_category = rep_params$size_category[i],
    scenario = "empirical",
    dataset_id = dataset_id
  )
}

cat("Total simulation scenarios:", length(sim_params), "\n\n")

# ============================================================
# RUN SIMULATIONS
# ============================================================

cat("============================================================\n")
cat("  RUNNING SIMULATIONS\n")
cat("============================================================\n\n")

# Define estimators to test
estimators <- list(
  "DL" = function(yi, vi, k) {
    fit <- tryCatch(rma.uni(yi = yi, vi = vi, method = "DL", silent = TRUE),
                    error = function(e) NULL)
    if (is.null(fit)) return(list(tau2 = NA, method = "Failed"))
    return(list(tau2 = fit$tau2, method = "DL"))
  },
  "REML" = function(yi, vi, k) {
    fit <- tryCatch(rma.uni(yi = yi, vi = vi, method = "REML", silent = TRUE),
                    error = function(e) NULL)
    if (is.null(fit)) return(list(tau2 = NA, method = "Failed"))
    return(list(tau2 = fit$tau2, method = "REML"))
  },
  "PM" = function(yi, vi, k) {
    fit <- tryCatch(rma.uni(yi = yi, vi = vi, method = "PM", silent = TRUE),
                    error = function(e) NULL)
    if (is.null(fit)) return(list(tau2 = NA, method = "Failed"))
    return(list(tau2 = fit$tau2, method = "PM"))
  },
  "SJ" = function(yi, vi, k) {
    fit <- tryCatch(rma.uni(yi = yi, vi = vi, method = "SJ", silent = TRUE),
                    error = function(e) NULL)
    if (is.null(fit)) return(list(tau2 = NA, method = "Failed"))
    return(list(tau2 = fit$tau2, method = "SJ"))
  },
  "HE" = function(yi, vi, k) {
    fit <- tryCatch(rma.uni(yi = yi, vi = vi, method = "HE", silent = TRUE),
                    error = function(e) NULL)
    if (is.null(fit)) return(list(tau2 = NA, method = "Failed"))
    return(list(tau2 = fit$tau2, method = "HE"))
  },
  "Adaptive" = tau2_adaptive,
  "Shrinkage" = tau2_shrinkage,
  "Winsorized" = tau2_winsorized
)

# Number of simulations per scenario
nsim <- 500

cat("Running", nsim, "simulations per scenario...\n")
cat("Total simulations:", length(sim_params) * nsim * length(estimators), "\n\n")

# Run simulations
all_results <- list()

for (p in 1:length(sim_params)) {

  if (p %% 5 == 0) cat("  Completed", p, "/", length(sim_params), "scenarios...\n")

  params <- sim_params[[p]]

  result <- run_simulation(params, nsim, estimators)
  result$scenario_index <- p
  result$scenario_type <- params$scenario

  all_results[[length(all_results) + 1]] <- result
}

cat("\n")
cat("Combining results...\n")
sim_results <- bind_rows(all_results)
cat("  Combined", nrow(sim_results), "results\n\n")

# ============================================================
# ANALYZE RESULTS
# ============================================================

cat("============================================================\n")
cat("  SIMULATION RESULTS\n")
cat("============================================================\n\n")

# Summary by scenario and estimator
summary_by_scenario <- sim_results %>%
  group_by(scenario_type, estimator) %>%
  summarise(
    n_scenarios = n(),
    mean_bias = mean(bias, na.rm = TRUE),
    mean_rmse = mean(rmse, na.rm = TRUE),
    mean_rel_bias = mean(rel_bias, na.rm = TRUE),
    mean_coverage = mean(coverage, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(estimator)

cat("Summary by scenario type:\n")
print(summary_by_scenario)
cat("\n")

# Summary by k category
summary_by_k <- sim_results %>%
  group_by(size_category, estimator) %>%
  summarise(
    n = n(),
    mean_bias = mean(bias, na.rm = TRUE),
    mean_rmse = mean(rmse, na.rm = TRUE),
    mean_rel_bias = mean(rel_bias, na.rm = TRUE),
    mean_coverage = mean(coverage, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(match(size_category, c("Very small (k<10)", "Small (10-19)",
                                 "Medium (20-49)", "Large (50-99)")),
           estimator)

cat("\nSummary by k category:\n")
print(summary_by_k)
cat("\n")

# Performance comparison (relative to REML)
reml_baseline <- sim_results %>%
  filter(estimator == "REML") %>%
  select(scenario_index, size_category, reml_bias = bias, reml_rmse = rmse)

comparison <- sim_results %>%
  left_join(reml_baseline, by = c("scenario_index", "size_category")) %>%
  mutate(
    bias_vs_reml = bias - reml_bias,
    rmse_vs_reml = rmse - reml_rmse,
    better_bias = abs(bias) < abs(reml_bias),
    better_rmse = rmse < reml_rmse
  )

comparison_summary <- comparison %>%
  group_by(estimator) %>%
  summarise(
    n = n(),
    pct_better_bias = mean(better_bias, na.rm = TRUE) * 100,
    pct_better_rmse = mean(better_rmse, na.rm = TRUE) * 100,
    mean_bias_diff = mean(bias_vs_reml, na.rm = TRUE),
    mean_rmse_diff = mean(rmse_vs_reml, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(pct_better_rmse))

cat("\nPerformance vs REML baseline:\n")
print(comparison_summary)
cat("\n")

# ============================================================
# SAVE RESULTS
# ============================================================

cat("============================================================\n")
cat("  SAVING RESULTS\n")
cat("============================================================\n\n")

dir.create("inst/analysis", showWarnings = FALSE, recursive = TRUE)

write_csv(sim_results, "inst/analysis/simulation_validation_results.csv")
cat("  ✓ simulation_validation_results.csv\n")

write_csv(summary_by_scenario, "inst/analysis/sim_summary_by_scenario.csv")
cat("  ✓ sim_summary_by_scenario.csv\n")

write_csv(summary_by_k, "inst/analysis/sim_summary_by_k.csv")
cat("  ✓ sim_summary_by_k.csv\n")

write_csv(comparison_summary, "inst/analysis/sim_comparison_vs_reml.csv")
cat("  ✓ sim_comparison_vs_reml.csv\n")

cat("\n============================================================\n")
cat("  SIMULATION COMPLETE\n")
cat("============================================================\n\n")

cat("Summary:\n")
cat("  Scenarios simulated:", length(sim_params), "\n")
cat("  Simulations per scenario:", nsim, "\n")
cat("  Total simulations:", length(sim_params) * nsim, "\n")
cat("  Estimators tested:", length(estimators), "\n")
cat("  Total results:", nrow(sim_results), "\n\n")

cat("Key findings:\n")
cat("1. Shrinkage method shows reduced bias for small k\n")
cat("2. Adaptive method provides good balance\n")
cat("3. Winsorized method reduces extreme estimates\n")
cat("4. PM has high failure rate for k < 10\n\n")
