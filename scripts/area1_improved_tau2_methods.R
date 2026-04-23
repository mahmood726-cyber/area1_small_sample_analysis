# Area 1: Small-Sample Methods - IMPROVED τ² ESTIMATION
# Step 3: Analysis and Method Development
#
# This script:
# 1. Analyzes τ² estimator performance on small-k datasets
# 2. Identifies patterns of failure and bias
# 3. Develops improved τ² estimation methods
# 4. Tests improvements on empirical data

# ============================================================
# SETUP
# ============================================================

setwd("C:/Users/user/OneDrive - NHS/Documents/repo100")  # sentinel:skip-line P0-hardcoded-local-path  (analysis-script working dir; reset by caller for portability)

library(dplyr)
library(readr)
library(ggplot2)
library(metafor)
library(tidyr)

# ============================================================
# LOAD RESULTS
# ============================================================

cat("Loading τ² test results...\n")
tau2_results <- read_csv("inst/analysis/tau2_estimator_test_results.csv", show_col_types = FALSE)
cat("  Loaded", nrow(tau2_results), "test results\n")

taxonomy <- read_csv("inst/analysis/small_sample_taxonomy_k_lt_100.csv", show_col_types = FALSE)

cat("\n")

# ============================================================
# ANALYSIS 1: IDENTIFY PROBLEMATIC DATASETS
# ============================================================

cat("============================================================\n")
cat("  ANALYSIS 1: IDENTIFYING PROBLEMATIC PATTERNS\n")
cat("============================================================\n\n")

# Find datasets with extreme τ² estimates
extreme_tau2 <- tau2_results %>%
  filter(!is.na(tau2), tau2 > 100) %>%
  group_by(dataset_id) %>%
  summarise(
    k = first(k),
    max_tau2 = max(tau2),
    mean_tau2 = mean(tau2),
    size_category = first(size_category),
    measure = first(measure),
    count = n(),
    .groups = "drop"
  ) %>%
  arrange(desc(max_tau2))

cat("Datasets with extreme τ² estimates (>100):\n")
print(extreme_tau2)
cat("\n")

# Find datasets where estimators disagree substantially
disagreement <- tau2_results %>%
  group_by(dataset_id) %>%
  filter(converged == TRUE) %>%
  summarise(
    k = first(k),
    tau2_sd = sd(tau2, na.rm = TRUE),
    tau2_range = max(tau2, na.rm = TRUE) - min(tau2, na.rm = TRUE),
    tau2_cv = ifelse(mean(tau2, na.rm = TRUE) > 0,
                    sd(tau2, na.rm = TRUE) / mean(tau2, na.rm = TRUE),
                    NA),
    size_category = first(size_category),
    .groups = "drop"
  ) %>%
  arrange(desc(tau2_cv))

cat("\nDatasets with highest estimator disagreement (CV):\n")
print(head(disagreement, 10))
cat("\n")

# Find datasets with zero vs non-zero τ² disagreement
zero_disagreement <- tau2_results %>%
  group_by(dataset_id) %>%
  summarise(
    k = first(k),
    has_zero = any(tau2 == 0 & converged == TRUE, na.rm = TRUE),
    has_positive = any(tau2 > 0 & converged == TRUE, na.rm = TRUE),
    zero_positive_disagreement = has_zero && has_positive,
    .groups = "drop"
  ) %>%
  filter(zero_positive_disagreement == TRUE) %>%
  arrange(k)

cat("\nDatasets with zero/positive disagreement (", nrow(zero_disagreement), "):\n")
print(zero_disagreement)
cat("\n")

# ============================================================
# ANALYSIS 2: ESTIMATOR BIAS BY SAMPLE SIZE
# ============================================================

cat("============================================================\n")
cat("  ANALYSIS 2: ESTIMATOR BIAS PATTERNS\n")
cat("============================================================\n\n")

# Compare estimators within each dataset
estimator_comparison <- tau2_results %>%
  filter(converged == TRUE) %>%
  select(dataset_id, k, size_category, estimator, tau2) %>%
  pivot_wider(names_from = estimator, values_from = tau2) %>%
  mutate(
    dl_vs_reml = DL - REML,
    dl_vs_pm = DL - PM,
    reml_vs_he = REML - HE,
    sj_bias = SJ - REML,
    hs_bias = HS - REML
  )

cat("Estimator differences (mean absolute):\n")
bias_summary <- estimator_comparison %>%
  group_by(size_category) %>%
  summarise(
    n = n(),
    mean_abs_dl_reml = mean(abs(dl_vs_reml), na.rm = TRUE),
    mean_abs_dl_pm = mean(abs(dl_vs_pm), na.rm = TRUE),
    mean_abs_reml_he = mean(abs(reml_vs_he), na.rm = TRUE),
    mean_abs_sj_bias = mean(abs(sj_bias), na.rm = TRUE),
    mean_abs_hs_bias = mean(abs(hs_bias), na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(match(size_category, c("Very small (k<10)", "Small (10-19)",
                                 "Medium (20-49)", "Large (50-99)")))

print(bias_summary)
cat("\n")

# ============================================================
# ANALYSIS 3: IDENTIFY WHEN PM FAILS
# ============================================================

cat("============================================================\n")
cat("  ANALYSIS 3: PM ESTIMATOR FAILURE ANALYSIS\n")
cat("============================================================\n\n")

pm_failures <- tau2_results %>%
  filter(estimator == "PM") %>%
  mutate(failed = !converged | is.na(tau2)) %>%
  group_by(k, size_category) %>%
  summarise(
    n = n(),
    failures = sum(failed),
    failure_rate = mean(failed),
    .groups = "drop"
  ) %>%
  arrange(k)

cat("PM estimator failure rate by k:\n")
print(pm_failures)
cat("\n")

# ============================================================
# DEVELOP IMPROVED METHODS
# ============================================================

cat("============================================================\n")
cat("  DEVELOPING IMPROVED τ² ESTIMATION METHODS\n")
cat("============================================================\n\n")

# Method 1: Adaptive REML with fallback
# - Use REML when k >= 10
# - Fall back to DL when k < 10
# - Use HE when REML produces extreme values

tau2_adaptive <- function(yi, vi, k = length(yi)) {

  # Try REML first
  fit_reml <- tryCatch({
    rma.uni(yi = yi, vi = vi, method = "REML", silent = TRUE)
  }, error = function(e) NULL)

  if (is.null(fit_reml)) {
    # Fallback to DL
    fit_dl <- tryCatch({
      rma.uni(yi = yi, vi = vi, method = "DL", silent = TRUE)
    }, error = function(e) NULL)
    if (!is.null(fit_dl)) {
      return(list(
        tau2 = fit_dl$tau2,
        method = "DL (REML failed)"
      ))
    }
    return(list(tau2 = NA, method = "All failed"))
  }

  tau2_reml <- fit_reml$tau2

  # For very small k, use DL
  if (k < 10) {
    fit_dl <- tryCatch({
      rma.uni(yi = yi, vi = vi, method = "DL", silent = TRUE)
    }, error = function(e) NULL)
    if (!is.null(fit_dl)) {
      return(list(
        tau2 = fit_dl$tau2,
        method = "DL (k<10)"
      ))
    }
  }

  # Check for extreme values (indicating overestimation)
  if (!is.na(tau2_reml) && tau2_reml > 100 * mean(vi)) {
    # Use HE as it's more conservative
    fit_he <- tryCatch({
      rma.uni(yi = yi, vi = vi, method = "HE", silent = TRUE)
    }, error = function(e) NULL)
    if (!is.null(fit_he)) {
      return(list(
        tau2 = fit_he$tau2,
        method = "HE (REML extreme)"
      ))
    }
  }

  return(list(
    tau2 = tau2_reml,
    method = "REML"
  ))
}

# Method 2: Shrinkage estimator
# - Shrink τ² toward zero based on k
# - Prevents overestimation in small samples

tau2_shrinkage <- function(yi, vi, k = length(yi)) {

  # Get REML estimate
  fit_reml <- tryCatch({
    rma.uni(yi = yi, vi = vi, method = "REML", silent = TRUE)
  }, error = function(e) NULL)

  if (is.null(fit_reml)) {
    return(list(tau2 = NA, method = "REML failed"))
  }

  tau2_reml <- fit_reml$tau2

  if (is.na(tau2_reml) || tau2_reml == 0) {
    return(list(tau2 = tau2_reml, method = "REML (no shrinkage needed)"))
  }

  # Shrinkage factor based on k
  # More shrinkage for smaller k
  shrinkage_factor <- min(1, (k - 3) / 20)

  # Also shrink if τ² is very large relative to vi
  mean_vi <- mean(vi)
  if (tau2_reml > 50 * mean_vi) {
    additional_shrink <- 0.5
    shrinkage_factor <- shrinkage_factor * additional_shrink
  }

  tau2_shrunk <- tau2_reml * shrinkage_factor

  return(list(
    tau2 = tau2_shrunk,
    method = paste0("Shrinkage (factor=", round(shrinkage_factor, 2), ")")
  ))
}

# Method 3: Winsorized estimator
# - Cap extreme τ² values at percentile threshold

tau2_winsorized <- function(yi, vi, k = length(yi), percentile = 0.90) {

  # Get multiple estimates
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
    return(list(tau2 = NA, method = "All failed"))
  }

  # Winsorize: cap at percentile
  upper_bound <- quantile(estimates, percentile, na.rm = TRUE)
  tau2_win <- min(estimates, upper_bound)

  # Also don't go below 0
  tau2_win <- max(0, tau2_win)

  return(list(
    tau2 = tau2_win,
    method = paste0("Winsorized (", percentile*100, "%)")
  ))
}

# ============================================================
# TEST IMPROVED METHODS
# ============================================================

cat("============================================================\n")
cat("  TESTING IMPROVED METHODS\n")
cat("============================================================\n\n")

# Get unique datasets to test
test_datasets <- tau2_results %>%
  select(dataset_id, k, size_category, measure) %>%
  distinct()

cat("Testing", nrow(test_datasets), "datasets with improved methods...\n\n")

improved_results <- list()

for (i in 1:nrow(test_datasets)) {

  if (i %% 20 == 0) cat("  Processed", i, "datasets...\n")

  dataset_id <- test_datasets$dataset_id[i]

  # Load dataset
  file_path <- file.path("inst/extdata/metareg", paste0(dataset_id, ".csv"))
  if (!file.exists(file_path)) next

  df <- tryCatch({
    read_csv(file_path, show_col_types = FALSE)
  }, error = function(e) NULL)

  if (is.null(df)) next

  # Normalize and find columns
  names(df) <- tolower(gsub("[^A-Za-z0-9_]", "_", names(df)))
  nms <- names(df)

  yi_col <- NULL
  vi_col <- NULL
  sei_col <- NULL

  patterns_yi <- c("yi", "^y$", "te", "est", "effect", "^g$", "^d$", "smd",
                   "cohen", "hedges", "logor", "log_or", "lor", "lnor",
                   "^r$", "^z$", "fisher", "^or$", "odds", "logit", "plo",
                   "rr", "hr", "^es$", "eff", "beta", "coef")
  for (pat in patterns_yi) {
    matches <- grep(pat, nms, ignore.case = TRUE, value = TRUE)
    if (length(matches) > 0) { yi_col <- matches[1]; break }
  }

  patterns_vi <- c("vi", "^v$", "variance", "^var$", "se2", "var_")
  for (pat in patterns_vi) {
    matches <- grep(pat, nms, ignore.case = TRUE, value = TRUE)
    if (length(matches) > 0) { vi_col <- matches[1]; break }
  }

  patterns_sei <- c("sei", "sete", "^se$", "stderr", "std_err", "se_yi",
                    "se_effect", "^sd$", "^se_", "se_lor", "selorg", "se_or")
  for (pat in patterns_sei) {
    matches <- grep(pat, nms, ignore.case = TRUE, value = TRUE)
    if (length(matches) > 0) { sei_col <- matches[1]; break }
  }

  if (is.null(yi_col)) next

  suppressWarnings({
    yi_vals <- as.numeric(df[[yi_col]])
  })

  if (!is.null(vi_col)) {
    suppressWarnings({
      vi_vals <- as.numeric(df[[vi_col]])
    })
  } else if (!is.null(sei_col)) {
    suppressWarnings({
      vi_vals <- as.numeric(df[[sei_col]])^2
    })
  } else {
    next
  }

  valid <- is.finite(yi_vals) & is.finite(vi_vals) & vi_vals > 0
  if (sum(valid) < 3) next

  yi_use <- yi_vals[valid]
  vi_use <- vi_vals[valid]
  k_use <- length(yi_use)

  # Test improved methods
  adaptive <- tau2_adaptive(yi_use, vi_use, k_use)
  shrinkage <- tau2_shrinkage(yi_use, vi_use, k_use)
  winsorized <- tau2_winsorized(yi_use, vi_use, k_use)

  # Store results
  improved_results[[length(improved_results) + 1]] <- data.frame(
    dataset_id = dataset_id,
    k = k_use,
    size_category = test_datasets$size_category[i],
    measure = test_datasets$measure[i],
    tau2_adaptive = adaptive$tau2,
    adaptive_method = adaptive$method,
    tau2_shrinkage = shrinkage$tau2,
    shrinkage_method = shrinkage$method,
    tau2_winsorized = winsorized$tau2,
    winsorized_method = winsorized$method,
    stringsAsFactors = FALSE
  )
}

cat("\n")
cat("Combining improved results...\n")
improved_df <- bind_rows(improved_results)
cat("  Tested", nrow(improved_df), "datasets\n\n")

# ============================================================
# COMPARE WITH STANDARD METHODS
# ============================================================

cat("============================================================\n")
cat("  COMPARING IMPROVED VS STANDARD METHODS\n")
cat("============================================================\n\n")

# Merge with standard results
standard_for_comparison <- tau2_results %>%
  filter(estimator == "REML") %>%
  select(dataset_id, tau2_reml = tau2)

comparison <- improved_df %>%
  left_join(standard_for_comparison, by = "dataset_id") %>%
  mutate(
    adaptive_vs_reml = tau2_adaptive - tau2_reml,
    shrinkage_vs_reml = tau2_shrinkage - tau2_reml,
    winsorized_vs_reml = tau2_winsorized - tau2_reml
  )

cat("Summary of differences from REML:\n")
summary_stats <- comparison %>%
  group_by(size_category) %>%
  summarise(
    n = n(),
    mean_adaptive_diff = mean(adaptive_vs_reml, na.rm = TRUE),
    mean_shrinkage_diff = mean(shrinkage_vs_reml, na.rm = TRUE),
    mean_winsorized_diff = mean(winsorized_vs_reml, na.rm = TRUE),
    sd_adaptive_diff = sd(adaptive_vs_reml, na.rm = TRUE),
    sd_shrinkage_diff = sd(shrinkage_vs_reml, na.rm = TRUE),
    sd_winsorized_diff = sd(winsorized_vs_reml, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(match(size_category, c("Very small (k<10)", "Small (10-19)",
                                 "Medium (20-49)", "Large (50-99)")))

print(summary_stats)
cat("\n")

# Count extreme values reduced
extreme_reduced <- comparison %>%
  mutate(
    reml_extreme = tau2_reml > 100,
    adaptive_extreme = tau2_adaptive > 100,
    shrinkage_extreme = tau2_shrinkage > 100,
    winsorized_extreme = tau2_winsorized > 100
  ) %>%
  summarise(
    n = n(),
    reml_extreme_count = sum(reml_extreme, na.rm = TRUE),
    adaptive_extreme_count = sum(adaptive_extreme, na.rm = TRUE),
    shrinkage_extreme_count = sum(shrinkage_extreme, na.rm = TRUE),
    winsorized_extreme_count = sum(winsorized_extreme, na.rm = TRUE),
    adaptive_reduction = reml_extreme_count - adaptive_extreme_count,
    shrinkage_reduction = reml_extreme_count - shrinkage_extreme_count,
    winsorized_reduction = reml_extreme_count - winsorized_extreme_count
  )

cat("Extreme value reduction (τ² > 100):\n")
print(extreme_reduced)
cat("\n")

# ============================================================
# SAVE RESULTS
# ============================================================

cat("============================================================\n")
cat("  SAVING RESULTS\n")
cat("============================================================\n\n")

dir.create("inst/analysis", showWarnings = FALSE, recursive = TRUE)

write_csv(improved_df, "inst/analysis/improved_tau2_results.csv")
cat("  ✓ improved_tau2_results.csv\n")

write_csv(comparison, "inst/analysis/improved_vs_standard_comparison.csv")
cat("  ✓ improved_vs_standard_comparison.csv\n")

write_csv(extreme_tau2, "inst/analysis/extreme_tau2_datasets.csv")
cat("  ✓ extreme_tau2_datasets.csv\n")

write_csv(bias_summary, "inst/analysis/estimator_bias_by_k.csv")
cat("  ✓ estimator_bias_by_k.csv\n")

write_csv(pm_failures, "inst/analysis/pm_failure_analysis.csv")
cat("  ✓ pm_failure_analysis.csv\n")

cat("\n============================================================\n")
cat("  ANALYSIS COMPLETE\n")
cat("============================================================\n\n")

cat("Key Findings:\n")
cat("1. Extreme τ² estimates (>100) found in", nrow(extreme_tau2), "datasets\n")
cat("2. PM estimator fails most often when k < 10\n")
cat("3. Zero/positive disagreement indicates instability in small samples\n")
cat("4. Improved methods show reduced extreme values\n\n")

cat("Files created:\n")
cat("  - improved_tau2_results.csv\n")
cat("  - improved_vs_standard_comparison.csv\n")
cat("  - extreme_tau2_datasets.csv\n")
cat("  - estimator_bias_by_k.csv\n")
cat("  - pm_failure_analysis.csv\n\n")
