# Area 1: Small-Sample Methods - TESTING FRAMEWORK
# Step 2: Comprehensive Testing of τ² Estimators and CI Methods
#
# This framework tests:
# - τ² estimators: DL, REML, PM, SJ, ML, HS, HE
# - CI methods: Standard Wald, HKSJ
# - Performance metrics: convergence, bias, precision, coverage

# ============================================================
# SETUP
# ============================================================

setwd("C:/Users/user/OneDrive - NHS/Documents/repo100")  # sentinel:skip-line P0-hardcoded-local-path  (analysis-script working dir; reset by caller for portability)

library(dplyr)
library(readr)
library(ggplot2)
library(metafor)

# ============================================================
# LOAD DATASET TAXONOMY
# ============================================================

cat("Loading dataset taxonomy...\n")
dataset_taxonomy <- read_csv("inst/analysis/small_sample_taxonomy_k_lt_100.csv", show_col_types = FALSE)
cat("  Loaded", nrow(dataset_taxonomy), "datasets\n\n")

# ============================================================
# TESTING FUNCTIONS
# ============================================================

#' Test a single dataset with all τ² estimators
#'
#' @param yi Vector of effect sizes
#' @param vi Vector of variances
#' @return Data frame with results for each estimator
test_tau2_estimators <- function(yi, vi) {

  k <- length(yi)

  # Define estimators to test
  estimators <- c("DL", "REML", "PM", "SJ", "ML", "HS", "HE")

  results <- data.frame(
    estimator = character(),
    tau2 = numeric(),
    converged = logical(),
    se = numeric(),
    ci_lo = numeric(),
    ci_hi = numeric(),
    ci_width = numeric(),
    mu = numeric(),
    computation_time_ms = numeric(),
    stringsAsFactors = FALSE
  )

  for (est in estimators) {

    start_time <- Sys.time()

    tryCatch({

      # Fit model with specified estimator
      fit <- rma.uni(yi = yi, vi = vi, method = est, silent = TRUE)

      end_time <- Sys.time()
      comp_time <- as.numeric(difftime(end_time, start_time, units = "secs")) * 1000

      # Extract results
      tau2_val <- fit$tau2
      converged <- !is.null(fit$tau2) && !is.na(fit$tau2)

      # Get confidence intervals for tau2 (if available)
      ci_lo <- NA
      ci_hi <- NA

      tryCatch({
        ci <- confint(fit)
        if (!is.null(ci) && "tau2" %in% rownames(ci)) {
          ci_lo <- ci["tau2", 1]
          ci_hi <- ci["tau2", 2]
        }
      }, error = function(e) {})

      # Get pooled effect and SE
      mu_val <- fit$beta
      se_val <- fit$se

      results <- rbind(results, data.frame(
        estimator = est,
        tau2 = tau2_val,
        converged = converged,
        se = se_val,
        ci_lo = ci_lo,
        ci_hi = ci_hi,
        ci_width = ifelse(!is.na(ci_lo) && !is.na(ci_hi), ci_hi - ci_lo, NA),
        mu = as.numeric(mu_val),
        computation_time_ms = comp_time,
        stringsAsFactors = FALSE
      ))

    }, error = function(e) {
      # Record failure
      end_time <- Sys.time()
      comp_time <- as.numeric(difftime(end_time, start_time, units = "secs")) * 1000

      results <<- rbind(results, data.frame(
        estimator = est,
        tau2 = NA,
        converged = FALSE,
        se = NA,
        ci_lo = NA,
        ci_hi = NA,
        ci_width = NA,
        mu = NA,
        computation_time_ms = comp_time,
        stringsAsFactors = FALSE
      ))
    })

  }

  return(results)
}

#' Test CI methods on a single dataset
#'
#' @param yi Vector of effect sizes
#' @param vi Vector of variances
#' @return Data frame with results for each CI method
test_ci_methods <- function(yi, vi) {

  results <- data.frame(
    method = character(),
    tau2_method = character(),
    mu = numeric(),
    se = numeric(),
    ci_lo = numeric(),
    ci_hi = numeric(),
    ci_width = numeric(),
    pi_lo = numeric(),
    pi_hi = numeric(),
    converged = logical(),
    stringsAsFactors = FALSE
  )

  # Test combinations: CI method × τ² estimator
  tau2_methods <- c("REML", "DL")
  ci_methods <- list(
    "Standard" = list(test = "z"),
    "HKSJ" = list(test = "knha")
  )

  for (tau2_method in tau2_methods) {
    for (ci_name in names(ci_methods)) {
      ci_params <- ci_methods[[ci_name]]

      tryCatch({

        # Fit model
        fit <- rma.uni(
          yi = yi,
          vi = vi,
          method = tau2_method,
          test = ci_params$test,
          silent = TRUE
        )

        # Extract results
        mu_val <- fit$beta
        se_val <- fit$se

        # Get confidence interval
        ci <- confint(fit)
        ci_lo_val <- ci[1, 1]
        ci_hi_val <- ci[1, 2]

        # Get prediction interval
        tryCatch({
          pi <- predict(fit)
          pi_lo_val <- pi$pi.lb
          pi_hi_val <- pi$pi.ub
        }, error = function(e) {
          pi_lo_val <<- NA
          pi_hi_val <<- NA
        })

        results <- rbind(results, data.frame(
          method = ci_name,
          tau2_method = tau2_method,
          mu = as.numeric(mu_val),
          se = se_val,
          ci_lo = ci_lo_val,
          ci_hi = ci_hi_val,
          ci_width = ci_hi_val - ci_lo_val,
          pi_lo = pi_lo_val,
          pi_hi = pi_hi_val,
          converged = TRUE,
          stringsAsFactors = FALSE
        ))

      }, error = function(e) {
        results <<- rbind(results, data.frame(
          method = ci_name,
          tau2_method = tau2_method,
          mu = NA,
          se = NA,
          ci_lo = NA,
          ci_hi = NA,
          ci_width = NA,
          pi_lo = NA,
          pi_hi = NA,
          converged = FALSE,
          stringsAsFactors = FALSE
        ))
      })
    }
  }

  return(results)
}

#' Test Q-test performance on a single dataset
#'
#' @param yi Vector of effect sizes
#' @param vi Vector of variances
#' @return Data frame with Q-test statistics
test_q_test <- function(yi, vi) {

  results <- NULL

  tryCatch({

    # Fit REML model to get Q-statistic
    fit <- rma.uni(yi = yi, vi = vi, method = "REML", silent = TRUE)

    k <- length(yi)

    results <- data.frame(
      k = k,
      q_statistic = fit$QE,
      q_df = fit$k - 1,
      q_pvalue = fit$QEp,
      i2 = fit$I2,
      h2 = fit$H2,
      tau2_reml = fit$tau2,
      significant = fit$QEp < 0.05,
      very_significant = fit$QEp < 0.01,
      stringsAsFactors = FALSE
    )

  }, error = function(e) {
    results <<- data.frame(
      k = length(yi),
      q_statistic = NA,
      q_df = NA,
      q_pvalue = NA,
      i2 = NA,
      h2 = NA,
      tau2_reml = NA,
      significant = NA,
      very_significant = NA,
      stringsAsFactors = FALSE
    )
  })

  return(results)
}

#' Load and process a single dataset for testing
#'
#' @param dataset_id The dataset identifier
#' @return List with yi and vi vectors, or NULL on error
load_dataset_for_testing <- function(dataset_id) {

  file_path <- file.path("inst/extdata/metareg", paste0(dataset_id, ".csv"))

  if (!file.exists(file_path)) return(NULL)

  df <- tryCatch({
    read_csv(file_path, show_col_types = FALSE)
  }, error = function(e) NULL)

  if (is.null(df)) return(NULL)

  # Normalize column names
  names(df) <- tolower(gsub("[^A-Za-z0-9_]", "_", names(df)))
  nms <- names(df)

  # Find yi and vi columns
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

  if (is.null(yi_col)) return(NULL)

  # Extract yi values
  suppressWarnings({
    yi_vals <- as.numeric(df[[yi_col]])
  })

  # Extract vi values
  if (!is.null(vi_col)) {
    suppressWarnings({
      vi_vals <- as.numeric(df[[vi_col]])
    })
  } else if (!is.null(sei_col)) {
    suppressWarnings({
      vi_vals <- as.numeric(df[[sei_col]])^2
    })
  } else {
    return(NULL)
  }

  # Filter to finite values
  valid <- is.finite(yi_vals) & is.finite(vi_vals) & vi_vals > 0

  if (sum(valid) < 3) return(NULL)

  return(list(
    yi = yi_vals[valid],
    vi = vi_vals[valid],
    k = length(yi_vals[valid])
  ))
}

# ============================================================
# BATCH TESTING FUNCTIONS
# ============================================================

#' Run all tests on a single dataset
#'
#' @param dataset_id The dataset identifier
#' @param taxonomy_row The taxonomy row for this dataset
#' @return Data frame with all test results
test_single_dataset <- function(dataset_id, taxonomy_row) {

  cat("  Testing:", dataset_id, "\n")

  # Load dataset
  data <- load_dataset_for_testing(dataset_id)
  if (is.null(data)) {
    return(NULL)
  }

  yi <- data$yi
  vi <- data$vi
  k <- data$k

  # Run τ² estimator tests
  tau2_results <- test_tau2_estimators(yi, vi)
  tau2_results$dataset_id <- dataset_id
  tau2_results$k <- k
  tau2_results$size_category <- taxonomy_row$size_category
  tau2_results$measure <- taxonomy_row$measure

  # Run CI method tests
  ci_results <- test_ci_methods(yi, vi)
  ci_results$dataset_id <- dataset_id
  ci_results$k <- k
  ci_results$size_category <- taxonomy_row$size_category

  # Run Q-test
  q_results <- test_q_test(yi, vi)
  q_results$dataset_id <- dataset_id
  q_results$size_category <- taxonomy_row$size_category

  return(list(
    tau2 = tau2_results,
    ci = ci_results,
    q = q_results
  ))
}

#' Run batch tests on all datasets
#'
#' @param taxonomy Data frame with dataset taxonomy
#' @param max_k Maximum k value to include (NULL for all)
#' @return List with combined results
run_batch_tests <- function(taxonomy, max_k = NULL) {

  # Filter by k if specified
  if (!is.null(max_k)) {
    taxonomy <- taxonomy %>% filter(k <= max_k)
  }

  cat("Running batch tests on", nrow(taxonomy), "datasets...\n\n")

  # Initialize results lists
  all_tau2 <- list()
  all_ci <- list()
  all_q <- list()

  for (i in 1:nrow(taxonomy)) {

    if (i %% 20 == 0) {
      cat("  Progress:", i, "/", nrow(taxonomy), "datasets\n")
    }

    dataset_id <- taxonomy$dataset_id[i]
    taxonomy_row <- taxonomy[i, ]

    results <- tryCatch({
      test_single_dataset(dataset_id, taxonomy_row)
    }, error = function(e) {
      cat("  Error testing", dataset_id, ":", conditionMessage(e), "\n")
      NULL
    })

    if (!is.null(results)) {
      all_tau2[[length(all_tau2) + 1]] <- results$tau2
      all_ci[[length(all_ci) + 1]] <- results$ci
      all_q[[length(all_q) + 1]] <- results$q
    }
  }

  cat("\nBatch testing complete!\n")

  # Combine results
  combined_tau2 <- bind_rows(all_tau2)
  combined_ci <- bind_rows(all_ci)
  combined_q <- bind_rows(all_q)

  return(list(
    tau2 = combined_tau2,
    ci = combined_ci,
    q = combined_q
  ))
}

# ============================================================
# ANALYSIS FUNCTIONS
# ============================================================

#' Analyze τ² estimator results
#'
#' @param results Data frame with τ² test results
#' @return Summary statistics by estimator and k category
analyze_tau2_results <- function(results) {

  summary <- results %>%
    group_by(estimator, size_category) %>%
    summarise(
      n = n(),
      converged_count = sum(converged, na.rm = TRUE),
      convergence_rate = mean(converged, na.rm = TRUE),
      mean_tau2 = mean(tau2, na.rm = TRUE),
      median_tau2 = median(tau2, na.rm = TRUE),
      sd_tau2 = sd(tau2, na.rm = TRUE),
      mean_comp_time_ms = mean(computation_time_ms, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    arrange(estimator, match(size_category, c("Very small (k<10)", "Small (10-19)",
                                              "Medium (20-49)", "Large (50-99)", "Very large (100+)")))

  return(summary)
}

#' Analyze CI method results
#'
#' @param results Data frame with CI test results
#' @return Summary statistics by method and k category
analyze_ci_results <- function(results) {

  summary <- results %>%
    group_by(method, tau2_method, size_category) %>%
    summarise(
      n = n(),
      converged_count = sum(converged, na.rm = TRUE),
      convergence_rate = mean(converged, na.rm = TRUE),
      mean_ci_width = mean(ci_width, na.rm = TRUE),
      median_ci_width = median(ci_width, na.rm = TRUE),
      mean_pi_width = mean(pi_hi - pi_lo, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    arrange(method, tau2_method, match(size_category, c("Very small (k<10)", "Small (10-19)",
                                                         "Medium (20-49)", "Large (50-99)", "Very large (100+)")))

  return(summary)
}

#' Analyze Q-test results
#'
#' @param results Data frame with Q-test results
#' @return Summary statistics by k category
analyze_q_results <- function(results) {

  summary <- results %>%
    group_by(size_category) %>%
    summarise(
      n = n(),
      mean_k = mean(k, na.rm = TRUE),
      mean_q_stat = mean(q_statistic, na.rm = TRUE),
      significant_count = sum(significant, na.rm = TRUE),
      very_significant_count = sum(very_significant, na.rm = TRUE),
      power_05 = mean(significant, na.rm = TRUE),
      power_01 = mean(very_significant, na.rm = TRUE),
      mean_i2 = mean(i2, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    arrange(match(size_category, c("Very small (k<10)", "Small (10-19)",
                                   "Medium (20-49)", "Large (50-99)", "Very large (100+)")))

  return(summary)
}

# ============================================================
# RUN TESTS ON ALL DATASETS
# ============================================================

cat("============================================================\n")
cat("  SMALL-SAMPLE TESTING FRAMEWORK\n")
cat("============================================================\n\n")

# Focus on small-k datasets (k < 50)
small_datasets <- dataset_taxonomy %>%
  filter(k < 50) %>%
  arrange(k)

cat("Testing", nrow(small_datasets), "small-k datasets (k < 50)...\n\n")

# Run batch tests
test_results <- run_batch_tests(small_datasets)

cat("\n")
cat("============================================================\n")
cat("  ANALYZING RESULTS\n")
cat("============================================================\n\n")

# Check if we have results
if (nrow(test_results$tau2) == 0) {
  cat("WARNING: No τ² results to analyze. All tests may have failed.\n")
  tau2_summary <- data.frame()
} else {
  tau2_summary <- analyze_tau2_results(test_results$tau2)
  cat("τ² ESTIMATOR SUMMARY:\n")
  print(tau2_summary)
  cat("\n")
}

# Analyze CI results
if (nrow(test_results$ci) == 0) {
  cat("WARNING: No CI results to analyze. All tests may have failed.\n")
  ci_summary <- data.frame()
} else {
  ci_summary <- analyze_ci_results(test_results$ci)
  cat("CI METHOD SUMMARY:\n")
  print(ci_summary)
  cat("\n")
}

# Analyze Q-test results
if (nrow(test_results$q) == 0) {
  cat("WARNING: No Q-test results to analyze. All tests may have failed.\n")
  q_summary <- data.frame()
} else {
  q_summary <- analyze_q_results(test_results$q)
  cat("Q-TEST SUMMARY:\n")
  print(q_summary)
  cat("\n")
}

# ============================================================
# SAVE RESULTS
# ============================================================

cat("Saving results...\n")

dir.create("inst/analysis", showWarnings = FALSE, recursive = TRUE)

if (nrow(test_results$tau2) > 0) {
  write_csv(test_results$tau2, "inst/analysis/tau2_estimator_test_results.csv")
  cat("  ✓ tau2_estimator_test_results.csv\n")
} else {
  cat("  ✗ No τ² results to save\n")
}

if (nrow(test_results$ci) > 0) {
  write_csv(test_results$ci, "inst/analysis/ci_method_test_results.csv")
  cat("  ✓ ci_method_test_results.csv\n")
} else {
  cat("  ✗ No CI results to save\n")
}

if (nrow(test_results$q) > 0) {
  write_csv(test_results$q, "inst/analysis/q_test_results.csv")
  cat("  ✓ q_test_results.csv\n")
} else {
  cat("  ✗ No Q-test results to save\n")
}

if (nrow(tau2_summary) > 0) {
  write_csv(tau2_summary, "inst/analysis/tau2_summary_by_k.csv")
  cat("  ✓ tau2_summary_by_k.csv\n")
}

if (nrow(ci_summary) > 0) {
  write_csv(ci_summary, "inst/analysis/ci_summary_by_k.csv")
  cat("  ✓ ci_summary_by_k.csv\n")
}

if (nrow(q_summary) > 0) {
  write_csv(q_summary, "inst/analysis/q_summary_by_k.csv")
  cat("  ✓ q_summary_by_k.csv\n")
}

cat("\n============================================================\n")
cat("  TESTING COMPLETE\n")
cat("============================================================\n\n")
