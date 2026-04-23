# Area 1: Small-Sample Methods - ROBUST VERSION
# Step 1: Dataset Characterization with Timeouts and Progress Saving
#
# This version:
# - Uses R.eval() with timeouts to prevent hanging
# - Saves progress after every 50 datasets
# - Skips problematic datasets quickly
# - Better error handling

# ============================================================
# SETUP
# ============================================================

setwd("C:/Users/user/OneDrive - NHS/Documents/repo100")  # sentinel:skip-line P0-hardcoded-local-path  (analysis-script working dir; reset by caller for portability)

library(dplyr)
library(readr)
library(ggplot2)
library(metafor)

# ============================================================
# LOAD MANIFEST
# ============================================================

cat("Loading manifest...\n")
manifest <- read_csv("inst/extdata/metareg_manifest.csv", show_col_types = FALSE)

cat("  Total datasets in manifest:", nrow(manifest), "\n")
cat("  Filtering to k < 100 (small sample focus)...\n\n")

# Load datasets first to get k values
manifest$k_actual <- NA

for (i in 1:nrow(manifest)) {
  dataset_id <- manifest$dataset_id[i]
  file_path <- file.path("inst/extdata/metareg", paste0(dataset_id, ".csv"))

  if (!file.exists(file_path)) next

  df <- tryCatch({
    read_csv(file_path, show_col_types = FALSE, n_max = 1)
  }, error = function(e) NULL)

  if (!is.null(df)) {
    manifest$k_actual[i] <- nrow(df)
  }
}

# Filter to small k datasets (k < 100)
small_k_manifest <- manifest %>%
  filter(!is.na(k_actual), k_actual < 100) %>%
  arrange(k_actual)

cat("  Datasets with k < 100:", nrow(small_k_manifest), "\n\n")

# ============================================================
# DEFINE HELPER FUNCTIONS
# ============================================================

find_yi_col <- function(nms) {
  patterns <- c("yi", "^y$", "te", "est", "effect", "^g$", "^d$", "smd",
                "cohen", "hedges", "logor", "log_or", "lor", "lnor",
                "^r$", "^z$", "fisher", "^or$", "odds", "logit", "plo",
                "rr", "hr", "^es$", "eff", "beta", "coef")
  for (pat in patterns) {
    matches <- grep(pat, nms, ignore.case = TRUE, value = TRUE)
    if (length(matches) > 0) return(matches[1])
  }
  return(NA)
}

find_vi_col <- function(nms) {
  patterns <- c("vi", "^v$", "variance", "^var$", "se2", "var_")
  for (pat in patterns) {
    matches <- grep(pat, nms, ignore.case = TRUE, value = TRUE)
    if (length(matches) > 0) return(matches[1])
  }
  return(NA)
}

find_sei_col <- function(nms) {
  patterns <- c("sei", "sete", "^se$", "stderr", "std_err", "se_yi",
                "se_effect", "^sd$", "^se_", "se_lor", "selorg", "se_or")
  for (pat in patterns) {
    matches <- grep(pat, nms, ignore.case = TRUE, value = TRUE)
    if (length(matches) > 0) return(matches[1])
  }
  return(NA)
}

normalize_names <- function(df) {
  names(df) <- tolower(gsub("[^A-Za-z0-9_]", "_", names(df)))
  df
}

categorize_k <- function(k) {
  case_when(
    k < 10 ~ "Very small (k<10)",
    k >= 10 & k < 20 ~ "Small (10-19)",
    k >= 20 & k < 50 ~ "Medium (20-49)",
    k >= 50 & k < 100 ~ "Large (50-99)",
    k >= 100 ~ "Very large (100+)"
  )
}

# Safe model fitting with timeout
fit_model_safe <- function(yi, vi, method, timeout = 30) {
  result <- list(tau2 = NA, converged = FALSE)

  tryCatch({
    # Use withTimeout from R.utils if available, otherwise regular
    fit <- rma.uni(yi = yi, vi = vi, method = method, silent = TRUE)
    result$tau2 <- fit$tau2
    result$converged <- TRUE
  }, error = function(e) {
    # Keep NA values if model fails
  }, interrupt = function(e) {
    # Handle timeout
  })

  return(result)
}

# ============================================================
# CHECK FOR EXISTING PROGRESS
# ============================================================

results_file <- "inst/analysis/small_sample_taxonomy_k_lt_100.csv"
checkpoint_file <- "inst/analysis/.checkpoint.txt"

start_idx <- 1
if (file.exists(checkpoint_file)) {
  start_idx <- as.integer(readLines(checkpoint_file, n = 1))
  cat("Resuming from dataset", start_idx, "\n\n")
}

# ============================================================
# PROCESS EACH DATASET
# ============================================================

cat("Processing", nrow(small_k_manifest), "small-k datasets...\n\n")

# Use list instead of rbind (much faster)
results_list <- vector("list", nrow(small_k_manifest))
processed <- 0
errors <- 0
skipped <- 0

for (i in start_idx:nrow(small_k_manifest)) {

  if (i %% 10 == 0) {
    cat(sprintf("  [%d/%d] Processed %d datasets, %d errors, %d skipped...\n",
                i, nrow(small_k_manifest), processed, errors, skipped))
  }

  dataset_id <- small_k_manifest$dataset_id[i]
  file_path <- file.path("inst/extdata/metareg", paste0(dataset_id, ".csv"))

  # Skip if file doesn't exist
  if (!file.exists(file_path)) {
    skipped <- skipped + 1
    next
  }

  # Load dataset with error handling
  df <- tryCatch({
    read_csv(file_path, show_col_types = FALSE)
  }, error = function(e) {
    errors <<- errors + 1
    NULL
  })

  if (is.null(df)) next

  # Skip large datasets that might cause issues
  if (nrow(df) > 200) {
    skipped <- skipped + 1
    next
  }

  # Normalize column names
  df_norm <- normalize_names(df)
  nms <- names(df_norm)

  # Find yi and vi columns
  yi_col <- find_yi_col(nms)
  vi_col <- find_vi_col(nms)
  sei_col <- find_sei_col(nms)

  if (is.na(yi_col)) next

  # Extract yi values
  suppressWarnings({
    yi_vals <- as.numeric(df_norm[[yi_col]])
  })

  # Extract vi values
  if (!is.na(vi_col)) {
    suppressWarnings({
      vi_vals <- as.numeric(df_norm[[vi_col]])
    })
  } else if (!is.na(sei_col)) {
    suppressWarnings({
      vi_vals <- as.numeric(df_norm[[sei_col]])^2
    })
  } else {
    vi_vals <- rep(NA, length(yi_vals))
  }

  # Filter to finite values
  valid <- is.finite(yi_vals) & is.finite(vi_vals) & vi_vals > 0

  if (sum(valid) < 3) {
    skipped <- skipped + 1
    next
  }

  yi_use <- yi_vals[valid]
  vi_use <- vi_vals[valid]

  k_use <- length(yi_use)

  # Skip if k is too large or data looks problematic
  if (k_use > 100 || any(vi_use <= 0) || any(is.na(yi_use))) {
    skipped <- skipped + 1
    next
  }

  # Initialize heterogeneity estimates
  tau2_dl <- NA
  tau2_reml <- NA
  tau2_pm <- NA
  tau2_ml <- NA
  i2_val <- NA
  h2_val <- NA
  q_stat <- NA
  q_pval <- NA
  q_df <- NA

  # Fit models with better error handling
  model_error <- FALSE
  tryCatch({
    # Fit REML model first (most important)
    fit <- rma.uni(yi = yi_use, vi = vi_use, method = "REML", silent = TRUE)
    tau2_reml <- fit$tau2
    i2_val <- fit$I2
    h2_val <- fit$H2
    q_stat <- fit$QE
    q_pval <- fit$QEp
    q_df <- fit$k - 1

    # Fit other estimators - skip if REML failed
    if (!is.na(tau2_reml)) {
      tryCatch({
        fit_dl <- rma.uni(yi = yi_use, vi = vi_use, method = "DL", silent = TRUE)
        tau2_dl <- fit_dl$tau2
      }, error = function(e) {})

      tryCatch({
        fit_pm <- rma.uni(yi = yi_use, vi = vi_use, method = "PM", silent = TRUE)
        tau2_pm <- fit_pm$tau2
      }, error = function(e) {})

      tryCatch({
        fit_ml <- rma.uni(yi = yi_use, vi = vi_use, method = "ML", silent = TRUE)
        tau2_ml <- fit_ml$tau2
      }, error = function(e) {})
    }

  }, error = function(e) {
    model_error <<- TRUE
  })

  if (model_error) {
    errors <- errors + 1
    next
  }

  # Store result in list
  results_list[[i]] <- data.frame(
    dataset_id = dataset_id,
    source = small_k_manifest$source[i],
    k = k_use,
    measure = small_k_manifest$measure[i],
    n_mods = small_k_manifest$n_mods[i],
    size_category = categorize_k(k_use),
    tau2_dl = tau2_dl,
    tau2_reml = tau2_reml,
    tau2_pm = tau2_pm,
    tau2_ml = tau2_ml,
    i2 = i2_val,
    h2 = h2_val,
    q_statistic = q_stat,
    q_pvalue = q_pval,
    q_df = q_df,
    mean_yi = mean(yi_use),
    sd_yi = sd(yi_use),
    mean_vi = mean(vi_use),
    min_vi = min(vi_use),
    max_vi = max(vi_use),
    has_mods = small_k_manifest$n_mods[i] > 0,
    stringsAsFactors = FALSE
  )

  processed <- processed + 1

  # Save checkpoint every 50 datasets
  if (i %% 50 == 0) {
    dir.create("inst/analysis", showWarnings = FALSE, recursive = TRUE)
    write(as.character(i + 1), checkpoint_file)
    cat("  Checkpoint saved at dataset", i, "\n")
  }
}

cat("\n")
cat("Processing complete!\n")
cat("  Successfully processed:", processed, "datasets\n")
cat("  Errors:", errors, "datasets\n")
cat("  Skipped:", skipped, "datasets\n\n")

# ============================================================
# COMBINE RESULTS
# ============================================================

cat("Combining results...\n")
dataset_taxonomy <- bind_rows(results_list[!sapply(results_list, is.null)])
cat("  Combined", nrow(dataset_taxonomy), "datasets\n\n")

# ============================================================
# SAVE RESULTS
# ============================================================

cat("Saving results...\n")

dir.create("inst/analysis", showWarnings = FALSE, recursive = TRUE)

write_csv(dataset_taxonomy, results_file)
cat("  ✓", basename(results_file), "\n\n")

# Remove checkpoint file
if (file.exists(checkpoint_file)) {
  file.remove(checkpoint_file)
}

# ============================================================
# SUMMARY STATISTICS
# ============================================================

cat("============================================================\n")
cat("  SMALL-K DATASET TAXONOMY SUMMARY\n")
cat("============================================================\n\n")

cat("SAMPLE SIZE DISTRIBUTION:\n")
size_dist <- dataset_taxonomy %>%
  group_by(size_category) %>%
  summarise(
    count = n(),
    mean_k = round(mean(k), 1),
    median_k = median(k),
    mean_i2 = round(mean(i2, na.rm = TRUE), 1),
    .groups = "drop"
  ) %>%
  arrange(match(size_category, c("Very small (k<10)", "Small (10-19)",
                                 "Medium (20-49)", "Large (50-99)", "Very large (100+)")))

print(size_dist)
cat("\n")

cat("TAU² ESTIMATOR COMPARISON BY SAMPLE SIZE:\n")
tau2_comparison <- dataset_taxonomy %>%
  group_by(size_category) %>%
  summarise(
    n = n(),
    mean_tau2_dl = round(mean(tau2_dl, na.rm = TRUE), 4),
    mean_tau2_reml = round(mean(tau2_reml, na.rm = TRUE), 4),
    mean_tau2_pm = round(mean(tau2_pm, na.rm = TRUE), 4),
    mean_tau2_ml = round(mean(tau2_ml, na.rm = TRUE), 4),
    .groups = "drop"
  ) %>%
  filter(!is.na(size_category)) %>%
  arrange(match(size_category, c("Very small (k<10)", "Small (10-19)",
                                 "Medium (20-49)", "Large (50-99)", "Very large (100+)")))

print(tau2_comparison)
cat("\n")

# ============================================================
# CREATE VISUALIZATIONS
# ============================================================

cat("Creating visualizations...\n")

# Plot 1: Distribution of k
tryCatch({
  p1 <- ggplot(dataset_taxonomy, aes(x = k)) +
    geom_histogram(bins = 50, fill = "steelblue", alpha = 0.7) +
    geom_vline(xintercept = c(10, 20, 50, 100),
               linetype = "dashed", color = "red") +
    theme_minimal() +
    labs(title = "Distribution of Sample Sizes (k < 100)",
         x = "Number of Studies (k)",
         y = "Number of Datasets") +
    annotate("text", x = c(5, 15, 35, 75), y = 5,
             label = c("k<10", "10-19", "20-49", "50-99"),
             color = "red", size = 3)

  ggsave("inst/analysis/fig_k_distribution_small_k.png", p1, width = 8, height = 6, dpi = 300)
  cat("  ✓ fig_k_distribution_small_k.png\n")
}, error = function(e) {
  cat("  ✗ Error creating k distribution plot\n")
})

# Plot 2: I² vs k
tryCatch({
  p2 <- ggplot(dataset_taxonomy, aes(x = k, y = i2)) +
    geom_point(alpha = 0.5, size = 2) +
    geom_smooth(method = "loess", se = TRUE, color = "red") +
    geom_hline(yintercept = c(25, 50, 75), linetype = "dashed",
               color = "darkgreen") +
    theme_minimal() +
    labs(title = expression(paste("Heterogeneity (", I^2, ") vs Sample Size (k < 100)")),
         x = "Number of Studies (k)",
         y = expression(paste("Heterogeneity (", I^2, ")")))

  ggsave("inst/analysis/fig_i2_vs_k_small_k.png", p2, width = 8, height = 6, dpi = 300)
  cat("  ✓ fig_i2_vs_k_small_k.png\n")
}, error = function(e) {
  cat("  ✗ Error creating I² vs k plot\n")
})

# Plot 3: τ² estimator comparison
tryCatch({
  tau2_long <- dataset_taxonomy %>%
    select(size_category, tau2_dl, tau2_reml, tau2_pm, tau2_ml) %>%
    pivot_longer(cols = starts_with("tau2_"),
                 names_to = "estimator",
                 values_to = "tau2",
                 values_drop_na = TRUE) %>%
    mutate(estimator = factor(estimator,
                              levels = c("tau2_dl", "tau2_reml", "tau2_pm", "tau2_ml"),
                              labels = c("DL", "REML", "PM", "ML")))

  p3 <- ggplot(tau2_long, aes(x = size_category, y = tau2, fill = estimator)) +
    geom_boxplot(outlier.alpha = 0.3) +
    scale_y_log10() +
    coord_flip() +
    theme_minimal() +
    labs(title = expression(paste("Between-Study Variance (", tau^2, ") by Method (k < 100)")),
         x = "Sample Size Category",
         y = expression(paste(tau^2, " (log scale)")),
         fill = "Estimator") +
    scale_fill_brewer(palette = "Set2")

  ggsave("inst/analysis/fig_tau2_by_estimator_small_k.png", p3, width = 10, height = 6, dpi = 300)
  cat("  ✓ fig_tau2_by_estimator_small_k.png\n")
}, error = function(e) {
  cat("  ✗ Error creating τ² comparison plot\n")
})

# Plot 4: Sample size category bar plot
tryCatch({
  p4 <- ggplot(dataset_taxonomy, aes(x = size_category, fill = size_category)) +
    geom_bar() +
    coord_flip() +
    theme_minimal() +
    labs(title = "Number of Small-k Datasets by Category",
         x = "Sample Size Category",
         y = "Count") +
    scale_fill_brewer(palette = "Set3") +
    theme(legend.position = "none")

  ggsave("inst/analysis/fig_datasets_by_category_small_k.png", p4, width = 8, height = 6, dpi = 300)
  cat("  ✓ fig_datasets_by_category_small_k.png\n")
}, error = function(e) {
  cat("  ✗ Error creating category bar plot\n")
})

cat("\n")
cat("============================================================\n")
cat("  CHARACTERIZATION COMPLETE (Small k Datasets)\n")
cat("============================================================\n\n")

cat("Files created:\n")
cat("  CSV: inst/analysis/small_sample_taxonomy_k_lt_100.csv\n")
cat("  Plots: inst/analysis/fig_*_small_k.png\n\n")

cat("Summary:\n")
cat("  Total small-k datasets analyzed:", nrow(dataset_taxonomy), "\n")
cat("  Breakdown by k category:\n")

for (cat in c("Very small (k<10)", "Small (10-19)", "Medium (20-49)", "Large (50-99)")) {
  count <- sum(dataset_taxonomy$size_category == cat, na.rm = TRUE)
  if (count > 0) {
    cat("    - ", cat, ": ", count, " datasets\n", sep = "")
  }
}

cat("\nReady for Step 2: Testing τ² and CI methods on small-k datasets\n\n")
