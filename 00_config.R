###############################################################################
# File: 00_config.R
# Project: Joint air-pollution mortality burden in China
# Purpose:
#   Central configuration for the final empirical generalized AIPW analysis.
#
# Final empirical scope:
#   - Three mutually exclusive mortality outcomes are analyzed separately.
#   - Six pollutants are modeled jointly: PM2.5, PM2.5-10, MDA8 O3, NO2, SO2,
#     and CO.
#   - Primary pollutant exposure window: lag02.
#   - Temperature and relative humidity adjustment: lag03.
#   - Three-fold matched-set-level cross-fitting.
#   - Primary uncertainty: 1,000 matched-set complete-refit bootstrap replicates.
#   - Prespecified diagnostics focus on identification, numerical stability,
#     and out-of-fold nuisance-model performance.
#
# Reproducibility:
#   All stochastic components use deterministic seeds defined here.
#   Paths containing non-ASCII characters are represented with Unicode escapes
#   so this configuration remains ASCII-safe on Linux systems.
###############################################################################

make_main_config <- function() {

  project_root <- Sys.getenv(
    "AIR_POLLUTION_PROJECT_ROOT",
    unset = ""
  )
  
  if (!nzchar(project_root)) {
    stop(
      "Environment variable AIR_POLLUTION_PROJECT_ROOT is not set. ",
      "Please set it to the project root directory before running the analysis."
    )
  }

  data_dir <- file.path(project_root, "data", "data_clean")
  result_dir <- file.path(project_root, "result")

  outcomes <- list(
    J00_J99 = list(
      code = "J00_J99",
      name = "Respiratory mortality",
      data_path = file.path(data_dir, "J00_J99.rds")
    ),
    I00_I52 = list(
      code = "I00_I52",
      name = "Cardiovascular mortality",
      data_path = file.path(data_dir, "I00_I52.rds")
    ),
    I60_I69 = list(
      code = "I60_I69",
      name = "Cerebrovascular mortality",
      data_path = file.path(data_dir, "I60_I69.rds")
    )
  )

  detected_cores <- parallel::detectCores(logical = FALSE)
  if (!is.finite(detected_cores) || detected_cores < 1L) {
    detected_cores <- 1L
  }

  pollutants <- data.frame(
    pollutant = c("PM25", "PMcoarse", "O3", "NO2", "SO2", "CO"),
    label = c("PM2.5", "PM2.5-10", "MDA8 O3", "NO2", "SO2", "CO"),
    unit = c("ug/m3", "ug/m3", "ug/m3", "ug/m3", "ug/m3", "mg/m3"),
    source_prefix = c("PM25", "PMcoarse", "O3", "NO2", "SO2", "CO"),
    stringsAsFactors = FALSE
  )

  list(
    pipeline_revision = "final_empirical_v2_20260918",
    project_root = project_root,
    data_dir = data_dir,
    result_dir = result_dir,
    outcomes = outcomes,
    pollutants = pollutants,

    exposure = list(
      pollutant_lags = 0:2,
      meteorology_lags = 0:3,
      pmcoarse_negative_action = "truncate_zero",
      require_complete_lag_window = TRUE
    ),

    model = list(
      n_outer_folds = 3L,
      temperature_df = 6L,
      humidity_df = 3L,
      pollutant_order = pollutants$pollutant,
      report_scale = "IQR"
    ),

    xgboost = list(
      tuning_fraction = 0.10,
      n_candidates = 10L,
      inner_folds = 2L,
      max_depth = 3:8,
      eta_min = 0.02,
      eta_max = 0.30,
      subsample_min = 0.70,
      subsample_max = 1.00,
      colsample_min = 0.70,
      colsample_max = 1.00,
      min_child_weight = 1:10,
      max_rounds = c(200L, 250L, 300L, 350L, 400L, 450L, 500L),
      early_stopping_rounds = 10L,
      tree_method = "hist",
      max_bin = 256L,
      objective = "reg:squarederror",
      eval_metric = "rmse",
      nthread = max(1L, as.integer(detected_cores) - 1L)
    ),

    solver = list(
      score_tolerance = 1e-8,
      relative_change_tolerance = 1e-8,
      max_iterations = 200L,
      initial_trust_radius = 5,
      minimum_trust_radius = 1e-6,
      maximum_trust_radius = 100,
      root_agreement_tolerance = 1e-5
    ),

    diagnostics = list(
      qc_sample_size = 1000000L,
      unit_warning = list(
        ug_m3_median_upper = 500,
        ug_m3_p99_upper = 2000,
        mg_m3_median_upper = 20,
        mg_m3_p99_upper = 100
      )
    ),

    bootstrap = list(
      primary_replicates = 1000L,
      minimum_success_fraction = 0.95
    ),

    seeds = list(
      master = 20260910L,
      outer_fold = 11001L,
      xgb_tuning = 12001L,
      xgb_fit = 13001L,
      bootstrap = 14001L,
      simulation = 17001L
    )
  )
}


get_outcome_config <- function(config, outcome_code) {
  if (!outcome_code %in% names(config$outcomes)) {
    stop(
      "Unknown outcome_code: ", outcome_code,
      ". Allowed values are: ",
      paste(names(config$outcomes), collapse = ", ")
    )
  }
  config$outcomes[[outcome_code]]
}
