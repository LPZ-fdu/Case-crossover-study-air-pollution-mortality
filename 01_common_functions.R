###############################################################################
# File: 01_common_functions.R
# Project: Joint air-pollution mortality burden in China
# Purpose:
#   Shared data preparation, quality-control, weighting, cross-fitting,
#   nuisance-model, generalized AIPW, and diagnostic utilities.
#
# Design principles:
#   1. Each mortality outcome is analyzed independently.
#   2. Each original matched set contributes equal total weight.
#   3. All stochastic operations are reproducible.
#   4. Only compact analysis objects are retained as formal outputs.
#   5. Large intermediate objects are kept in memory only as long as needed.
#
# Revision:
#   - XGBoost reproducibility is controlled with set.seed() rather than an
#     unsupported `seed` entry in the R xgboost parameter list.
###############################################################################

required_packages <- c(
  "data.table",
  "survival",
  "splines",
  "xgboost"
)


assert_required_packages <- function(pkgs = required_packages) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0L) {
    stop(
      "Required R packages are missing: ",
      paste(missing, collapse = ", "),
      ". Install them before running the analysis."
    )
  }

  # `strata()` is evaluated as a survival model special inside clogit/coxph.
  # Explicitly attach survival for compatibility with R 3.6.x and older
  # survival releases, where namespace-only calls can leave `strata()` out of
  # the model-frame evaluation environment.
  if (!"package:survival" %in% search()) {
    suppressPackageStartupMessages(
      library("survival", character.only = TRUE)
    )
  }

  invisible(TRUE)
}


ensure_directory <- function(path) {
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
  }
  if (!dir.exists(path)) {
    stop("Unable to create directory: ", path)
  }
  invisible(path)
}


analysis_log <- function(message, log_file = NULL) {
  stamp <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  line <- paste0(stamp, " | ", message)
  cat(line, "\n")
  if (!is.null(log_file)) {
    cat(line, "\n", file = log_file, append = TRUE)
  }
  invisible(line)
}


atomic_save_rds <- function(object, path, compress = FALSE) {
  ensure_directory(dirname(path))
  tmp <- paste0(path, ".tmp_", Sys.getpid())
  saveRDS(object, tmp, compress = compress)
  if (file.exists(path)) {
    unlink(path)
  }
  ok <- file.rename(tmp, path)
  if (!ok) {
    unlink(tmp)
    stop("Failed to save RDS atomically to: ", path)
  }
  invisible(path)
}


safe_inverse <- function(x, tolerance = 1e-12) {
  s <- svd(x)
  if (length(s$d) == 0L || min(s$d) <= tolerance) {
    return(NULL)
  }
  s$v %*% (diag(1 / s$d, nrow = length(s$d))) %*% t(s$u)
}


stable_exp <- function(x) {
  exp(pmin(pmax(x, -700), 700))
}


weighted_quantile <- function(x, w, probs) {
  keep <- is.finite(x) & is.finite(w) & w > 0
  x <- x[keep]
  w <- w[keep]

  if (length(x) == 0L) {
    return(rep(NA_real_, length(probs)))
  }

  ord <- order(x)
  x <- x[ord]
  w <- w[ord]
  cw <- cumsum(w)
  cw <- cw / cw[length(cw)]

  vapply(
    probs,
    function(p) {
      idx <- which(cw >= p)[1L]
      x[idx]
    },
    numeric(1)
  )
}


weighted_iqr <- function(x, w) {
  q <- weighted_quantile(x, w, c(0.25, 0.75))
  q[2L] - q[1L]
}


derive_lag_mean <- function(dt, prefix, lags, out_name) {
  cols <- paste0(prefix, "_lag", lags)
  missing_cols <- setdiff(cols, names(dt))
  if (length(missing_cols) > 0L) {
    stop(
      "Missing lag columns required for ", out_name, ": ",
      paste(missing_cols, collapse = ", ")
    )
  }

  value <- dt[[cols[1L]]]
  if (length(cols) > 1L) {
    for (j in 2:length(cols)) {
      value <- value + dt[[cols[j]]]
    }
  }
  value <- value / length(cols)
  dt[, (out_name) := value]
  rm(value)
  invisible(dt)
}


derive_pmcoarse_lag_mean <- function(
  dt,
  lags,
  out_name = "PMcoarse",
  negative_action = "truncate_zero"
) {
  pm10_cols <- paste0("PM10_lag", lags)
  pm25_cols <- paste0("PM25_lag", lags)

  missing_cols <- setdiff(c(pm10_cols, pm25_cols), names(dt))
  if (length(missing_cols) > 0L) {
    stop(
      "Missing PM10/PM25 lag columns required for PM2.5-10: ",
      paste(missing_cols, collapse = ", ")
    )
  }

  value <- NULL

  for (j in seq_along(lags)) {
    d <- dt[[pm10_cols[j]]] - dt[[pm25_cols[j]]]

    if (negative_action == "truncate_zero") {
      d[!is.na(d) & d < 0] <- 0
    } else if (negative_action == "invalid") {
      d[!is.na(d) & d < 0] <- NA_real_
    } else {
      stop("Unknown PM2.5-10 negative_action: ", negative_action)
    }

    if (is.null(value)) {
      value <- d
    } else {
      value <- value + d
    }
    rm(d)
  }

  value <- value / length(lags)
  dt[, (out_name) := value]
  rm(value)
  invisible(dt)
}


unit_qc_summary <- function(dt, config) {
  pollutants <- config$model$pollutant_order
  units <- setNames(
    config$pollutants$unit,
    config$pollutants$pollutant
  )

  n <- nrow(dt)
  sample_n <- min(n, config$diagnostics$qc_sample_size)

  set.seed(config$seeds$master + 101L)
  idx <- if (sample_n < n) sample.int(n, sample_n) else seq_len(n)

  out <- lapply(pollutants, function(p) {
    x <- dt[[p]][idx]
    x <- x[is.finite(x)]

    if (length(x) == 0L) {
      return(data.frame(
        pollutant = p,
        unit = units[[p]],
        n_checked = 0L,
        minimum = NA_real_,
        p01 = NA_real_,
        p05 = NA_real_,
        median = NA_real_,
        p95 = NA_real_,
        p99 = NA_real_,
        maximum = NA_real_,
        negative_fraction = NA_real_,
        status = "FAIL_NO_FINITE_VALUES",
        stringsAsFactors = FALSE
      ))
    }

    q <- stats::quantile(
      x,
      probs = c(0, 0.01, 0.05, 0.50, 0.95, 0.99, 1),
      na.rm = TRUE,
      names = FALSE,
      type = 7
    )

    negative_fraction <- mean(x < 0)

    if (units[[p]] == "mg/m3") {
      warn <- q[4L] > config$diagnostics$unit_warning$mg_m3_median_upper ||
        q[6L] > config$diagnostics$unit_warning$mg_m3_p99_upper
    } else {
      warn <- q[4L] > config$diagnostics$unit_warning$ug_m3_median_upper ||
        q[6L] > config$diagnostics$unit_warning$ug_m3_p99_upper
    }

    warn <- warn || negative_fraction > 0.01

    data.frame(
      pollutant = p,
      unit = units[[p]],
      n_checked = length(x),
      minimum = q[1L],
      p01 = q[2L],
      p05 = q[3L],
      median = q[4L],
      p95 = q[5L],
      p99 = q[6L],
      maximum = q[7L],
      negative_fraction = negative_fraction,
      status = if (warn) "WARN_CHECK_UNIT_OR_RANGE" else "PASS",
      stringsAsFactors = FALSE
    )
  })

  data.table::rbindlist(out, use.names = TRUE, fill = TRUE)
}


icd10_matches_outcome <- function(code, outcome_code) {
  code <- toupper(trimws(as.character(code)))
  letter <- substr(code, 1L, 1L)
  major <- suppressWarnings(as.integer(substr(code, 2L, 3L)))

  if (outcome_code == "J00_J99") {
    return(letter == "J" & !is.na(major) & major >= 0L & major <= 99L)
  }

  if (outcome_code == "I00_I52") {
    return(
      letter == "I" &
        !is.na(major) &
        (
          (major >= 0L & major <= 2L) |
          (major >= 5L & major <= 9L) |
          (major >= 10L & major <= 15L) |
          (major >= 20L & major <= 25L) |
          (major >= 26L & major <= 28L) |
          (major >= 30L & major <= 52L)
        )
    )
  }

  if (outcome_code == "I60_I69") {
    return(letter == "I" & !is.na(major) & major >= 60L & major <= 69L)
  }

  stop("Unknown outcome_code in ICD-10 validation: ", outcome_code)
}


balanced_group_folds <- function(n, k) {
  if (n <= 0L) {
    return(integer(0))
  }
  if (n < k) {
    return(sample(seq_len(k), n, replace = FALSE))
  }
  sample(rep(seq_len(k), length.out = n))
}


prepare_outcome_data <- function(
  data_path,
  outcome_code,
  config,
  log_file = NULL,
  pollutant_lags = config$exposure$pollutant_lags,
  meteorology_lags = config$exposure$meteorology_lags,
  pmcoarse_negative_action = config$exposure$pmcoarse_negative_action
) {
  assert_required_packages()

  if (!file.exists(data_path)) {
    stop("Input RDS does not exist: ", data_path)
  }

  analysis_log(
    paste0("[", outcome_code, "] Reading input data: ", data_path),
    log_file
  )

  raw <- readRDS(data_path)
  data.table::setDT(raw)

  required_base <- c(
    "id", "BSICD10", "date", "case", "year", "city",
    "lon", "lat", "holiday"
  )

  pollutant_prefixes <- c("PM25", "PM10", "O3", "NO2", "SO2", "CO")
  pollutant_cols <- unlist(
    lapply(
      pollutant_prefixes,
      function(x) paste0(x, "_lag", pollutant_lags)
    ),
    use.names = FALSE
  )

  temp_cols <- paste0("temp_lag", meteorology_lags)
  rh_cols <- paste0("rh_lag", meteorology_lags)

  keep_cols <- unique(c(
    required_base,
    pollutant_cols,
    temp_cols,
    rh_cols
  ))

  missing_cols <- setdiff(keep_cols, names(raw))
  if (length(missing_cols) > 0L) {
    stop(
      "Input data are missing required variables: ",
      paste(missing_cols, collapse = ", ")
    )
  }

  dt <- raw[, ..keep_cols]
  rm(raw)
  invisible(gc())

  n_input <- nrow(dt)

  # Re-apply the formal outcome definition even when the input file name
  # already identifies an outcome. This protects the analysis from historical
  # file-naming or extraction differences and guarantees consistency with the
  # submitted Methods.
  outcome_keep <- icd10_matches_outcome(dt$BSICD10, outcome_code)
  n_rows_matching_outcome <- sum(outcome_keep, na.rm = TRUE)
  dt <- dt[outcome_keep == TRUE]
  rm(outcome_keep)
  invisible(gc())

  if (nrow(dt) == 0L) {
    stop(
      "No records remain after applying the formal ICD-10 definition for ",
      outcome_code, "."
    )
  }

  # Remove only exact duplicate rows first. Remaining duplicate id-date keys
  # indicate conflicting records and are not resolved arbitrarily.
  dt <- unique(dt)
  n_after_exact_unique <- nrow(dt)

  duplicate_key_n <- anyDuplicated(dt, by = c("id", "date"))
  if (duplicate_key_n > 0L) {
    stop(
      "Conflicting duplicate id-date keys remain after exact duplicate-row ",
      "removal. Resolve these records before analysis."
    )
  }

  if (!inherits(dt$date, "Date")) {
    dt[, date := as.Date(date)]
  }

  dt[, month := as.POSIXlt(date)$mon + 1L]
  dt[, weekday := as.POSIXlt(date)$wday]
  dt[weekday == 0L, weekday := 7L]

  # Construct primary exposures.
  derive_lag_mean(dt, "PM25", pollutant_lags, "PM25")
  derive_pmcoarse_lag_mean(
    dt,
    pollutant_lags,
    out_name = "PMcoarse",
    negative_action = pmcoarse_negative_action
  )
  derive_lag_mean(dt, "O3", pollutant_lags, "O3")
  derive_lag_mean(dt, "NO2", pollutant_lags, "NO2")
  derive_lag_mean(dt, "SO2", pollutant_lags, "SO2")
  derive_lag_mean(dt, "CO", pollutant_lags, "CO")
  derive_lag_mean(dt, "temp", meteorology_lags, "temp_mean")
  derive_lag_mean(dt, "rh", meteorology_lags, "rh_mean")

  pollutants <- config$model$pollutant_order

  # Required analysis fields.
  #
  # `complete.cases()` alone is insufficient for spline construction because
  # Inf/-Inf values are formally complete but are not valid inputs to
  # splines::ns(). We therefore separate non-missing fields from continuous
  # variables that must be finite. This also avoids version-specific failures
  # of splines::ns() under R 3.6.x when boundary knots are evaluated from
  # non-finite inputs.
  complete_cols <- c(
    "id", "date", "case", "year", "city", "holiday"
  )

  finite_cols <- c(
    "temp_mean", "rh_mean", pollutants
  )

  n_before_complete <- nrow(dt)

  complete_flag <- stats::complete.cases(
    dt[, ..complete_cols]
  )

  finite_flag <- Reduce(
    `&`,
    lapply(
      finite_cols,
      function(nm) {
        is.finite(dt[[nm]])
      }
    )
  )

  n_nonfinite_modeled_values <- sum(
    !finite_flag,
    na.rm = TRUE
  )

  dt <- dt[
    complete_flag & finite_flag
  ]

  n_after_complete <- nrow(dt)

  rm(
    complete_flag,
    finite_flag
  )
  invisible(gc())

  if (!all(dt$case %in% c(0L, 1L))) {
    stop("Variable 'case' must contain only 0 and 1.")
  }

  # Validate matched-set structure after exposure/covariate completeness
  # filtering. Sets without exactly one case or without an eligible referent
  # are excluded.
  set_audit <- dt[
    ,
    .(
      n_rows = .N,
      n_case = sum(case == 1L),
      n_referent = sum(case == 0L),
      n_city = data.table::uniqueN(city),
      n_year = data.table::uniqueN(year)
    ),
    by = id
  ]

  valid_ids <- set_audit[
    n_case == 1L &
      n_referent >= 1L &
      n_city == 1L &
      n_year == 1L,
    id
  ]

  n_sets_before <- nrow(set_audit)
  n_sets_valid <- length(valid_ids)

  dt <- dt[id %in% valid_ids]
  rm(valid_ids)
  invisible(gc())

  # Recompute set size after exclusions and define equal matched-set weight.
  dt[, set_size := .N, by = id]
  dt[, sampled_day_weight := 1 / set_size]

  # Stable city coding for tree-based nuisance regression.
  city_levels <- sort(unique(dt$city))
  dt[, city_code := match(city, city_levels)]

  # Unit/range judgement. This is deliberately a warning system rather than
  # an automatic conversion rule; the program never silently changes units.
  unit_qc <- unit_qc_summary(dt, config)
  if (any(unit_qc$status != "PASS")) {
    warning(
      "At least one pollutant triggered the unit/range QC warning. ",
      "Inspect risk_result$qc$unit_summary before interpretation."
    )
  }

  # Outcome-specific weighted IQR scaling.
  pollutant_iqr <- vapply(
    pollutants,
    function(p) weighted_iqr(dt[[p]], dt$sampled_day_weight),
    numeric(1)
  )

  if (any(!is.finite(pollutant_iqr)) || any(pollutant_iqr <= 0)) {
    stop(
      "At least one pollutant has a non-positive or non-finite weighted IQR."
    )
  }

  for (p in pollutants) {
    dt[, (paste0(p, "_sc")) := get(p) / pollutant_iqr[[p]]]
  }

  # Fixed outer-fold allocation, approximately balanced within city-year.
  set_meta <- dt[
    ,
    .(
      city = city[1L],
      year = year[1L]
    ),
    by = id
  ]

  set.seed(config$seeds$outer_fold + sum(utf8ToInt(outcome_code)))
  k <- config$model$n_outer_folds

  set_meta[
    ,
    fold := balanced_group_folds(.N, k),
    by = .(city, year)
  ]

  dt[set_meta, fold := i.fold, on = "id"]

  if (any(is.na(dt$fold))) {
    stop(
      "Outer-fold assignment failed for at least one retained matched set. ",
      "Check matched-set identifiers before cross-fitting."
    )
  }

  # Final model-input assertion. No downstream model is allowed to silently
  # discard rows after matched-set eligibility has been defined.
  model_numeric_cols <- c(
    "temp_mean",
    "rh_mean",
    pollutants,
    paste0(pollutants, "_sc")
  )

  nonfinite_final <- vapply(
    model_numeric_cols,
    function(nm) {
      sum(!is.finite(dt[[nm]]))
    },
    numeric(1)
  )

  if (any(nonfinite_final > 0)) {
    stop(
      "Non-finite values remain in formal model inputs after preparation: ",
      paste(
        paste0(
          names(nonfinite_final)[nonfinite_final > 0],
          "=",
          nonfinite_final[nonfinite_final > 0]
        ),
        collapse = ", "
      )
    )
  }

  qc <- list(
    n_input_rows = n_input,
    n_rows_matching_formal_outcome_definition = n_rows_matching_outcome,
    n_rows_after_exact_duplicate_removal = n_after_exact_unique,
    n_rows_before_complete_filter = n_before_complete,
    n_rows_after_complete_filter = n_after_complete,
    n_rows_removed_for_nonfinite_modeled_values =
      n_nonfinite_modeled_values,
    n_matched_sets_before_structure_filter = n_sets_before,
    n_matched_sets_retained = n_sets_valid,
    unit_summary = unit_qc,
    pollutant_iqr = pollutant_iqr,
    city_levels = city_levels
  )

  analysis_log(
    paste0(
      "[", outcome_code, "] Prepared ",
      format(nrow(dt), big.mark = ","), " sampled days from ",
      format(n_sets_valid, big.mark = ","), " matched sets."
    ),
    log_file
  )

  list(
    data = dt,
    fold_map = set_meta[, .(id, city, year, fold)],
    pollutant_iqr = pollutant_iqr,
    qc = qc
  )
}


make_ns_basis <- function(
  train_x,
  new_x,
  df,
  variable_name = "continuous_covariate"
) {
  train_x <- as.numeric(train_x)
  new_x <- as.numeric(new_x)

  n_bad_train <- sum(!is.finite(train_x))
  n_bad_new <- sum(!is.finite(new_x))

  if (n_bad_train > 0L || n_bad_new > 0L) {
    stop(
      "Non-finite values detected before spline construction for ",
      variable_name,
      ": training=",
      n_bad_train,
      ", held-out=",
      n_bad_new,
      "."
    )
  }

  unique_train <- data.table::uniqueN(train_x)

  if (unique_train <= df) {
    stop(
      "Insufficient unique training values for spline construction for ",
      variable_name,
      ": unique values=",
      unique_train,
      ", requested df=",
      df,
      "."
    )
  }

  boundary <- range(
    train_x,
    finite = TRUE
  )

  if (
    length(boundary) != 2L ||
    any(!is.finite(boundary)) ||
    boundary[1L] >= boundary[2L]
  ) {
    stop(
      "Invalid training boundary knots for ",
      variable_name,
      ": [",
      paste(boundary, collapse = ", "),
      "]."
    )
  }

  # For ns(..., intercept = FALSE), df implies df-1 internal knots.
  n_internal <- as.integer(df) - 1L

  if (n_internal > 0L) {
    probs <- seq(
      0,
      1,
      length.out = n_internal + 2L
    )[
      -c(1L, n_internal + 2L)
    ]

    knots <- as.numeric(
      stats::quantile(
        train_x,
        probs = probs,
        names = FALSE,
        na.rm = TRUE,
        type = 7
      )
    )

    # Extremely discrete covariates can yield duplicated internal knots.
    # Temperature and relative humidity should not do so in the empirical
    # data, but fail explicitly rather than construct a rank-deficient basis.
    if (
      any(!is.finite(knots)) ||
      data.table::uniqueN(knots) != length(knots)
    ) {
      stop(
        "Invalid or duplicated internal spline knots for ",
        variable_name,
        ": ",
        paste(signif(knots, 8), collapse = ", "),
        "."
      )
    }

    train_basis <- splines::ns(
      train_x,
      knots = knots,
      Boundary.knots = boundary,
      intercept = FALSE
    )
  } else {
    train_basis <- splines::ns(
      train_x,
      knots = NULL,
      Boundary.knots = boundary,
      intercept = FALSE
    )
  }

  # `predict.ns()` reuses the training knots and boundary knots. Values in the
  # held-out fold may lie outside the training range; natural splines support
  # this extrapolation and no observations are removed.
  new_basis <- predict(
    train_basis,
    new_x
  )

  list(
    train = unclass(train_basis),
    new = unclass(new_basis),
    knots = attr(train_basis, "knots"),
    boundary_knots = attr(
      train_basis,
      "Boundary.knots"
    )
  )
}


add_basis_columns <- function(dt, mat, prefix) {
  cols <- paste0(prefix, seq_len(ncol(mat)))
  for (j in seq_along(cols)) {
    dt[, (cols[j]) := mat[, j]]
  }
  cols
}


fit_prospective_clogit <- function(
  train_dt,
  test_dt,
  config,
  log_file = NULL,
  label = ""
) {
  pollutants_sc <- paste0(config$model$pollutant_order, "_sc")

  temp_basis <- make_ns_basis(
    train_dt$temp_mean,
    test_dt$temp_mean,
    config$model$temperature_df,
    variable_name = "temperature"
  )

  rh_basis <- make_ns_basis(
    train_dt$rh_mean,
    test_dt$rh_mean,
    config$model$humidity_df,
    variable_name = "relative humidity"
  )

  temp_cols <- add_basis_columns(train_dt, temp_basis$train, "temp_ns_")
  invisible(add_basis_columns(test_dt, temp_basis$new, "temp_ns_"))

  rh_cols <- add_basis_columns(train_dt, rh_basis$train, "rh_ns_")
  invisible(add_basis_columns(test_dt, rh_basis$new, "rh_ns_"))

  # `strata()` is a survival model special. With older R/survival
  # combinations, calling survival::clogit() without attaching the package can
  # leave `strata()` unavailable during model-frame evaluation. Bind the
  # survival implementation explicitly in the formula environment while
  # retaining the unqualified special term required by clogit/coxph.
  strata <- survival::strata

  rhs <- c(pollutants_sc, temp_cols, rh_cols, "holiday", "strata(id)")
  form <- stats::as.formula(
    paste("case ~", paste(rhs, collapse = " + ")),
    env = environment()
  )

  analysis_log(
    paste0(label, " Fitting prospective six-pollutant conditional logistic model."),
    log_file
  )

  fit <- survival::clogit(
    form,
    data = train_dt,
    method = "efron",
    model = FALSE,
    x = FALSE,
    y = FALSE
  )

  cf <- stats::coef(fit)

  pollutant_coef <- cf[pollutants_sc]
  nuisance_names <- c(temp_cols, rh_cols, "holiday")
  nuisance_coef <- cf[nuisance_names]

  # Construct the held-out nuisance linear predictor directly, avoiding
  # prediction across unseen matched-set strata.
  h_test <- rep(0, nrow(test_dt))

  for (nm in nuisance_names) {
    if (nm %in% names(nuisance_coef) &&
        is.finite(nuisance_coef[[nm]])) {
      h_test <- h_test + nuisance_coef[[nm]] * test_dt[[nm]]
    }
  }

  # Held-out case-position probability under the fitted prospective model.
  lp_test <- h_test
  for (nm in pollutants_sc) {
    lp_test <- lp_test + pollutant_coef[[nm]] * test_dt[[nm]]
  }

  diag_dt <- test_dt[, .(id, case)]
  diag_dt[, lp := lp_test]
  diag_dt[, lp_shift := lp - max(lp), by = id]
  diag_dt[, exp_lp := stable_exp(lp_shift)]
  diag_dt[, denom := sum(exp_lp), by = id]
  diag_dt[, case_prob := exp_lp / denom]

  case_probs <- diag_dt[case == 1L, case_prob]
  prospective_diag <- c(
    mean_case_probability = mean(case_probs),
    median_case_probability = stats::median(case_probs),
    p05_case_probability = stats::quantile(case_probs, 0.05, names = FALSE),
    p95_case_probability = stats::quantile(case_probs, 0.95, names = FALSE),
    mean_negative_log_probability = mean(-log(pmax(case_probs, 1e-15)))
  )

  # Remove temporary basis columns from local data copies.
  train_dt[, c(temp_cols, rh_cols) := NULL]
  test_dt[, c(temp_cols, rh_cols) := NULL]

  list(
    fit = fit,
    pollutant_coef_scaled = pollutant_coef,
    h_test = h_test,
    diagnostics = prospective_diag
  )
}


fit_full_clogit_model <- function(dt, config, pollutants = NULL) {
  if (is.null(pollutants)) {
    pollutants <- config$model$pollutant_order
  }

  pollutant_sc <- paste0(pollutants, "_sc")

  temp_basis <- make_ns_basis(
    dt$temp_mean,
    dt$temp_mean,
    config$model$temperature_df,
    variable_name = "temperature"
  )

  rh_basis <- make_ns_basis(
    dt$rh_mean,
    dt$rh_mean,
    config$model$humidity_df,
    variable_name = "relative humidity"
  )

  temp_cols <- add_basis_columns(
    dt,
    temp_basis$train,
    "full_temp_ns_"
  )

  rh_cols <- add_basis_columns(
    dt,
    rh_basis$train,
    "full_rh_ns_"
  )

  # Explicitly bind the survival `strata()` special in the formula
  # environment for compatibility with R 3.6.x and older survival versions.
  strata <- survival::strata

  rhs <- c(pollutant_sc, temp_cols, rh_cols, "holiday", "strata(id)")
  form <- stats::as.formula(
    paste("case ~", paste(rhs, collapse = " + ")),
    env = environment()
  )

  fit <- survival::clogit(
    form,
    data = dt,
    method = "efron",
    model = FALSE,
    x = FALSE,
    y = FALSE
  )

  dt[, c(temp_cols, rh_cols) := NULL]
  fit
}


build_pair_data <- function(dt, config, include_h = FALSE) {
  pollutants_sc <- paste0(config$model$pollutant_order, "_sc")

  base_cols <- c(
    "id", "case", "year", "month", "weekday", "city", "city_code",
    "lon", "lat", "holiday", "temp_mean", "rh_mean",
    pollutants_sc
  )

  if (include_h) {
    base_cols <- c(base_cols, "h_oof")
  }

  x <- dt[, ..base_cols]

  case_dt <- x[
    case == 1L,
    setdiff(names(x), "case"),
    with = FALSE
  ]

  ctrl_dt <- x[
    case == 0L,
    setdiff(names(x), "case"),
    with = FALSE
  ]

  ctrl_dt[, n_referent := .N, by = id]
  ctrl_dt[, pair_weight := 1 / (2 * n_referent)]

  rename_cols <- function(d, suffix, except) {
    old <- setdiff(names(d), except)
    data.table::setnames(d, old, paste0(old, suffix))
    d
  }

  ctrl_dt <- rename_cols(
    ctrl_dt,
    "_ctrl",
    except = c("id", "n_referent", "pair_weight")
  )
  case_dt <- rename_cols(
    case_dt,
    "_case",
    except = "id"
  )

  pairs <- merge(
    ctrl_dt,
    case_dt,
    by = "id",
    all.x = TRUE,
    sort = FALSE
  )

  for (p in pollutants_sc) {
    pairs[
      ,
      (paste0("z0_", p)) :=
        get(paste0(p, "_ctrl")) - get(paste0(p, "_case"))
    ]
  }

  pairs
}


pair_predictor_matrix <- function(pairs, orientation = c("control_first", "case_first")) {
  orientation <- match.arg(orientation)

  if (orientation == "control_first") {
    first <- "_ctrl"
    second <- "_case"
  } else {
    first <- "_case"
    second <- "_ctrl"
  }

  mat <- cbind(
    temp_first = pairs[[paste0("temp_mean", first)]],
    temp_second = pairs[[paste0("temp_mean", second)]],
    rh_first = pairs[[paste0("rh_mean", first)]],
    rh_second = pairs[[paste0("rh_mean", second)]],
    holiday_first = pairs[[paste0("holiday", first)]],
    holiday_second = pairs[[paste0("holiday", second)]],
    year = pairs$year_ctrl,
    month = pairs$month_ctrl,
    weekday = pairs$weekday_ctrl,
    city_code = pairs$city_code_ctrl,
    lon = pairs$lon_ctrl,
    lat = pairs$lat_ctrl
  )

  storage.mode(mat) <- "double"
  mat
}


make_random_xgb_candidates <- function(config, seed) {
  set.seed(seed)
  n <- config$xgboost$n_candidates

  data.frame(
    max_depth = sample(config$xgboost$max_depth, n, replace = TRUE),
    eta = stats::runif(
      n,
      config$xgboost$eta_min,
      config$xgboost$eta_max
    ),
    subsample = stats::runif(
      n,
      config$xgboost$subsample_min,
      config$xgboost$subsample_max
    ),
    colsample_bytree = stats::runif(
      n,
      config$xgboost$colsample_min,
      config$xgboost$colsample_max
    ),
    min_child_weight = sample(
      config$xgboost$min_child_weight,
      n,
      replace = TRUE
    ),
    max_rounds = sample(
      config$xgboost$max_rounds,
      n,
      replace = TRUE
    ),
    stringsAsFactors = FALSE
  )
}


assign_grouped_inner_folds <- function(pair_dt, nfold, seed) {
  meta <- unique(pair_dt[, .(id, year = year_ctrl, city = city_ctrl)])

  set.seed(seed)
  meta[
    ,
    inner_fold := balanced_group_folds(.N, nfold),
    by = .(city, year)
  ]

  pair_dt[meta, inner_fold := i.inner_fold, on = "id"]
  pair_dt
}


sample_tuning_pairs <- function(pair_dt, fraction, seed) {
  meta <- unique(pair_dt[, .(id, year = year_ctrl, city = city_ctrl)])

  set.seed(seed)
  meta[
    ,
    keep_tune := {
      n_take <- max(1L, ceiling(.N * fraction))
      seq_len(.N) %in% sample.int(.N, n_take)
    },
    by = .(city, year)
  ]

  ids <- meta[keep_tune == TRUE, id]
  pair_dt[id %in% ids]
}


xgb_params_from_row <- function(row, config, seed = NULL) {
  # The R xgboost interface used on the analysis server ignores `seed` when it
  # is supplied inside the parameter list and requests that reproducibility be
  # controlled with R's RNG instead. Retain `seed` as a function argument for
  # backward compatibility with all callers, but apply it through set.seed()
  # immediately before xgb.train() receives the returned parameter list.
  if (!is.null(seed)) {
    if (length(seed) != 1L || !is.finite(seed)) {
      stop("XGBoost seed must be one finite scalar value.")
    }
    set.seed(as.integer(seed))
  }

  list(
    objective = config$xgboost$objective,
    eval_metric = config$xgboost$eval_metric,
    tree_method = config$xgboost$tree_method,
    max_bin = config$xgboost$max_bin,
    max_depth = as.integer(row$max_depth),
    eta = row$eta,
    subsample = row$subsample,
    colsample_bytree = row$colsample_bytree,
    min_child_weight = row$min_child_weight,
    nthread = config$xgboost$nthread
  )
}


weighted_rmse <- function(y, pred, w) {
  sqrt(sum(w * (y - pred)^2) / sum(w))
}


tune_xgb_component <- function(
  tuning_pairs,
  target_col,
  candidates,
  config,
  seed
) {
  tuning_pairs <- assign_grouped_inner_folds(
    tuning_pairs,
    config$xgboost$inner_folds,
    seed = seed + 11L
  )

  x_all <- pair_predictor_matrix(tuning_pairs, "control_first")
  y_all <- tuning_pairs[[target_col]]
  w_all <- tuning_pairs$pair_weight

  results <- vector("list", nrow(candidates))

  for (cidx in seq_len(nrow(candidates))) {
    row <- candidates[cidx, , drop = FALSE]
    fold_rmse <- numeric(config$xgboost$inner_folds)
    fold_rounds <- integer(config$xgboost$inner_folds)

    for (f in seq_len(config$xgboost$inner_folds)) {
      tr <- tuning_pairs$inner_fold != f
      va <- tuning_pairs$inner_fold == f

      dtrain <- xgboost::xgb.DMatrix(
        data = x_all[tr, , drop = FALSE],
        label = y_all[tr],
        weight = w_all[tr],
        missing = NA
      )

      dvalid <- xgboost::xgb.DMatrix(
        data = x_all[va, , drop = FALSE],
        label = y_all[va],
        weight = w_all[va],
        missing = NA
      )

      params <- xgb_params_from_row(
        row,
        config,
        seed = seed + cidx * 100L + f
      )

      fit <- xgboost::xgb.train(
        params = params,
        data = dtrain,
        nrounds = as.integer(row$max_rounds),
        watchlist = list(valid = dvalid),
        verbose = 0,
        early_stopping_rounds = config$xgboost$early_stopping_rounds
      )

      pred <- stats::predict(fit, dvalid)

      fold_rmse[f] <- weighted_rmse(
        y_all[va],
        pred,
        w_all[va]
      )

      best_iter <- fit$best_iteration
      if (is.null(best_iter) || !is.finite(best_iter)) {
        best_iter <- as.integer(row$max_rounds)
      }
      fold_rounds[f] <- as.integer(best_iter)

      rm(fit, dtrain, dvalid, pred)
      invisible(gc())
    }

    results[[cidx]] <- data.frame(
      candidate = cidx,
      mean_rmse = mean(fold_rmse),
      best_nrounds = max(1L, as.integer(round(mean(fold_rounds)))),
      stringsAsFactors = FALSE
    )
  }

  tab <- data.table::rbindlist(results)
  best_idx <- tab[which.min(mean_rmse), candidate]
  best <- candidates[best_idx, , drop = FALSE]
  best$nrounds <- tab[candidate == best_idx, best_nrounds]
  best$validation_rmse <- tab[candidate == best_idx, mean_rmse]

  list(
    best = best,
    tuning_table = tab
  )
}


fit_xgb_retrospective_components <- function(
  train_pairs,
  test_pairs,
  config,
  outer_fold,
  outcome_code,
  log_file = NULL
) {
  pollutants_sc <- paste0(config$model$pollutant_order, "_sc")
  target_cols <- paste0("z0_", pollutants_sc)

  tune_seed <- config$seeds$xgb_tuning +
    1000L * outer_fold +
    sum(utf8ToInt(outcome_code))

  tuning_pairs <- sample_tuning_pairs(
    train_pairs,
    fraction = config$xgboost$tuning_fraction,
    seed = tune_seed
  )

  candidates <- make_random_xgb_candidates(
    config,
    seed = tune_seed + 1L
  )

  x_train <- pair_predictor_matrix(train_pairs, "control_first")
  x_test0 <- pair_predictor_matrix(test_pairs, "control_first")
  x_test1 <- pair_predictor_matrix(test_pairs, "case_first")

  f0 <- matrix(
    NA_real_,
    nrow = nrow(test_pairs),
    ncol = length(target_cols),
    dimnames = list(NULL, config$model$pollutant_order)
  )

  f1 <- f0
  best_params <- vector("list", length(target_cols))
  names(best_params) <- config$model$pollutant_order
  oof_rmse <- numeric(length(target_cols))
  names(oof_rmse) <- config$model$pollutant_order

  for (j in seq_along(target_cols)) {
    pollutant <- config$model$pollutant_order[j]
    target <- target_cols[j]

    analysis_log(
      paste0(
        "[", outcome_code, "] Fold ", outer_fold,
        ": tuning retrospective XGBoost for ", pollutant, "."
      ),
      log_file
    )

    tuned <- tune_xgb_component(
      tuning_pairs = tuning_pairs,
      target_col = target,
      candidates = candidates,
      config = config,
      seed = tune_seed + j * 10000L
    )

    best <- tuned$best
    params <- xgb_params_from_row(
      best,
      config,
      seed = config$seeds$xgb_fit +
        outer_fold * 1000L + j
    )

    dtrain <- xgboost::xgb.DMatrix(
      data = x_train,
      label = train_pairs[[target]],
      weight = train_pairs$pair_weight,
      missing = NA
    )

    fit <- xgboost::xgb.train(
      params = params,
      data = dtrain,
      nrounds = as.integer(best$nrounds),
      verbose = 0
    )

    dtest0 <- xgboost::xgb.DMatrix(data = x_test0, missing = NA)
    dtest1 <- xgboost::xgb.DMatrix(data = x_test1, missing = NA)

    f0[, j] <- stats::predict(fit, dtest0)
    f1[, j] <- stats::predict(fit, dtest1)

    oof_rmse[j] <- weighted_rmse(
      test_pairs[[target]],
      f0[, j],
      test_pairs$pair_weight
    )

    best_params[[j]] <- list(
      candidate = best,
      tuning_table = tuned$tuning_table
    )

    rm(fit, dtrain, dtest0, dtest1)
    invisible(gc())
  }

  list(
    f0 = f0,
    f1 = f1,
    best_params = best_params,
    oof_rmse = oof_rmse
  )
}


make_solver_chunk <- function(
  test_pairs,
  f0,
  f1,
  config
) {
  pollutants_sc <- paste0(config$model$pollutant_order, "_sc")
  z0_cols <- paste0("z0_", pollutants_sc)

  z0 <- as.matrix(test_pairs[, ..z0_cols])
  storage.mode(z0) <- "double"
  z1 <- -z0

  g1 <- test_pairs$h_oof_case - test_pairs$h_oof_ctrl
  w <- test_pairs$pair_weight

  a <- z1 - f1
  a <- a * (w * stable_exp(-g1))

  c0 <- z0 - f0
  c0 <- c0 * w

  list(
    id = test_pairs$id,
    n_sets = data.table::uniqueN(test_pairs$id),
    z1 = z1,
    a = a,
    c0 = c0
  )
}


score_from_chunks <- function(beta, chunks) {
  out <- rep(0, length(beta))
  n_sets <- sum(vapply(chunks, function(x) x$n_sets, numeric(1)))

  for (ch in chunks) {
    e <- stable_exp(-drop(ch$z1 %*% beta))
    out <- out +
      colSums(ch$a * e) -
      colSums(ch$c0)
  }

  out / n_sets
}


jacobian_from_chunks <- function(beta, chunks) {
  p <- length(beta)
  jmat <- matrix(0, p, p)
  n_sets <- sum(vapply(chunks, function(x) x$n_sets, numeric(1)))

  for (ch in chunks) {
    e <- stable_exp(-drop(ch$z1 %*% beta))
    ae <- ch$a * e
    jmat <- jmat - crossprod(ae, ch$z1)
  }

  jmat / n_sets
}


solve_aipw <- function(
  chunks,
  starts,
  config,
  log_file = NULL,
  label = ""
) {
  solve_one <- function(beta0) {
    beta <- as.numeric(beta0)
    trust_radius <- config$solver$initial_trust_radius
    converged <- FALSE
    iter <- 0L

    for (iter in seq_len(config$solver$max_iterations)) {
      u <- score_from_chunks(beta, chunks)
      score_norm <- max(abs(u))

      if (!all(is.finite(u))) {
        break
      }

      jmat <- jacobian_from_chunks(beta, chunks)
      inv_j <- safe_inverse(jmat)

      if (is.null(inv_j)) {
        break
      }

      step <- -drop(inv_j %*% u)
      step_norm <- sqrt(sum(step^2))

      if (step_norm > trust_radius) {
        step <- step * trust_radius / step_norm
      }

      current_norm <- sqrt(sum(u^2))
      accepted <- FALSE
      local_step <- step
      local_radius <- trust_radius

      while (local_radius >= config$solver$minimum_trust_radius) {
        proposal <- beta + local_step
        u_new <- score_from_chunks(proposal, chunks)

        if (all(is.finite(u_new)) &&
            sqrt(sum(u_new^2)) < current_norm) {
          accepted <- TRUE
          break
        }

        local_radius <- local_radius / 2
        local_step <- step * min(1, local_radius / max(step_norm, 1e-15))
      }

      if (!accepted) {
        break
      }

      rel_change <- max(
        abs(proposal - beta) / pmax(1, abs(beta))
      )

      beta <- proposal
      trust_radius <- min(
        config$solver$maximum_trust_radius,
        max(local_radius * 1.5, config$solver$minimum_trust_radius)
      )

      if (max(abs(score_from_chunks(beta, chunks))) <
            config$solver$score_tolerance &&
          rel_change <
            config$solver$relative_change_tolerance) {
        converged <- TRUE
        break
      }
    }

    list(
      beta = beta,
      converged = converged,
      iterations = iter,
      score = score_from_chunks(beta, chunks),
      jacobian = jacobian_from_chunks(beta, chunks)
    )
  }

  fits <- lapply(starts, solve_one)

  admissible <- which(vapply(
    fits,
    function(x) x$converged && all(is.finite(x$beta)),
    logical(1)
  ))

  if (length(admissible) == 0L) {
    return(list(
      converged = FALSE,
      unresolved = TRUE,
      fits = fits
    ))
  }

  betas <- do.call(
    rbind,
    lapply(fits[admissible], function(x) x$beta)
  )

  ref <- betas[1L, ]
  max_dist <- if (nrow(betas) == 1L) {
    0
  } else {
    max(apply(
      betas,
      1L,
      function(x) max(abs(x - ref))
    ))
  }

  unresolved <- max_dist > config$solver$root_agreement_tolerance

  if (unresolved) {
    analysis_log(
      paste0(label, " AIPW solver found materially distinct admissible roots."),
      log_file
    )
  }

  # Select the converged solution with the smallest estimating-equation norm.
  norms <- vapply(
    fits[admissible],
    function(x) sqrt(sum(x$score^2)),
    numeric(1)
  )
  best_index <- admissible[which.min(norms)]
  best <- fits[[best_index]]

  list(
    beta = best$beta,
    converged = best$converged,
    unresolved = unresolved,
    iterations = best$iterations,
    score = best$score,
    jacobian = best$jacobian,
    fits = fits
  )
}


information_diagnostics <- function(residual_sum, weight_sum) {
  sigma <- residual_sum / weight_sum
  ev <- eigen(sigma, symmetric = TRUE, only.values = TRUE)$values

  min_ev <- min(ev)
  max_ev <- max(ev)
  cond <- if (min_ev > 0) max_ev / min_ev else Inf

  list(
    matrix = sigma,
    residual_variance = diag(sigma),
    minimum_eigenvalue = min_ev,
    maximum_eigenvalue = max_ev,
    condition_number = cond
  )
}


jacobian_diagnostics <- function(jmat) {
  s <- svd(jmat, nu = 0L, nv = 0L)$d

  min_s <- min(s)
  max_s <- max(s)
  cond <- if (min_s > 0) max_s / min_s else Inf

  list(
    singular_values = s,
    minimum_singular_value = min_s,
    maximum_singular_value = max_s,
    condition_number = cond
  )
}


matched_set_score_covariance <- function(beta, chunks) {
  p <- length(beta)
  b_sum <- matrix(0, p, p)
  s_total <- 0L

  for (k in seq_along(chunks)) {
    ch <- chunks[[k]]
    e <- stable_exp(-drop(ch$z1 %*% beta))
    score_rows <- ch$a * e - ch$c0

    score_dt <- data.table::data.table(
      id = ch$id,
      score_rows
    )

    score_cols <- setdiff(names(score_dt), "id")
    set_scores <- score_dt[
      ,
      lapply(.SD, sum),
      by = id,
      .SDcols = score_cols
    ]

    mat <- as.matrix(set_scores[, ..score_cols])
    b_sum <- b_sum + crossprod(mat)
    s_total <- s_total + nrow(mat)

    rm(score_dt, set_scores, mat, score_rows)
    invisible(gc())
  }

  list(
    covariance = b_sum / s_total,
    n_sets = s_total
  )
}


analytic_aipw_variance <- function(beta, chunks) {
  b_obj <- matched_set_score_covariance(beta, chunks)
  s_total <- b_obj$n_sets

  j <- jacobian_from_chunks(beta, chunks)
  a <- -j
  b <- b_obj$covariance

  inv_a <- safe_inverse(a)
  if (is.null(inv_a)) {
    return(NULL)
  }

  inv_a %*% b %*% t(inv_a) / s_total
}


effect_table_from_scaled_beta <- function(
  beta_scaled,
  vcov_scaled,
  pollutant_iqr,
  pollutant_meta,
  estimate_type
) {
  se <- if (is.null(vcov_scaled)) {
    rep(NA_real_, length(beta_scaled))
  } else {
    sqrt(diag(vcov_scaled))
  }

  low <- beta_scaled - 1.96 * se
  high <- beta_scaled + 1.96 * se

  data.table::data.table(
    pollutant = pollutant_meta$pollutant,
    label = pollutant_meta$label,
    unit = pollutant_meta$unit,
    IQR = as.numeric(pollutant_iqr[pollutant_meta$pollutant]),
    beta_original = as.numeric(
      beta_scaled / pollutant_iqr[pollutant_meta$pollutant]
    ),
    beta_scaled = as.numeric(beta_scaled),
    RR_per_IQR = stable_exp(beta_scaled),
    analytic_CI_low = stable_exp(low),
    analytic_CI_high = stable_exp(high),
    percent_change_per_IQR = (stable_exp(beta_scaled) - 1) * 100,
    analytic_percent_change_low = (stable_exp(low) - 1) * 100,
    analytic_percent_change_high = (stable_exp(high) - 1) * 100,
    estimate_type = estimate_type
  )
}
