###############################################################################
# File: 07_sensitivity_analysis.R
# Project: Joint air-pollution mortality burden in China
# Module: 4 - Sensitivity analyses
#
# Purpose:
#   Provide a single outcome-level interface for the sensitivity
#   analyses while reusing the same primary data preparation, generalized AIPW,
#   burden, and Shapley functions.
#
# Scenarios:
#   1. P1
#      - replaces P5 with the pooled P1 low-exposure reference;
#      - uses the primary generalized AIPW coefficient estimates.
#
#   2. pollutant_lag03
#      - pollutant exposure = lag03;
#      - meteorological adjustment remains lag03;
#      - generalized AIPW is fully refitted;
#      - a lag03-specific pooled shared reference is required.
#
#   3. meteo_lag07
#      - pollutant exposure remains lag02;
#      - temperature and relative humidity = lag07;
#      - generalized AIPW is fully refitted;
#      - the primary pollutant shared reference remains applicable.
#
#   4. pmcoarse_invalid
#      - negative daily PM2.5-10 values are treated as invalid;
#      - complete pollutant lag histories are rebuilt;
#      - generalized AIPW is fully refitted;
#      - a scenario-specific pooled shared reference is required.
#
#   5. xgb_tuning_20pct
#      - XGBoost tuning subsample increases from 10% to 20%;
#      - all other primary specifications remain unchanged.
#
#   6. flexible_spline
#      - generalized AIPW with 18 fixed natural-spline basis contrasts;
#      - three basis columns per pollutant, six Shapley players;
#      - P5 joint burden, exact Shapley allocation, and city-specific 2013
#        mortality changes are recalculated.
#
# Result directory:
#   <RESULT_DIR>/sensitivity/<SCENARIO>/<OUTCOME_CODE>/
#
# Formal output:
#   sensitivity_result.rds
#
# Inference:
#   Point estimates are produced here. Scenario-specific complete-refit
#   bootstrap inference is provided by 06_bootstrap_inference.R.
###############################################################################

get_script_directory <- function() {
  ofile <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  if (!is.null(ofile) && nzchar(ofile)) {
    return(dirname(normalizePath(ofile)))
  }

  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0L) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1L]))))
  }

  getwd()
}

SCRIPT_DIR <- get_script_directory()
source(file.path(SCRIPT_DIR, "00_config.R"))
source(file.path(SCRIPT_DIR, "01_common_functions.R"))
source(file.path(SCRIPT_DIR, "02_risk_analysis.R"))
source(file.path(SCRIPT_DIR, "03_shared_reference.R"))
source(file.path(SCRIPT_DIR, "04_burden_analysis.R"))


make_sensitivity_config <- function(
  scenario,
  base_config = make_main_config()
) {
  allowed <- c(
    "P1",
    "pollutant_lag03",
    "meteo_lag07",
    "pmcoarse_invalid",
    "xgb_tuning_20pct",
    "flexible_spline"
  )

  if (!scenario %in% allowed) {
    stop(
      "Unknown sensitivity scenario: ",
      scenario,
      ". Allowed values: ",
      paste(allowed, collapse = ", ")
    )
  }

  cfg <- base_config

  cfg$result_dir <- file.path(
    base_config$result_dir,
    "sensitivity",
    scenario
  )

  if (scenario == "pollutant_lag03") {
    cfg$exposure$pollutant_lags <- 0:3
  }

  if (scenario == "meteo_lag07") {
    cfg$exposure$meteorology_lags <- 0:7
  }

  if (scenario == "pmcoarse_invalid") {
    cfg$exposure$pmcoarse_negative_action <- "invalid"
  }

  if (scenario == "xgb_tuning_20pct") {
    cfg$xgboost$tuning_fraction <- 0.20
  }

  cfg
}


sensitivity_requires_new_shared_reference <- function(
  scenario
) {
  scenario %in% c(
    "pollutant_lag03",
    "pmcoarse_invalid"
  )
}


build_sensitivity_shared_reference <- function(
  scenario,
  base_config = make_main_config(),
  overwrite = FALSE
) {
  if (!sensitivity_requires_new_shared_reference(
    scenario
  )) {
    return(
      invisible(
        file.path(
          base_config$result_dir,
          "shared",
          "shared_reference.rds"
        )
      )
    )
  }

  cfg <- make_sensitivity_config(
    scenario,
    base_config
  )

  build_shared_reference(
    config = cfg,
    overwrite = overwrite
  )

  invisible(
    file.path(
      cfg$result_dir,
      "shared",
      "shared_reference.rds"
    )
  )
}


run_p1_sensitivity <- function(
  outcome_code,
  base_config = make_main_config(),
  overwrite = FALSE
) {
  cfg <- make_sensitivity_config(
    "P1",
    base_config
  )

  outcome_cfg <- get_outcome_config(
    base_config,
    outcome_code
  )

  out_dir <- file.path(
    cfg$result_dir,
    outcome_code
  )
  ensure_directory(out_dir)

  output_path <- file.path(
    out_dir,
    "sensitivity_result.rds"
  )

  if (
    file.exists(output_path) &&
    !overwrite
  ) {
    stop(
      "Sensitivity result already exists: ",
      output_path
    )
  }

  risk_result <- readRDS(
    file.path(
      base_config$result_dir,
      outcome_code,
      "risk_result.rds"
    )
  )

  shared <- readRDS(
    file.path(
      base_config$result_dir,
      "shared",
      "shared_reference.rds"
    )
  )

  prepared <- prepare_outcome_data(
    data_path = outcome_cfg$data_path,
    outcome_code = outcome_code,
    config = base_config
  )

  pollutants <- base_config$model$pollutant_order

  case_dt <- prepared$data[
    case == 1L,
    c(
      "id",
      "city",
      "year",
      pollutants
    ),
    with = FALSE
  ]

  p1 <- summarize_joint_p5_burden(
    case_dt = case_dt,
    beta_original =
      risk_result$analysis$beta_original[
        pollutants
      ],
    p5 = shared$reference$P1,
    pollutants = pollutants
  )

  result <- list(
    analysis_revision = base_config$pipeline_revision,
    sensitivity_revision = sensitivity_revision_id(),
    scenario = "P1",
    outcome_code = outcome_code,
    paper_results = list(
      joint_burden = p1
    )
  )

  atomic_save_rds(
    result,
    output_path,
    compress = FALSE
  )

  invisible(result)
}


# The structural spline basis is frozen before outcome-specific fitting.  Each
# original matched set has total weight one in the pooled sampled-day law.
sensitivity_revision_id <- function() {
  "sensitivity_spline_aipw_v1_20260921"
}

validate_spline_basis_spec <- function(basis_spec, base_config) {
  pollutants <- base_config$model$pollutant_order
  if (!identical(basis_spec$sensitivity_revision, sensitivity_revision_id()) ||
      !identical(as.character(basis_spec$pollutants), as.character(pollutants)) ||
      length(pollutants) != 6L || length(basis_spec$basis_names) != 18L ||
      anyDuplicated(basis_spec$basis_names) ||
      !identical(as.integer(basis_spec$metadata$pollutant_lags),
                 as.integer(base_config$exposure$pollutant_lags))) {
    stop("Spline basis metadata are absent, obsolete, or inconsistent with the six pollutants.")
  }
  for (p in pollutants) {
    z <- basis_spec$components[[p]]
    if (!identical(z$columns, paste0("spline_", p, "_", seq_len(3L))) ||
        length(z$knots) != 2L || length(z$boundary_knots) != 2L ||
        length(z$columns) != 3L ||
        any(!is.finite(c(z$knots, z$boundary_knots))) ||
        any(diff(c(z$boundary_knots[1L], z$knots,
                   z$boundary_knots[2L])) <= 0)) {
      stop("Invalid frozen natural-spline knots for ", p,
           ". Do not silently change knots, dimension, or pollutant set.")
    }
  }
  invisible(TRUE)
}

build_spline_basis_spec <- function(
  base_config = make_main_config(),
  overwrite = FALSE
) {
  out_dir <- file.path(base_config$result_dir, "sensitivity", "flexible_spline", "shared")
  ensure_directory(out_dir)
  output_path <- file.path(out_dir, "spline_basis.rds")
  if (file.exists(output_path) && !overwrite) {
    ans <- readRDS(output_path)
    validate_spline_basis_spec(ans, base_config)
    return(ans)
  }
  pollutants <- base_config$model$pollutant_order
  codes <- names(base_config$outcomes)
  if (length(pollutants) != 6L || length(codes) != 3L) {
    stop("The frozen spline specification requires six pollutants and the three study outcomes.")
  }
  temp_dir <- tempfile(".tmp_spline_basis_", tmpdir = out_dir)
  ensure_directory(temp_dir)
  on.exit(unlink(temp_dir, recursive = TRUE, force = TRUE), add = TRUE)
  n_sets <- setNames(numeric(length(codes)), codes)
  for (code in codes) {
    oc <- get_outcome_config(base_config, code)
    prepared <- prepare_outcome_data(oc$data_path, code, config = base_config)
    dt <- prepared$data
    n_sets[[code]] <- data.table::uniqueN(dt$id)
    for (p in pollutants) {
      atomic_save_rds(
        data.table::data.table(value = dt[[p]], weight = dt$sampled_day_weight),
        file.path(temp_dir, paste0(code, "__", p, ".rds")), compress = FALSE
      )
    }
    rm(prepared, dt)
    invisible(gc())
  }
  components <- setNames(vector("list", 6L), pollutants)
  for (p in pollutants) {
    parts <- lapply(codes, function(code) {
      readRDS(file.path(temp_dir, paste0(code, "__", p, ".rds")))
    })
    pooled <- data.table::rbindlist(parts, use.names = TRUE)
    knots <- as.numeric(weighted_quantile(pooled$value, pooled$weight, c(1/3, 2/3)))
    boundary <- range(pooled$value)
    components[[p]] <- list(
      knots = knots, boundary_knots = boundary, intercept = FALSE,
      columns = paste0("spline_", p, "_", seq_len(3L))
    )
    rm(parts, pooled)
    invisible(gc())
  }
  ans <- list(
    sensitivity_revision = sensitivity_revision_id(),
    analysis_revision = base_config$pipeline_revision,
    pollutants = pollutants,
    basis_names = unlist(lapply(components, function(z) z$columns), use.names = FALSE),
    components = components,
    metadata = list(
      definition = "natural_cubic_spline_three_df_no_interactions",
      knot_probabilities = c(1/3, 2/3),
      boundary_rule = "pooled_eligible_sampled_day_minimum_maximum",
      weight_rule = "equal_total_weight_per_original_matched_set",
      outcome_matched_sets = n_sets,
      pollutant_lags = base_config$exposure$pollutant_lags,
      frozen_across = "outcomes_outer_folds_bootstrap_replicates"
    )
  )
  validate_spline_basis_spec(ans, base_config)
  atomic_save_rds(ans, output_path, compress = FALSE)
  ans
}

spline_basis_matrix <- function(x, component) {
  if (any(!is.finite(x))) stop("Non-finite exposure supplied to the frozen spline basis.")
  b <- splines::ns(as.numeric(x), knots = component$knots,
                   Boundary.knots = component$boundary_knots, intercept = FALSE)
  if (ncol(b) != 3L || any(!is.finite(b))) stop("Invalid three-column spline basis.")
  colnames(b) <- component$columns
  b
}

add_frozen_spline_columns <- function(dt, basis_spec) {
  # The suffix is required by the existing dimension-general estimating helpers.
  # Scaling is exactly one: beta_basis refers directly to the frozen spline basis.
  for (p in basis_spec$pollutants) {
    spec <- basis_spec$components[[p]]
    b <- spline_basis_matrix(dt[[p]], spec)
    for (j in seq_len(3L)) {
      data.table::set(dt, j = paste0(spec$columns[j], "_sc"), value = as.numeric(b[, j]))
    }
  }
  invisible(dt)
}

fit_spline_retrospective_fixed <- function(
  train_pairs, test_pairs, saved_parameters, config, outer_fold, outcome_code
) {
  basis_names <- config$model$pollutant_order
  x_train <- pair_predictor_matrix(train_pairs, "control_first")
  x0 <- pair_predictor_matrix(test_pairs, "control_first")
  x1 <- pair_predictor_matrix(test_pairs, "case_first")
  f0 <- matrix(NA_real_, nrow(test_pairs), length(basis_names),
               dimnames = list(NULL, basis_names))
  f1 <- f0
  for (j in seq_along(basis_names)) {
    nm <- basis_names[j]
    obj <- saved_parameters[[outer_fold]][[nm]]
    if (is.null(obj$candidate) || length(obj$candidate$nrounds) != 1L ||
        !is.finite(obj$candidate$nrounds) || obj$candidate$nrounds < 1L) {
      stop("Missing original spline XGBoost settings: ", outcome_code,
           ", fold ", outer_fold, ", component ", nm, ".")
    }
    best <- obj$candidate
    fit_seed <- as.integer(config$seeds$xgb_fit + 100000L + 1000L * outer_fold + j)
    params <- xgb_params_from_row(best, config, seed = fit_seed)
    dtrain <- xgboost::xgb.DMatrix(
      x_train, label = train_pairs[[paste0("z0_", nm, "_sc")]],
      weight = train_pairs$pair_weight, missing = NA
    )
    set.seed(fit_seed)
    fit <- xgboost::xgb.train(params, dtrain, nrounds = as.integer(best$nrounds), verbose = 0)
    d0 <- xgboost::xgb.DMatrix(x0, missing = NA)
    d1 <- xgboost::xgb.DMatrix(x1, missing = NA)
    f0[, j] <- stats::predict(fit, d0)
    f1[, j] <- stats::predict(fit, d1)
    rm(fit, dtrain, d0, d1)
    invisible(gc())
  }
  list(f0 = f0, f1 = f1, best_params = saved_parameters[[outer_fold]])
}

fit_spline_aipw <- function(
  dt, basis_spec, base_config, fixed_xgb_parameters = NULL,
  outcome_code, collect_diagnostics = TRUE
) {
  validate_spline_basis_spec(basis_spec, base_config)
  if (!"fold" %in% names(dt)) stop("Spline AIPW requires the original matched-set fold labels.")
  fold_check <- dt[, .(n_fold = data.table::uniqueN(fold)), by = id]
  if (any(fold_check$n_fold != 1L) || anyNA(dt$fold)) {
    stop("All copies and rows of a source matched set must remain in one outer fold.")
  }
  k_outer <- base_config$model$n_outer_folds
  if (k_outer != 3L || !setequal(unique(dt$fold), seq_len(k_outer))) {
    stop("Spline AIPW requires the original three nonempty outer folds.")
  }
  if ("original_id" %in% names(dt)) {
    source_fold <- dt[, .(n_fold = data.table::uniqueN(fold)), by = original_id]
    if (any(source_fold$n_fold != 1L)) stop("Bootstrap copies cross outer folds.")
  }
  cfg <- base_config
  cfg$model$pollutant_order <- basis_spec$basis_names
  required <- c("id", "case", "fold", "year", "month", "weekday", "city",
                "city_code", "lon", "lat", "holiday", "temp_mean", "rh_mean",
                basis_spec$pollutants)
  d <- data.table::copy(dt[, required, with = FALSE])
  add_frozen_spline_columns(d, basis_spec)
  initialization_fit <- fit_full_clogit_model(d, cfg, pollutants = basis_spec$basis_names)
  init <- stats::coef(initialization_fit)[paste0(basis_spec$basis_names, "_sc")]
  if (length(init) != 18L || any(!is.finite(init))) {
    stop("Spline clogit initialization is rank-deficient or non-finite; AIPW fit rejected.")
  }
  rm(initialization_fit)
  chunks <- vector("list", k_outer)
  saved <- vector("list", k_outer)
  metrics <- vector("list", k_outer)
  prospective_metrics <- vector("list", k_outer)
  info_sum <- matrix(0, 18L, 18L, dimnames = list(basis_spec$basis_names, basis_spec$basis_names))
  info_weight <- 0
  for (fold_id in seq_len(k_outer)) {
    analysis_log(paste0("[", outcome_code, "] Spline AIPW outer fold ", fold_id, "/3."))
    train_dt <- data.table::copy(d[fold != fold_id])
    test_dt <- data.table::copy(d[fold == fold_id])
    if (nrow(train_dt) == 0L || nrow(test_dt) == 0L ||
        length(intersect(unique(train_dt$id), unique(test_dt$id))) > 0L) {
      stop("Invalid spline AIPW outer-fold split.")
    }
    prospective <- fit_prospective_clogit(train_dt, test_dt, cfg,
                                          label = paste0("[", outcome_code, "] Spline fold ", fold_id))
    if (any(!is.finite(prospective$h_test)) ||
        any(!is.finite(prospective$pollutant_coef_scaled))) {
      stop("Non-finite prospective spline nuisance fit.")
    }
    test_dt[, h_oof := prospective$h_test]
    prospective_metrics[[fold_id]] <- prospective$diagnostics
    train_pairs <- build_pair_data(train_dt, cfg, include_h = FALSE)
    test_pairs <- build_pair_data(test_dt, cfg, include_h = TRUE)
    retrospective <- if (is.null(fixed_xgb_parameters)) {
      fit_xgb_retrospective_components(train_pairs, test_pairs, cfg,
                                        outer_fold = fold_id, outcome_code = outcome_code)
    } else {
      fit_spline_retrospective_fixed(train_pairs, test_pairs, fixed_xgb_parameters,
                                      cfg, fold_id, outcome_code)
    }
    if (!identical(dim(retrospective$f0), c(nrow(test_pairs), 18L)) ||
        any(!is.finite(retrospective$f0)) || any(!is.finite(retrospective$f1))) {
      stop("Non-finite or incorrectly dimensioned retrospective spline predictions.")
    }
    saved[[fold_id]] <- retrospective$best_params
    if (isTRUE(collect_diagnostics)) {
      zcols <- paste0("z0_", basis_spec$basis_names, "_sc")
      z0 <- as.matrix(test_pairs[, zcols, with = FALSE])
      resid <- z0 - retrospective$f0
      w <- test_pairs$pair_weight
      info_sum <- info_sum + crossprod(resid * sqrt(w))
      info_weight <- info_weight + sum(w)
      metrics[[fold_id]] <- data.table::rbindlist(lapply(seq_len(18L), function(j) {
        yy <- z0[, j]
        rr <- resid[, j]
        ybar <- sum(w * yy) / sum(w)
        sst <- sum(w * (yy - ybar)^2)
        data.table::data.table(
          fold = fold_id, component = basis_spec$basis_names[j],
          heldout_rmse = sqrt(sum(w * rr^2) / sum(w)),
          heldout_mae = sum(w * abs(rr)) / sum(w),
          heldout_r2 = if (sst > 0) 1 - sum(w * rr^2) / sst else NA_real_,
          heldout_weighted_mean_residual = sum(w * rr) / sum(w)
        )
      }))
      rm(z0, resid, w)
    }
    chunks[[fold_id]] <- make_solver_chunk(test_pairs, retrospective$f0, retrospective$f1, cfg)
    rm(prospective, retrospective, train_pairs, test_pairs, train_dt, test_dt)
    invisible(gc())
  }
  rm(d)
  invisible(gc())
  starts <- list(conditional_logistic = as.numeric(init), zero = rep(0, 18L),
                  half_conditional_logistic = 0.5 * as.numeric(init))
  fit <- solve_aipw(chunks, starts, cfg, label = paste0("[", outcome_code, "] Spline AIPW"))
  if (!isTRUE(fit$converged) || isTRUE(fit$unresolved) ||
      length(fit$beta) != 18L || any(!is.finite(fit$beta))) {
    stop("Spline AIPW has no converged, unambiguous admissible 18-dimensional root.")
  }
  jd <- jacobian_diagnostics(fit$jacobian)
  if (!is.finite(jd$minimum_singular_value) || jd$minimum_singular_value <= 0) {
    stop("Singular spline AIPW Jacobian: the fit is not accepted.")
  }
  accepted <- lapply(fit$fits, function(z) {
    if (isTRUE(z$converged) && all(is.finite(z$beta))) as.numeric(z$beta) else NULL
  })
  accepted <- accepted[!vapply(accepted, is.null, logical(1))]
  disagreement <- if (length(accepted) > 1L) {
    max(vapply(accepted, function(z) max(abs(z - accepted[[1L]])), numeric(1)))
  } else 0
  diagnostics <- list(
    solver = list(converged = TRUE, unresolved = FALSE, iterations = fit$iterations,
                   final_score_max_abs = max(abs(fit$score)), n_starting_values = length(starts),
                   n_converged_starting_values = length(accepted),
                   maximum_root_disagreement = disagreement),
    aipw_jacobian = jd,
    conditional_information = if (isTRUE(collect_diagnostics))
      information_diagnostics(info_sum, info_weight) else NULL,
    retrospective_xgboost_metrics = if (isTRUE(collect_diagnostics))
      data.table::rbindlist(metrics, use.names = TRUE) else NULL,
    prospective_nuisance = if (isTRUE(collect_diagnostics))
      do.call(rbind, prospective_metrics) else NULL
  )
  list(beta_basis = setNames(as.numeric(fit$beta), basis_spec$basis_names),
       xgboost_best_parameters = saved, diagnostics = diagnostics)
}

spline_pollutant_lp <- function(x, pollutant, beta_basis, basis_spec) {
  spec <- basis_spec$components[[pollutant]]
  drop(spline_basis_matrix(x, spec) %*% beta_basis[spec$columns])
}

spline_exact_shapley_chunk <- function(x, mode = c("attributable", "change")) {
  # x has six pollution-specific log-risk contrasts. The 18 coefficients are
  # parameters, never 18 Shapley players. Enumerate all 64 coalitions per chunk.
  mode <- match.arg(mode)
  x <- as.matrix(x)
  if (ncol(x) != 6L || any(!is.finite(x))) stop("Invalid six-pollutant spline contrasts.")
  n <- nrow(x)
  values <- matrix(0, n, 64L)
  for (mask in seq_len(63L)) {
    ss <- which(as.logical(intToBits(mask)[seq_len(6L)]))
    lp <- rowSums(x[, ss, drop = FALSE])
    # Overflow is an inadmissible fit/prediction, never silently truncated.
    value <- if (mode == "attributable") -expm1(-lp) else expm1(lp)
    if (any(!is.finite(value))) stop("Non-finite spline coalition risk; inspect the fit and exposure support.")
    values[, mask + 1L] <- value
  }
  phi <- matrix(0, n, 6L, dimnames = dimnames(x))
  for (j in seq_len(6L)) {
    bit <- bitwShiftL(1L, j - 1L)
    for (mask in 0:63) {
      if (bitwAnd(mask, bit) == 0L) {
        k <- sum(as.logical(intToBits(mask)[seq_len(6L)]))
        weight <- factorial(k) * factorial(5L - k) / factorial(6L)
        phi[, j] <- phi[, j] + weight *
          (values[, bitwOr(mask, bit) + 1L] - values[, mask + 1L])
      }
    }
  }
  full <- values[, 64L]
  err <- max(abs(rowSums(phi) - full))
  if (err > 1e-8 * max(1, max(abs(full)))) stop("Spline Shapley efficiency check failed.")
  list(phi = phi, full_value = full, efficiency_error = err)
}

calculate_spline_burden <- function(
  dt, beta_basis, basis_spec, shared_reference, base_config
) {
  validate_spline_basis_spec(basis_spec, base_config)
  pollutants <- basis_spec$pollutants
  if (length(beta_basis) != 18L || !all(basis_spec$basis_names %in% names(beta_basis)) ||
      any(!is.finite(beta_basis[basis_spec$basis_names]))) {
    stop("Spline burden requires all 18 named finite AIPW coefficients.")
  }
  p5 <- shared_reference$reference$P5[pollutants]
  if (length(p5) != 6L || any(!is.finite(p5))) stop("Invalid shared P5 reference.")
  delta_cols <- paste0("delta_", pollutants)
  contrast <- data.table::copy(shared_reference$city_year$contrast_2013)
  contrast <- contrast[year > 2013L & has_2013_reference == TRUE]
  contrast <- contrast[stats::complete.cases(contrast[, delta_cols, with = FALSE])]
  if (anyDuplicated(contrast[, .(city, year)])) stop("Duplicate city-year exposure contrasts.")
  if (any(!is.finite(as.matrix(contrast[, delta_cols, with = FALSE])))) {
    stop("Non-finite shared city-year exposure shifts.")
  }
  contrast <- contrast[, c("city", "year", delta_cols), with = FALSE]
  case_indices <- which(dt$case == 1L)
  if (length(case_indices) == 0L) stop("No eligible cases for spline burden.")
  chunk_size <- 25000L
  if (!is.null(base_config$sensitivity$spline_chunk_size)) {
    chunk_size <- as.integer(base_config$sensitivity$spline_chunk_size)
  }
  if (length(chunk_size) != 1L || is.na(chunk_size) || chunk_size < 1L) stop("Invalid spline chunk size.")
  starts <- seq.int(1L, length(case_indices), by = chunk_size)
  p5_joint_parts <- vector("list", length(starts))
  p5_phi_parts <- vector("list", length(starts))
  change_joint_parts <- vector("list", length(starts))
  change_phi_parts <- vector("list", length(starts))
  err_p5 <- 0
  err_change <- 0
  for (ii in seq_along(starts)) {
    first <- starts[ii]
    last <- min(first + chunk_size - 1L, length(case_indices))
    cases <- dt[case_indices[first:last], c("city", "year", pollutants), with = FALSE]
    x <- matrix(0, nrow(cases), 6L, dimnames = list(NULL, pollutants))
    for (j in seq_along(pollutants)) {
      p <- pollutants[j]
      x[, j] <- spline_pollutant_lp(cases[[p]], p, beta_basis, basis_spec) -
        spline_pollutant_lp(pmin(cases[[p]], p5[[p]]), p, beta_basis, basis_spec)
    }
    shp <- spline_exact_shapley_chunk(x, "attributable")
    err_p5 <- max(err_p5, shp$efficiency_error)
    yy <- data.table::data.table(year = cases$year, value = shp$full_value)
    p5_joint_parts[[ii]] <- yy[, .(deaths = .N, joint_AN = sum(value)), by = year]
    p5_phi_parts[[ii]] <- data.table::rbindlist(lapply(seq_along(pollutants), function(j) {
      z <- data.table::data.table(year = cases$year, value = shp$phi[, j])
      z <- z[, .(shapley_AN = sum(value)), by = year]
      z[, pollutant := pollutants[j]]
      z
    }))
    rm(shp, yy, x)
    changed <- merge(cases, contrast, by = c("city", "year"), all = FALSE, sort = FALSE)
    if (nrow(changed) > 0L) {
      x <- matrix(0, nrow(changed), 6L, dimnames = list(NULL, pollutants))
      for (j in seq_along(pollutants)) {
        p <- pollutants[j]
        shifted <- changed[[p]] + changed[[delta_cols[j]]]
        x[, j] <- spline_pollutant_lp(shifted, p, beta_basis, basis_spec) -
          spline_pollutant_lp(changed[[p]], p, beta_basis, basis_spec)
      }
      shp <- spline_exact_shapley_chunk(x, "change")
      err_change <- max(err_change, shp$efficiency_error)
      z <- data.table::data.table(city = changed$city, year = changed$year, value = shp$full_value)
      change_joint_parts[[ii]] <- z[, .(deaths = .N, joint_mortality_change = sum(value)), by = .(city, year)]
      change_phi_parts[[ii]] <- data.table::rbindlist(lapply(seq_along(pollutants), function(j) {
        z <- data.table::data.table(year = changed$year, value = shp$phi[, j])
        z <- z[, .(mortality_change = sum(value)), by = year]
        z[, pollutant := pollutants[j]]
        z
      }))
      rm(shp, x, z)
    }
    rm(cases, changed)
  }
  annual_joint <- data.table::rbindlist(p5_joint_parts)[,
    .(deaths = sum(deaths), joint_AN = sum(joint_AN)), by = year]
  annual_joint[, joint_AF := joint_AN / deaths]
  data.table::setorder(annual_joint, year)
  pooled_joint <- data.table::data.table(
    period = "2013-2019", deaths = sum(annual_joint$deaths), joint_AN = sum(annual_joint$joint_AN))
  pooled_joint[, joint_AF := joint_AN / deaths]
  annual_shapley <- data.table::rbindlist(p5_phi_parts)[,
    .(shapley_AN = sum(shapley_AN)), by = .(year, pollutant)]
  annual_shapley <- merge(annual_shapley, annual_joint[, .(year, joint_AN)], by = "year", all.x = TRUE)
  annual_shapley[, share := ifelse(joint_AN == 0, NA_real_, 100 * shapley_AN / joint_AN)]
  data.table::setorder(annual_shapley, year, pollutant)
  pooled_shapley <- annual_shapley[, .(shapley_AN = sum(shapley_AN)), by = pollutant]
  pooled_shapley[, joint_AN := pooled_joint$joint_AN]
  pooled_shapley[, share := ifelse(joint_AN == 0, NA_real_, 100 * shapley_AN / joint_AN)]
  data.table::setorder(pooled_shapley, pollutant)
  annual_shapley_AF <- merge(annual_shapley[, .(year, pollutant, shapley_AN)],
                             annual_joint[, .(year, deaths)], by = "year", all.x = TRUE)
  annual_shapley_AF[, shapley_AF := shapley_AN / deaths]
  pooled_shapley_AF <- data.table::copy(pooled_shapley[, .(pollutant, shapley_AN)])
  pooled_shapley_AF[, deaths := pooled_joint$deaths]
  pooled_shapley_AF[, shapley_AF := shapley_AN / deaths]
  cy <- data.table::rbindlist(change_joint_parts)
  if (is.null(cy) || nrow(cy) == 0L) stop("No eligible cases for the spline 2013-reference analysis.")
  cy <- cy[, .(deaths = sum(deaths), joint_mortality_change = sum(joint_mortality_change)), by = .(city, year)]
  cy[, rate_multiplier := 1 + joint_mortality_change / deaths]
  data.table::setorder(cy, city, year)
  change_joint <- cy[, .(deaths = sum(deaths), joint_mortality_change = sum(joint_mortality_change)), by = year]
  data.table::setorder(change_joint, year)
  cumulative_joint <- data.table::data.table(
    period = "2014-2019", deaths = sum(cy$deaths), joint_mortality_change = sum(cy$joint_mortality_change))
  change_phi <- data.table::rbindlist(change_phi_parts)[,
    .(mortality_change = sum(mortality_change)), by = .(year, pollutant)]
  change_phi <- merge(change_phi, change_joint[, .(year, joint_mortality_change)], by = "year", all.x = TRUE)
  change_phi[, share := ifelse(joint_mortality_change == 0, NA_real_, 100 * mortality_change / joint_mortality_change)]
  data.table::setorder(change_phi, year, pollutant)
  cumulative_phi <- change_phi[, .(mortality_change = sum(mortality_change)), by = pollutant]
  cumulative_phi[, joint_mortality_change := cumulative_joint$joint_mortality_change]
  cumulative_phi[, share := ifelse(joint_mortality_change == 0, NA_real_, 100 * mortality_change / joint_mortality_change)]
  data.table::setorder(cumulative_phi, pollutant)
  list(
    P5_joint_burden = list(annual_joint = annual_joint, pooled_joint = pooled_joint,
      annual_shapley = annual_shapley, pooled_shapley = pooled_shapley,
      annual_shapley_AF = annual_shapley_AF, pooled_shapley_AF = pooled_shapley_AF,
      shapley_efficiency_max_abs_error = err_p5),
    mortality_change_2013 = list(city_year_joint = cy, annual_joint = change_joint,
      cumulative_joint = cumulative_joint, annual_shapley = change_phi,
      cumulative_shapley = cumulative_phi, shapley_efficiency_max_abs_error = err_change)
  )
}

run_flexible_spline_sensitivity <- function(
  outcome_code,
  base_config = make_main_config(),
  overwrite = FALSE
) {
  cfg <- make_sensitivity_config("flexible_spline", base_config)
  oc <- get_outcome_config(base_config, outcome_code)
  out_dir <- file.path(cfg$result_dir, outcome_code)
  ensure_directory(out_dir)
  output_path <- file.path(out_dir, "sensitivity_result.rds")
  if (file.exists(output_path) && !overwrite) {
    old <- readRDS(output_path)
    if (!identical(old$sensitivity_revision, sensitivity_revision_id()) ||
        !identical(old$analysis$estimator, "spline_generalized_AIPW")) {
      stop("Existing flexible_spline result is not the revised spline AIPW analysis. Rerun with overwrite = TRUE.")
    }
    validate_spline_basis_spec(old$analysis$basis_spec, base_config)
    current_basis <- build_spline_basis_spec(base_config, overwrite = FALSE)
    if (!identical(old$analysis$basis_spec$components, current_basis$components)) {
      stop("Existing spline result used a different frozen basis. Rerun with overwrite = TRUE.")
    }
    return(invisible(old))
  }
  # Never recompute the frozen basis merely because one outcome is refitted.
  basis_spec <- build_spline_basis_spec(base_config, overwrite = FALSE)
  shared <- readRDS(file.path(base_config$result_dir, "shared", "shared_reference.rds"))
  prepared <- prepare_outcome_data(oc$data_path, outcome_code, config = base_config)
  primary_path <- file.path(base_config$result_dir, outcome_code, "risk_result.rds")
  if (!file.exists(primary_path)) stop("Primary risk result is required to reuse the original outer folds.")
  primary <- readRDS(primary_path)
  fm <- data.table::as.data.table(primary$analysis$fold_map)
  if (!all(c("id", "fold") %in% names(fm)) || anyDuplicated(fm$id)) stop("Invalid primary matched-set fold map.")
  if (!setequal(prepared$fold_map$id, fm$id)) stop("Spline and primary matched-set populations do not agree.")
  prepared$data[fm[, .(id, fold)], fold := i.fold, on = "id"]
  fitted <- fit_spline_aipw(prepared$data, basis_spec, base_config,
                             outcome_code = outcome_code, collect_diagnostics = TRUE)
  paper <- calculate_spline_burden(prepared$data, fitted$beta_basis, basis_spec, shared, base_config)
  result <- list(
    analysis_revision = base_config$pipeline_revision,
    sensitivity_revision = sensitivity_revision_id(),
    scenario = "flexible_spline", outcome_code = outcome_code,
    outcome = list(code = outcome_code, name = oc$name),
    analysis = list(estimator = "spline_generalized_AIPW", basis_spec = basis_spec,
      beta_basis = fitted$beta_basis, xgboost_best_parameters = fitted$xgboost_best_parameters,
      fold_map = data.table::copy(fm), diagnostics = fitted$diagnostics),
    paper_results = paper,
    reproducibility = list(config = base_config, session_info = utils::sessionInfo())
  )
  atomic_save_rds(result, output_path, compress = FALSE)
  invisible(result)
}


run_refit_sensitivity <- function(
  outcome_code,
  scenario,
  base_config = make_main_config(),
  overwrite = FALSE
) {
  if (!scenario %in% c(
    "pollutant_lag03",
    "meteo_lag07",
    "pmcoarse_invalid",
    "xgb_tuning_20pct"
  )) {
    stop(
      "Scenario is not a refit-AIPW sensitivity analysis."
    )
  }

  cfg <- make_sensitivity_config(
    scenario,
    base_config
  )

  outcome_cfg <- get_outcome_config(
    base_config,
    outcome_code
  )

  risk_path <- file.path(
    cfg$result_dir,
    outcome_code,
    "risk_result.rds"
  )

  risk_existing <- if (file.exists(risk_path)) readRDS(risk_path) else NULL
  risk_current <- !is.null(risk_existing) &&
    identical(risk_existing$analysis_revision, base_config$pipeline_revision)

  if (risk_current && !overwrite) {
    risk <- risk_existing
  } else {
    risk <- run_risk_analysis(
      data_path = outcome_cfg$data_path,
      outcome_code = outcome_code,
      outcome_name = outcome_cfg$name,
      config = cfg,
      collect_diagnostics = FALSE,
      compute_analytic_variance = FALSE,
      overwrite = overwrite || file.exists(risk_path)
    )
  }

  if (
    sensitivity_requires_new_shared_reference(
      scenario
    )
  ) {
    shared_path <- file.path(
      cfg$result_dir,
      "shared",
      "shared_reference.rds"
    )

    if (!file.exists(shared_path)) {
      stop(
        "Scenario-specific shared reference is required but missing: ",
        shared_path,
        ". Run build_sensitivity_shared_reference() first."
      )
    }
  } else {
    shared_path <- file.path(
      base_config$result_dir,
      "shared",
      "shared_reference.rds"
    )
  }

  burden_path <- file.path(
    cfg$result_dir,
    outcome_code,
    "burden_result.rds"
  )

  burden_existing <- if (file.exists(burden_path)) readRDS(burden_path) else NULL
  burden_current <- !is.null(burden_existing) &&
    identical(burden_existing$analysis_revision, base_config$pipeline_revision)

  if (burden_current && !overwrite) {
    burden <- burden_existing
  } else {
    burden <- run_burden_analysis(
      data_path = outcome_cfg$data_path,
      outcome_code = outcome_code,
      risk_result_path = risk_path,
      shared_reference_path = shared_path,
      outcome_name = outcome_cfg$name,
      config = cfg,
      overwrite = overwrite || file.exists(burden_path)
    )
  }

  result <- list(
    analysis_revision = base_config$pipeline_revision,
    sensitivity_revision = sensitivity_revision_id(),
    scenario = scenario,
    outcome_code = outcome_code,
    paper_results = list(
      risk =
        risk$paper_results$generalized_aipw,
      P5_joint_burden =
        burden$paper_results$P5_joint_burden,
      mortality_change_2013 =
        burden$paper_results$mortality_change_2013
    )
  )

  output_path <- file.path(
    cfg$result_dir,
    outcome_code,
    "sensitivity_result.rds"
  )

  atomic_save_rds(
    result,
    output_path,
    compress = FALSE
  )

  invisible(result)
}


run_sensitivity_analysis <- function(
  outcome_code,
  scenario,
  base_config = make_main_config(),
  overwrite = FALSE
) {
  if (scenario == "P1") {
    return(
      run_p1_sensitivity(
        outcome_code =
          outcome_code,
        base_config =
          base_config,
        overwrite = overwrite
      )
    )
  }

  if (scenario == "flexible_spline") {
    return(
      run_flexible_spline_sensitivity(
        outcome_code =
          outcome_code,
        base_config =
          base_config,
        overwrite = overwrite
      )
    )
  }

  run_refit_sensitivity(
    outcome_code =
      outcome_code,
    scenario =
      scenario,
    base_config =
      base_config,
    overwrite =
      overwrite
  )
}


###############################################################################
# Example calls
#
# config <- make_main_config()
#
# # P1: no AIPW refit.
# run_sensitivity_analysis(
#   outcome_code = "J00_J99",
#   scenario = "P1",
#   base_config = config
# )
#
# # Pollutant lag03: build the common lag03 reference once before running the
# # three outcome-specific sensitivity fits.
# build_sensitivity_shared_reference(
#   scenario = "pollutant_lag03",
#   base_config = config
# )
#
# run_sensitivity_analysis(
#   outcome_code = "J00_J99",
#   scenario = "pollutant_lag03",
#   base_config = config
# )
#
# # PM2.5-10 invalid-history scenario likewise needs its own common reference.
# build_sensitivity_shared_reference(
#   scenario = "pmcoarse_invalid",
#   base_config = config
# )
#
# # Other examples:
# run_sensitivity_analysis(
#   outcome_code = "J00_J99",
#   scenario = "meteo_lag07",
#   base_config = config
# )
#
# run_sensitivity_analysis(
#   outcome_code = "J00_J99",
#   scenario = "xgb_tuning_20pct",
#   base_config = config
# )
#
# run_sensitivity_analysis(
#   outcome_code = "J00_J99",
#   scenario = "flexible_spline",
#   base_config = config
# )
###############################################################################
