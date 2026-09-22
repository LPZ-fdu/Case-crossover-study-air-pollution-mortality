###############################################################################
# File: 06_bootstrap_inference.R
# Project: Joint air-pollution mortality burden in China
# Module: Primary complete-refit matched-set bootstrap inference
# Revision: final empirical analysis
#
# Purpose:
#   Implement the prespecified 1,000-replicate matched-set bootstrap used for
#   primary empirical uncertainty. Original matched sets are resampled with
#   replacement within city-year strata; the fixed matched-set outer-fold
#   assignment is retained; both nuisance components are refitted; the AIPW
#   equation and all primary downstream burden quantities are recalculated.
#
# Key principles:
#   1. Replicate IDs are deterministic and aligned across outcomes.
#   2. Every resampled copy inherits its source matched set's outer fold.
#   3. XGBoost hyperparameter configurations selected in the primary analysis
#      are retained, while the learners themselves are refitted.
#   4. The pooled P5 reference and city-year exposure summaries are rebuilt in
#      every replicate from the resampled matched sets.
#   5. Replicate-level checkpoints make the workflow restart-safe.
#   6. Percentile confidence intervals are reported only when at least the
#      prespecified minimum fraction of replicates is successful.
#
# Formal result directory:
#   <RESULT_DIR>/bootstrap/matched_set/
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
source(file.path(SCRIPT_DIR, "04_burden_analysis.R"))
source(file.path(SCRIPT_DIR, "07_sensitivity_analysis.R"))


bootstrap_type_directory <- function(config, bootstrap_type = "matched_set") {
  if (!identical(as.character(bootstrap_type)[1L], "matched_set")) {
    stop("Only the primary matched-set bootstrap is implemented in the final empirical pipeline.")
  }
  file.path(config$result_dir, "bootstrap", "matched_set")
}
bootstrap_seed <- function(
  config,
  bootstrap_type = "matched_set",
  replicate_id,
  outcome_code = NULL
) {
  if (!identical(as.character(bootstrap_type)[1L], "matched_set")) {
    stop("Only the primary matched-set bootstrap is implemented.")
  }
  outcome_offset <- if (is.null(outcome_code)) 0L else sum(utf8ToInt(outcome_code)) * 10000L
  as.integer(config$seeds$bootstrap + outcome_offset + as.integer(replicate_id))
}
make_matched_set_bootstrap_draws <- function(
  set_meta,
  replicate_id,
  outcome_code,
  config
) {
  set.seed(
    bootstrap_seed(
      config,
      "matched_set",
      replicate_id,
      outcome_code
    )
  )

  draws <- set_meta[
    ,
    .(
      # Sample by row position rather than sample(id, ...). In base R,
      # sample(x, ...) treats a length-one positive numeric x specially as
      # 1:x, which can generate source IDs that do not exist when a
      # city-year stratum contains exactly one matched set.
      source_id = id[
        sample.int(
          n = .N,
          size = .N,
          replace = TRUE
        )
      ]
    ),
    by = .(city, year)
  ]

  # Fold labels are inherited from the original matched-set assignment.
  fold_lookup <- unique(
    set_meta[, .(id, fold)]
  )

  draws[
    fold_lookup,
    fold := i.fold,
    on = c(source_id = "id")
  ]

  draws[
    ,
    bootstrap_set_id := seq_len(.N)
  ]

  draws
}


get_bootstrap_draws <- function(
  set_meta,
  replicate_id,
  outcome_code,
  bootstrap_type = "matched_set",
  config
) {
  if (!identical(as.character(bootstrap_type)[1L], "matched_set")) {
    stop("Only the primary matched-set bootstrap is implemented.")
  }
  make_matched_set_bootstrap_draws(
    set_meta = set_meta,
    replicate_id = replicate_id,
    outcome_code = outcome_code,
    config = config
  )
}
expand_bootstrap_data <- function(
  dt,
  draws
) {
  # Preserve the source identifier and create a unique bootstrap matched-set
  # identifier for every resampled copy. This is essential because repeated
  # copies must constitute separate conditional-likelihood strata.
  source <- data.table::copy(dt)

  # The resampling draw carries the fold that must be used in the bootstrap
  # analysis. Remove the source copy's fold column before the join to prevent
  # fold.x/fold.y collisions.
  if ("fold" %in% names(source)) {
    source[, fold := NULL]
  }

  data.table::setnames(
    source,
    "id",
    "source_id"
  )

  # Every bootstrap draw must point to a real source matched set. Failing
  # explicitly here prevents an all.x merge from silently creating rows with
  # missing exposure/covariate values.
  missing_source_ids <- setdiff(
    unique(draws$source_id),
    unique(source$source_id)
  )

  if (length(missing_source_ids) > 0L) {
    stop(
      "Bootstrap draws contain ",
      length(missing_source_ids),
      " source matched-set ID(s) that do not exist in the prepared data. ",
      "Example: ",
      paste(
        head(missing_source_ids, 5L),
        collapse = ", "
      )
    )
  }

  out <- merge(
    draws[
      ,
      .(
        source_id,
        bootstrap_set_id,
        fold
      )
    ],
    source,
    by = "source_id",
    all.x = TRUE,
    allow.cartesian = TRUE,
    sort = FALSE
  )

  out[
    ,
    original_id := source_id
  ]

  out[
    ,
    id := bootstrap_set_id
  ]

  out[
    ,
    c(
      "source_id",
      "bootstrap_set_id"
    ) := NULL
  ]

  data.table::setcolorder(
    out,
    c(
      "id",
      "original_id",
      setdiff(
        names(out),
        c("id", "original_id")
      )
    )
  )

  out
}


fixed_xgb_candidate <- function(
  saved_parameters,
  fold,
  pollutant
) {
  obj <- saved_parameters[[fold]][[pollutant]]

  if (is.null(obj) || is.null(obj$candidate)) {
    stop(
      "Saved XGBoost hyperparameters are unavailable for fold ",
      fold, ", pollutant ", pollutant, "."
    )
  }

  obj$candidate
}


fit_xgb_retrospective_fixed <- function(
  train_pairs,
  test_pairs,
  saved_parameters,
  config,
  outer_fold,
  outcome_code
) {
  pollutants <- config$model$pollutant_order
  pollutants_sc <- paste0(pollutants, "_sc")
  target_cols <- paste0("z0_", pollutants_sc)

  x_train <- pair_predictor_matrix(
    train_pairs,
    "control_first"
  )

  x_test0 <- pair_predictor_matrix(
    test_pairs,
    "control_first"
  )

  x_test1 <- pair_predictor_matrix(
    test_pairs,
    "case_first"
  )

  f0 <- matrix(
    NA_real_,
    nrow = nrow(test_pairs),
    ncol = length(pollutants),
    dimnames = list(NULL, pollutants)
  )

  f1 <- f0

  for (j in seq_along(pollutants)) {
    p <- pollutants[j]
    target <- target_cols[j]

    best <- fixed_xgb_candidate(
      saved_parameters,
      fold = outer_fold,
      pollutant = p
    )

    fit_seed <- as.integer(
      config$seeds$xgb_fit +
        100000L +
        outer_fold * 1000L +
        j
    )

    params <- xgb_params_from_row(
      best,
      config,
      seed = fit_seed
    )

    dtrain <- xgboost::xgb.DMatrix(
      data = x_train,
      label = train_pairs[[target]],
      weight = train_pairs$pair_weight,
      missing = NA
    )

    # The R xgboost interface uses R's RNG state; do not pass seed as an
    # XGBoost parameter. Setting it immediately before training makes the
    # refit deterministic under the prespecified bootstrap seed scheme.
    set.seed(fit_seed)

    fit <- xgboost::xgb.train(
      params = params,
      data = dtrain,
      nrounds = as.integer(best$nrounds),
      verbose = 0
    )

    dtest0 <- xgboost::xgb.DMatrix(
      data = x_test0,
      missing = NA
    )

    dtest1 <- xgboost::xgb.DMatrix(
      data = x_test1,
      missing = NA
    )

    f0[, j] <- stats::predict(
      fit,
      dtest0
    )

    f1[, j] <- stats::predict(
      fit,
      dtest1
    )

    rm(
      fit,
      dtrain,
      dtest0,
      dtest1
    )
    invisible(gc())
  }

  list(
    f0 = f0,
    f1 = f1
  )
}


fit_bootstrap_aipw <- function(
  boot_dt,
  risk_result,
  config,
  outcome_code,
  log_file = NULL
) {
  pollutants <- config$model$pollutant_order
  pollutants_sc <- paste0(pollutants, "_sc")

  # Full conditional logistic fit supplies the prespecified starting vector.
  initialization_fit <- fit_full_clogit_model(
    dt = boot_dt,
    config = config,
    pollutants = pollutants
  )

  initialization_beta <- stats::coef(
    initialization_fit
  )[pollutants_sc]

  if (any(!is.finite(initialization_beta))) {
    stop(
      "Bootstrap six-pollutant conditional logistic starting fit ",
      "produced non-finite coefficients."
    )
  }

  chunks <- vector(
    "list",
    config$model$n_outer_folds
  )

  for (fold_id in seq_len(
    config$model$n_outer_folds
  )) {
    # Use an external scalar name (fold_id) and explicit column extraction.
    # This avoids data.table name shadowing between the loop variable and the
    # column named "fold".
    train_dt <- data.table::copy(
      boot_dt[
        boot_dt[["fold"]] != fold_id
      ]
    )

    test_dt <- data.table::copy(
      boot_dt[
        boot_dt[["fold"]] == fold_id
      ]
    )

    if (
      nrow(train_dt) == 0L ||
      nrow(test_dt) == 0L ||
      data.table::uniqueN(train_dt$id) == 0L ||
      data.table::uniqueN(test_dt$id) == 0L
    ) {
      stop(
        "Bootstrap outer fold ",
        fold_id,
        " contains no eligible training or held-out matched sets."
      )
    }

    prospective <- fit_prospective_clogit(
      train_dt = train_dt,
      test_dt = test_dt,
      config = config,
      log_file = NULL,
      label = paste0(
        "[", outcome_code,
        "] bootstrap fold ", fold_id, ":"
      )
    )

    test_dt[
      ,
      h_oof := prospective$h_test
    ]

    train_pairs <- build_pair_data(
      train_dt,
      config = config,
      include_h = FALSE
    )

    test_pairs <- build_pair_data(
      test_dt,
      config = config,
      include_h = TRUE
    )

    retrospective <- fit_xgb_retrospective_fixed(
      train_pairs = train_pairs,
      test_pairs = test_pairs,
      saved_parameters =
        risk_result$analysis$xgboost_best_parameters,
      config = config,
      outer_fold = fold_id,
      outcome_code = outcome_code
    )

    chunks[[fold_id]] <- make_solver_chunk(
      test_pairs = test_pairs,
      f0 = retrospective$f0,
      f1 = retrospective$f1,
      config = config
    )

    rm(
      train_dt,
      test_dt,
      train_pairs,
      test_pairs,
      prospective,
      retrospective
    )
    invisible(gc())
  }

  starts <- list(
    as.numeric(
      initialization_beta[pollutants_sc]
    ),
    rep(0, length(pollutants)),
    0.5 * as.numeric(
      initialization_beta[pollutants_sc]
    )
  )

  fit <- solve_aipw(
    chunks = chunks,
    starts = starts,
    config = config,
    log_file = log_file,
    label = paste0(
      "[", outcome_code, "] bootstrap"
    )
  )

  rm(initialization_fit)
  invisible(gc())

  list(
    fit = fit,
    chunks = chunks,
    solver_initialization_beta_scaled = initialization_beta
  )
}


bootstrap_set_multiplicity <- function(draws) {
  draws[
    ,
    .(
      multiplicity = .N
    ),
    by = source_id
  ]
}


build_one_bootstrap_shared_reference <- function(
  replicate_id,
  bootstrap_type,
  config,
  overwrite = FALSE,
  reference_probabilities = c(P5 = 0.05)
) {
  if (!identical(as.character(bootstrap_type)[1L], "matched_set")) {
    stop("Only the primary matched-set bootstrap is implemented.")
  }

  out_dir <- file.path(
    bootstrap_type_directory(
      config,
      bootstrap_type
    ),
    "shared"
  )

  ensure_directory(out_dir)

  output_path <- file.path(
    out_dir,
    sprintf(
      "shared_reference_%04d.rds",
      replicate_id
    )
  )

  if (
    file.exists(output_path) &&
    !overwrite
  ) {
    cached <- readRDS(output_path)
    if (all(names(reference_probabilities) %in% names(cached$reference))) {
      return(invisible(output_path))
    }
  }

  temp_dir <- file.path(
    out_dir,
    paste0(
      ".tmp_ref_",
      sprintf("%04d", replicate_id),
      "_",
      Sys.getpid()
    )
  )

  ensure_directory(temp_dir)

  cleanup_temp <- function() {
    if (dir.exists(temp_dir)) {
      unlink(
        temp_dir,
        recursive = TRUE,
        force = TRUE
      )
    }
  }

  on.exit(cleanup_temp(), add = TRUE)

  pollutants <- config$model$pollutant_order
  outcome_codes <- names(config$outcomes)

  city_parts <- vector(
    "list",
    length(outcome_codes)
  )

  for (i in seq_along(outcome_codes)) {
    code <- outcome_codes[i]
    outcome_cfg <- get_outcome_config(
      config,
      code
    )

    prepared <- prepare_outcome_data(
      data_path = outcome_cfg$data_path,
      outcome_code = code,
      config = config
    )

    dt <- prepared$data

    # Use the exact fixed fold map from the formal risk analysis for the
    # primary bootstrap.
    risk_path <- file.path(
      config$result_dir,
      code,
      "risk_result.rds"
    )

    if (!file.exists(risk_path)) {
      stop(
        "Risk result required before bootstrap: ",
        risk_path
      )
    }

    risk_result <- readRDS(risk_path)

    fold_map <- risk_result$analysis$fold_map[
      ,
      .(id, fold)
    ]

    dt[
      fold_map,
      fold_saved := i.fold,
      on = "id"
    ]

    dt[, fold := fold_saved]

    set_meta <- unique(
      dt[
        ,
        .(
          id,
          city,
          year,
          month,
          fold
        )
      ]
    )

    draws <- get_bootstrap_draws(
      set_meta = set_meta,
      replicate_id = replicate_id,
      outcome_code = code,
      bootstrap_type = bootstrap_type,
      config = config
    )

    mult <- bootstrap_set_multiplicity(
      draws
    )

    weighted_rows <- dt[
      mult,
      on = c(id = "source_id"),
      nomatch = 0L
    ]

    weighted_rows[
      ,
      bootstrap_weight :=
        sampled_day_weight * multiplicity
    ]

    for (p in pollutants) {
      tmp <- weighted_rows[
        ,
        .(
          value = get(p),
          weight = bootstrap_weight
        )
      ]

      atomic_save_rds(
        tmp,
        file.path(
          temp_dir,
          paste0(code, "__", p, ".rds")
        ),
        compress = FALSE
      )

      rm(tmp)
      invisible(gc())
    }

    # City-year exposure summaries are reconstructed by weighting each
    # matched-set-specific sampled-day mean by its bootstrap multiplicity.
    set_mean <- dt[
      ,
      c(
        list(
          city = city[1L],
          year = year[1L]
        ),
        lapply(.SD, mean)
      ),
      by = id,
      .SDcols = pollutants
    ]

    set_mean[
      mult,
      multiplicity := i.multiplicity,
      on = c(id = "source_id")
    ]

    set_mean <- set_mean[
      !is.na(multiplicity)
    ]

    city_parts[[i]] <- set_mean[
      ,
      c(
        list(
          total_multiplicity =
            sum(multiplicity)
        ),
        lapply(
          .SD,
          function(x) {
            sum(
              x * multiplicity
            )
          }
        )
      ),
      by = .(city, year),
      .SDcols = pollutants
    ]

    for (p in pollutants) {
      data.table::setnames(
        city_parts[[i]],
        p,
        paste0(p, "_weighted_sum")
      )
    }

    rm(
      dt,
      prepared,
      risk_result,
      set_meta,
      draws,
      mult,
      weighted_rows,
      set_mean
    )
    invisible(gc())
  }

  bootstrap_references <- lapply(reference_probabilities, function(prob) {
    setNames(numeric(length(pollutants)), pollutants)
  })

  for (p in pollutants) {
    parts <- lapply(
      outcome_codes,
      function(code) {
        readRDS(
          file.path(
            temp_dir,
            paste0(code, "__", p, ".rds")
          )
        )
      }
    )

    pooled <- data.table::rbindlist(
      parts,
      use.names = TRUE
    )

    q <- weighted_quantile(
      pooled$value,
      pooled$weight,
      as.numeric(reference_probabilities)
    )

    for (q_index in seq_along(reference_probabilities)) {
      bootstrap_references[[q_index]][p] <- q[q_index]
    }

    rm(parts, pooled, q)
    invisible(gc())
  }

  city_long <- data.table::rbindlist(
    city_parts,
    use.names = TRUE,
    fill = TRUE
  )

  weighted_sum_cols <- paste0(
    pollutants,
    "_weighted_sum"
  )

  city_year <- city_long[
    ,
    c(
      list(
        total_multiplicity =
          sum(total_multiplicity)
      ),
      lapply(.SD, sum)
    ),
    by = .(city, year),
    .SDcols = weighted_sum_cols
  ]

  for (p in pollutants) {
    city_year[
      ,
      (p) :=
        get(
          paste0(p, "_weighted_sum")
        ) /
        total_multiplicity
    ]
  }

  city_year[
    ,
    (weighted_sum_cols) := NULL
  ]

  baseline <- city_year[
    year == 2013L,
    c("city", pollutants),
    with = FALSE
  ]

  for (p in pollutants) {
    data.table::setnames(
      baseline,
      p,
      paste0(p, "_2013")
    )
  }

  contrast <- merge(
    city_year,
    baseline,
    by = "city",
    all.x = TRUE,
    sort = FALSE
  )

  for (p in pollutants) {
    contrast[
      ,
      (paste0("delta_", p)) :=
        get(paste0(p, "_2013")) -
        get(p)
    ]
  }

  contrast[
    ,
    has_2013_reference :=
      stats::complete.cases(.SD),
    .SDcols = paste0(
      pollutants,
      "_2013"
    )
  ]

  result <- list(
    analysis_revision = config$pipeline_revision,
    replicate_id = replicate_id,
    bootstrap_type = bootstrap_type,
    reference = bootstrap_references,
    city_year = list(
      exposure = city_year,
      contrast_2013 = contrast
    )
  )

  atomic_save_rds(
    result,
    output_path,
    compress = FALSE
  )

  invisible(output_path)
}


build_bootstrap_shared_reference <- function(
  replicate_ids,
  bootstrap_type = "matched_set",
  config = make_main_config(),
  overwrite = FALSE
) {
  if (!identical(as.character(bootstrap_type)[1L], "matched_set")) {
    stop("Only the primary matched-set bootstrap is implemented.")
  }
replicate_ids <- sort(
    unique(as.integer(replicate_ids))
  )
  outputs <- character(
    length(replicate_ids)
  )

  for (i in seq_along(replicate_ids)) {
    b <- replicate_ids[i]

    cat(
      sprintf(
        "%s | Building %s shared bootstrap reference %d\n",
        format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
        bootstrap_type,
        b
      )
    )

    outputs[i] <-
      build_one_bootstrap_shared_reference(
        replicate_id = b,
        bootstrap_type = bootstrap_type,
        config = config,
        overwrite = overwrite
      )
  }

  invisible(outputs)
}


summarize_2013_change_from_counts <- function(
  death_counts,
  beta_original,
  shared_bootstrap_reference,
  pollutants
) {
  contrast <- data.table::copy(
    shared_bootstrap_reference$city_year$contrast_2013
  )

  delta_cols <- paste0(
    "delta_",
    pollutants
  )

  contrast <- contrast[
    year > 2013L &
      has_2013_reference == TRUE &
      stats::complete.cases(
        contrast[, ..delta_cols]
      )
  ]

  xdt <- merge(
    death_counts,
    contrast[
      ,
      c(
        "city",
        "year",
        delta_cols
      ),
      with = FALSE
    ],
    by = c("city", "year"),
    all = FALSE,
    sort = FALSE
  )

  delta <- as.matrix(
    xdt[, ..delta_cols]
  )
  colnames(delta) <- pollutants

  linear_parts <- sweep(
    delta,
    2L,
    beta_original[pollutants],
    "*"
  )

  joint_change <-
    xdt$deaths *
    (
      stable_exp(
        rowSums(linear_parts)
      ) - 1
    )

  annual <- data.table::data.table(
    year = xdt$year,
    deaths = xdt$deaths,
    joint_mortality_change =
      joint_change
  )[
    ,
    .(
      deaths = sum(deaths),
      joint_mortality_change =
        sum(joint_mortality_change)
    ),
    by = year
  ]

  cumulative <- data.table::data.table(
    period = "2014-2019",
    deaths = sum(xdt$deaths),
    joint_mortality_change =
      sum(joint_change)
  )

  phi_rate <- shapley_exponential_matrix(
    linear_parts,
    mode = "change"
  )

  phi_number <- phi_rate * xdt$deaths

  annual_shapley <- data.table::rbindlist(
    lapply(
      seq_along(pollutants),
      function(j) {
        data.table::data.table(
          year = xdt$year,
          pollutant = pollutants[j],
          value = phi_number[, j]
        )[
          ,
          .(
            mortality_change =
              sum(value)
          ),
          by = .(year, pollutant)
        ]
      }
    ),
    use.names = TRUE
  )

  cumulative_shapley <- data.table::data.table(
    pollutant = pollutants,
    mortality_change =
      colSums(phi_number)
  )

  list(
    annual_joint = annual,
    cumulative_joint = cumulative,
    annual_shapley = annual_shapley,
    cumulative_shapley =
      cumulative_shapley
  )
}


run_one_outcome_bootstrap <- function(
  prepared,
  risk_result,
  replicate_id,
  bootstrap_type,
  shared_reference_path,
  config
) {
  dt <- prepared$data
  pollutants <- config$model$pollutant_order

  # Retain the original matched-set-level outer-fold assignment.
  fold_map <- risk_result$analysis$fold_map[, .(id, fold_saved = fold)]
  dt[fold_map, fold_saved := i.fold_saved, on = "id"]
  if (any(is.na(dt$fold_saved))) {
    stop("At least one matched set is missing from the retained primary fold map.")
  }
  dt[, fold := fold_saved]

  set_meta <- unique(
    dt[
      ,
      .(
        id,
        city,
        year,
        month,
        fold
      )
    ]
  )

  draws <- get_bootstrap_draws(
    set_meta = set_meta,
    replicate_id = replicate_id,
    outcome_code =
      risk_result$outcome$code,
    bootstrap_type = bootstrap_type,
    config = config
  )

  boot_dt <- expand_bootstrap_data(
    dt,
    draws
  )

  required_bootstrap_numeric <- c(
    "temp_mean",
    "rh_mean",
    pollutants,
    paste0(pollutants, "_sc")
  )

  nonfinite_bootstrap <- vapply(
    required_bootstrap_numeric,
    function(nm) {
      sum(!is.finite(boot_dt[[nm]]))
    },
    numeric(1)
  )

  if (any(nonfinite_bootstrap > 0L)) {
    stop(
      "Bootstrap expansion produced non-finite model inputs: ",
      paste(
        paste0(
          names(nonfinite_bootstrap)[nonfinite_bootstrap > 0L],
          "=",
          nonfinite_bootstrap[nonfinite_bootstrap > 0L]
        ),
        collapse = ", "
      )
    )
  }

  aipw <- fit_bootstrap_aipw(
    boot_dt = boot_dt,
    risk_result = risk_result,
    config = config,
    outcome_code =
      risk_result$outcome$code
  )

  fit <- aipw$fit

  if (
    !isTRUE(fit$converged) ||
    isTRUE(fit$unresolved)
  ) {
    return(list(
      replicate_id = replicate_id,
      bootstrap_type = bootstrap_type,
      outcome_code =
        risk_result$outcome$code,
      successful = FALSE,
      reason = "AIPW_NOT_ADMISSIBLE"
    ))
  }

  beta_scaled <- fit$beta
  names(beta_scaled) <- pollutants

  iqr <- risk_result$analysis$pollutant_iqr[
    pollutants
  ]

  beta_original <- beta_scaled / iqr
  rr_iqr <- stable_exp(beta_scaled)

  shared_ref <- readRDS(
    shared_reference_path
  )

  # P5 attributable burden uses resampled observed deaths.
  case_boot <- boot_dt[
    case == 1L,
    c(
      "id",
      "city",
      "year",
      pollutants
    ),
    with = FALSE
  ]

  p5 <- summarize_joint_p5_burden(
    case_dt = case_boot,
    beta_original = beta_original,
    p5 = shared_ref$reference$P5,
    pollutants = pollutants
  )

  # Section E uses the observed city-year death counts; the matched-set bootstrap
  # preserves the number of sampled sets within each outcome-specific city-year stratum.
  original_counts <- dt[
    case == 1L,
    .(
      deaths = .N
    ),
    by = .(city, year)
  ]

  change <- summarize_2013_change_from_counts(
    death_counts = original_counts,
    beta_original = beta_original,
    shared_bootstrap_reference =
      shared_ref,
    pollutants = pollutants
  )

  list(
    replicate_id = replicate_id,
    bootstrap_type = bootstrap_type,
    outcome_code =
      risk_result$outcome$code,
    successful = TRUE,

    beta_original = beta_original,
    beta_scaled = beta_scaled,
    RR_per_IQR = rr_iqr,

    P5 = list(
      annual_joint =
        p5$annual_joint,
      pooled_joint =
        p5$pooled_joint,
      annual_shapley =
        p5$annual_shapley[
          ,
          .(
            year,
            pollutant,
            shapley_AN,
            share
          )
        ],
      pooled_shapley =
        p5$pooled_shapley[
          ,
          .(
            pollutant,
            shapley_AN,
            share
          )
        ]
    ),

    change_2013 = {
      ch <- change

      ch$annual_shapley <- merge(
        ch$annual_shapley,
        ch$annual_joint[
          ,
          .(
            year,
            joint_mortality_change
          )
        ],
        by = "year",
        all.x = TRUE
      )

      ch$annual_shapley[
        ,
        share := ifelse(
          joint_mortality_change == 0,
          NA_real_,
          100 * mortality_change /
            joint_mortality_change
        )
      ]

      ch$cumulative_shapley[
        ,
        joint_mortality_change :=
          ch$cumulative_joint$
            joint_mortality_change[1L]
      ]

      ch$cumulative_shapley[
        ,
        share := ifelse(
          joint_mortality_change == 0,
          NA_real_,
          100 * mortality_change /
            joint_mortality_change
        )
      ]

      ch
    },

    diagnostics = list(
      iterations = fit$iterations,
      final_score_max_abs =
        max(abs(fit$score))
    )
  )
}


run_outcome_bootstrap <- function(
  outcome_code,
  replicate_ids,
  bootstrap_type = "matched_set",
  config = make_main_config(),
  overwrite = FALSE
) {
  assert_required_packages()
  if (!identical(as.character(bootstrap_type)[1L], "matched_set")) {
    stop("Only the primary matched-set bootstrap is implemented.")
  }
replicate_ids <- sort(
    unique(as.integer(replicate_ids))
  )

  outcome_cfg <- get_outcome_config(
    config,
    outcome_code
  )

  risk_path <- file.path(
    config$result_dir,
    outcome_code,
    "risk_result.rds"
  )

  if (!file.exists(risk_path)) {
    stop(
      "Risk result does not exist: ",
      risk_path
    )
  }

  risk_result <- readRDS(
    risk_path
  )

  prepared <- prepare_outcome_data(
    data_path = outcome_cfg$data_path,
    outcome_code = outcome_code,
    config = config
  )
  out_dir <- file.path(
    bootstrap_type_directory(
      config,
      bootstrap_type
    ),
    outcome_code
  )

  ensure_directory(out_dir)

  shared_dir <- file.path(
    bootstrap_type_directory(
      config,
      bootstrap_type
    ),
    "shared"
  )

  outputs <- character(
    length(replicate_ids)
  )

  for (i in seq_along(replicate_ids)) {
    b <- replicate_ids[i]

    output_path <- file.path(
      out_dir,
      sprintf(
        "replicate_%04d.rds",
        b
      )
    )

    outputs[i] <- output_path

    if (
      file.exists(output_path) &&
      !overwrite
    ) {
      next
    }

    shared_path <- file.path(
      shared_dir,
      sprintf(
        "shared_reference_%04d.rds",
        b
      )
    )

    if (!file.exists(shared_path)) {
      stop(
        "Bootstrap shared reference is missing for replicate ",
        b, ": ", shared_path
      )
    }

    cat(
      sprintf(
        "%s | %s | %s | replicate %d START\n",
        format(
          Sys.time(),
          "%Y-%m-%d %H:%M:%S"
        ),
        outcome_code,
        bootstrap_type,
        b
      )
    )

    result <- tryCatch(
      run_one_outcome_bootstrap(
        prepared = prepared,
        risk_result = risk_result,
        replicate_id = b,
        bootstrap_type =
          bootstrap_type,
        shared_reference_path =
          shared_path,
        config = config
      ),
      error = function(e) {
        list(
          replicate_id = b,
          bootstrap_type =
            bootstrap_type,
          outcome_code =
            outcome_code,
          successful = FALSE,
          reason =
            paste0(
              "ERROR: ",
              conditionMessage(e)
            )
        )
      }
    )

    atomic_save_rds(
      result,
      output_path,
      compress = FALSE
    )

    cat(
      sprintf(
        "%s | %s | %s | replicate %d %s\n",
        format(
          Sys.time(),
          "%Y-%m-%d %H:%M:%S"
        ),
        outcome_code,
        bootstrap_type,
        b,
        if (isTRUE(result$successful)) {
          "COMPLETE"
        } else {
          paste0(
            "FAILED | ",
            if (is.null(result$reason)) {
              "UNKNOWN_REASON"
            } else {
              result$reason
            }
          )
        }
      )
    )

    rm(result)
    invisible(gc())
  }

  invisible(outputs)
}


percentile_ci <- function(
  x,
  probs = c(0.025, 0.975)
) {
  x <- x[is.finite(x)]

  if (length(x) == 0L) {
    return(c(
      lower = NA_real_,
      upper = NA_real_
    ))
  }

  q <- stats::quantile(
    x,
    probs = probs,
    na.rm = TRUE,
    names = FALSE,
    type = 7
  )

  setNames(
    q,
    c("lower", "upper")
  )
}


ci_if_sufficient <- function(
  x,
  success_fraction,
  minimum_success_fraction,
  n_planned = NULL
) {
  # The denominator is the planned replicate count, not the number of fits
  # that happened to converge or the number of nonmissing subgroup rows.
  if (is.null(n_planned)) {
    if (!is.finite(success_fraction) || success_fraction <= 0) {
      return(c(lower = NA_real_, upper = NA_real_))
    }
    n_planned <- ceiling(length(x) / success_fraction)
  }
  n_valid <- sum(is.finite(x))
  if (length(n_planned) != 1L || !is.finite(n_planned) || n_planned < 1L) {
    stop("n_planned must be a positive finite replicate count.")
  }
  if (n_valid / n_planned < minimum_success_fraction) {
    return(c(lower = NA_real_, upper = NA_real_))
  }
  percentile_ci(x)
}


collect_bootstrap_files <- function(
  outcome_code,
  bootstrap_type,
  replicate_ids,
  config
) {
  out_dir <- file.path(
    bootstrap_type_directory(
      config,
      bootstrap_type
    ),
    outcome_code
  )

  paths <- file.path(
    out_dir,
    sprintf(
      "replicate_%04d.rds",
      replicate_ids
    )
  )

  missing <- !file.exists(paths)

  if (any(missing)) {
    stop(
      "Missing bootstrap replicate files: ",
      paste(
        replicate_ids[missing],
        collapse = ", "
      )
    )
  }

  lapply(
    paths,
    readRDS
  )
}


finalize_outcome_bootstrap <- function(
  outcome_code,
  bootstrap_type = "matched_set",
  replicate_ids = NULL,
  config = make_main_config(),
  minimum_success_fraction = 0.95,
  overwrite = FALSE
) {
  if (!identical(as.character(bootstrap_type)[1L], "matched_set")) {
    stop("Only the primary matched-set bootstrap is implemented.")
  }
if (is.null(replicate_ids)) {
    B <- config$bootstrap$primary_replicates

    replicate_ids <- seq_len(B)
  }

  reps <- collect_bootstrap_files(
    outcome_code = outcome_code,
    bootstrap_type = bootstrap_type,
    replicate_ids = replicate_ids,
    config = config
  )

  ok <- vapply(
    reps,
    function(x) isTRUE(x$successful),
    logical(1)
  )

  success_fraction <- mean(ok)

  successful <- reps[ok]

  if (length(successful) == 0L) {
    failed_detail <- vapply(
      reps,
      function(x) {
        if (is.null(x$reason)) {
          "UNKNOWN_REASON"
        } else {
          as.character(x$reason)[1L]
        }
      },
      character(1)
    )

    stop(
      "No successful bootstrap replicates are available for outcome ",
      outcome_code,
      " (",
      bootstrap_type,
      "). Failure reasons: ",
      paste(
        paste0(
          replicate_ids,
          "=",
          failed_detail
        ),
        collapse = "; "
      )
    )
  }

  out_dir <- file.path(
    bootstrap_type_directory(
      config,
      bootstrap_type
    ),
    outcome_code
  )

  output_path <- file.path(
    out_dir,
    "bootstrap_inference.rds"
  )

  if (
    file.exists(output_path) &&
    !overwrite
  ) {
    stop(
      "Bootstrap summary already exists: ",
      output_path,
      ". Set overwrite = TRUE to replace it."
    )
  }

  risk_result <- readRDS(
    file.path(
      config$result_dir,
      outcome_code,
      "risk_result.rds"
    )
  )

  burden_result <- readRDS(
    file.path(
      config$result_dir,
      outcome_code,
      "burden_result.rds"
    )
  )

  pollutants <- config$model$pollutant_order

  # Risk RR confidence intervals.
  risk_ci <- data.table::rbindlist(
    lapply(
      seq_along(pollutants),
      function(j) {
        x <- vapply(
          successful,
          function(z) {
            z$RR_per_IQR[[j]]
          },
          numeric(1)
        )

        ci <- ci_if_sufficient(
          x,
          success_fraction =
            success_fraction,
          minimum_success_fraction =
            minimum_success_fraction,
          n_planned = config$bootstrap$primary_replicates
        )

        data.table::data.table(
          pollutant =
            pollutants[j],
          CI_low = ci["lower"],
          CI_high = ci["upper"]
        )
      }
    )
  )

  # Annual and pooled P5 joint burden.
  annual_joint_long <-
    data.table::rbindlist(
      lapply(
        successful,
        function(z) {
          x <- data.table::copy(
            z$P5$annual_joint
          )
          x[
            ,
            replicate_id :=
              z$replicate_id
          ]
          x
        }
      )
    )

  annual_joint_ci <- annual_joint_long[
    ,
    {
      ci_an <- ci_if_sufficient(
        joint_AN,
        success_fraction,
        minimum_success_fraction,
        n_planned = config$bootstrap$primary_replicates
      )
      ci_af <- ci_if_sufficient(
        joint_AF,
        success_fraction,
        minimum_success_fraction,
        n_planned = config$bootstrap$primary_replicates
      )
      .(
        joint_AN_CI_low =
          ci_an["lower"],
        joint_AN_CI_high =
          ci_an["upper"],
        joint_AF_CI_low =
          ci_af["lower"],
        joint_AF_CI_high =
          ci_af["upper"]
      )
    },
    by = year
  ]

  pooled_joint_long <-
    data.table::rbindlist(
      lapply(
        successful,
        function(z) {
          x <- data.table::copy(
            z$P5$pooled_joint
          )
          x[
            ,
            replicate_id :=
              z$replicate_id
          ]
          x
        }
      )
    )

  pooled_an_ci <- ci_if_sufficient(
    pooled_joint_long$joint_AN,
    success_fraction,
    minimum_success_fraction,
    n_planned = config$bootstrap$primary_replicates
  )
  pooled_af_ci <- ci_if_sufficient(
    pooled_joint_long$joint_AF,
    success_fraction,
    minimum_success_fraction,
    n_planned = config$bootstrap$primary_replicates
  )

  pooled_joint_ci <-
    data.table::data.table(
      joint_AN_CI_low =
        pooled_an_ci["lower"],
      joint_AN_CI_high =
        pooled_an_ci["upper"],
      joint_AF_CI_low =
        pooled_af_ci["lower"],
      joint_AF_CI_high =
        pooled_af_ci["upper"]
    )

  # P5 Shapley attributable-number confidence intervals.
  annual_shapley_long <-
    data.table::rbindlist(
      lapply(
        successful,
        function(z) {
          x <- data.table::copy(
            z$P5$annual_shapley
          )
          x[
            ,
            replicate_id :=
              z$replicate_id
          ]
          x
        }
      )
    )

  annual_shapley_ci <-
    annual_shapley_long[
      ,
      {
        ci <- ci_if_sufficient(
          shapley_AN,
          success_fraction,
          minimum_success_fraction,
          n_planned = config$bootstrap$primary_replicates
        )
        .(
          shapley_AN_CI_low =
            ci["lower"],
          shapley_AN_CI_high =
            ci["upper"]
        )
      },
      by = .(year, pollutant)
    ]

  pooled_shapley_long <-
    data.table::rbindlist(
      lapply(
        successful,
        function(z) {
          x <- data.table::copy(
            z$P5$pooled_shapley
          )
          x[
            ,
            replicate_id :=
              z$replicate_id
          ]
          x
        }
      )
    )

  pooled_shapley_ci <-
    pooled_shapley_long[
      ,
      {
        ci <- ci_if_sufficient(
          shapley_AN,
          success_fraction,
          minimum_success_fraction,
          n_planned = config$bootstrap$primary_replicates
        )
        .(
          shapley_AN_CI_low =
            ci["lower"],
          shapley_AN_CI_high =
            ci["upper"]
        )
      },
      by = pollutant
    ]

  annual_share_ci <-
    annual_shapley_long[
      ,
      {
        ci <- ci_if_sufficient(
          share,
          success_fraction,
          minimum_success_fraction,
          n_planned = config$bootstrap$primary_replicates
        )
        .(
          share_CI_low =
            ci["lower"],
          share_CI_high =
            ci["upper"]
        )
      },
      by = .(year, pollutant)
    ]

  annual_shapley_ci <- merge(
    annual_shapley_ci,
    annual_share_ci,
    by = c("year", "pollutant"),
    all = TRUE
  )

  pooled_share_ci <-
    pooled_shapley_long[
      ,
      {
        ci <- ci_if_sufficient(
          share,
          success_fraction,
          minimum_success_fraction,
          n_planned = config$bootstrap$primary_replicates
        )
        .(
          share_CI_low =
            ci["lower"],
          share_CI_high =
            ci["upper"]
        )
      },
      by = pollutant
    ]

  pooled_shapley_ci <- merge(
    pooled_shapley_ci,
    pooled_share_ci,
    by = "pollutant",
    all = TRUE
  )

  # Annual and cumulative 2013-reference mortality change.
  annual_change_long <-
    data.table::rbindlist(
      lapply(
        successful,
        function(z) {
          x <- data.table::copy(
            z$change_2013$annual_joint
          )
          x[
            ,
            replicate_id :=
              z$replicate_id
          ]
          x
        }
      )
    )

  annual_change_ci <-
    annual_change_long[
      ,
      {
        ci <- ci_if_sufficient(
          joint_mortality_change,
          success_fraction,
          minimum_success_fraction,
          n_planned = config$bootstrap$primary_replicates
        )
        .(
          CI_low = ci["lower"],
          CI_high = ci["upper"]
        )
      },
      by = year
    ]

  cumulative_change <- vapply(
    successful,
    function(z) {
      z$change_2013$cumulative_joint$
        joint_mortality_change[1L]
    },
    numeric(1)
  )

  cumulative_change_ci <-
    ci_if_sufficient(
      cumulative_change,
      success_fraction,
      minimum_success_fraction,
      n_planned = config$bootstrap$primary_replicates
    )

  annual_change_shapley_long <-
    data.table::rbindlist(
      lapply(
        successful,
        function(z) {
          x <- data.table::copy(
            z$change_2013$annual_shapley
          )
          x[
            ,
            replicate_id :=
              z$replicate_id
          ]
          x
        }
      )
    )

  annual_change_shapley_ci <-
    annual_change_shapley_long[
      ,
      {
        ci_num <- ci_if_sufficient(
          mortality_change,
          success_fraction,
          minimum_success_fraction,
          n_planned = config$bootstrap$primary_replicates
        )
        ci_share <- ci_if_sufficient(
          share,
          success_fraction,
          minimum_success_fraction,
          n_planned = config$bootstrap$primary_replicates
        )
        .(
          mortality_change_CI_low =
            ci_num["lower"],
          mortality_change_CI_high =
            ci_num["upper"],
          share_CI_low =
            ci_share["lower"],
          share_CI_high =
            ci_share["upper"]
        )
      },
      by = .(year, pollutant)
    ]

  cumulative_change_shapley_long <-
    data.table::rbindlist(
      lapply(
        successful,
        function(z) {
          x <- data.table::copy(
            z$change_2013$cumulative_shapley
          )
          x[
            ,
            replicate_id :=
              z$replicate_id
          ]
          x
        }
      )
    )

  cumulative_change_shapley_ci <-
    cumulative_change_shapley_long[
      ,
      {
        ci_num <- ci_if_sufficient(
          mortality_change,
          success_fraction,
          minimum_success_fraction,
          n_planned = config$bootstrap$primary_replicates
        )
        ci_share <- ci_if_sufficient(
          share,
          success_fraction,
          minimum_success_fraction,
          n_planned = config$bootstrap$primary_replicates
        )
        .(
          mortality_change_CI_low =
            ci_num["lower"],
          mortality_change_CI_high =
            ci_num["upper"],
          share_CI_low =
            ci_share["lower"],
          share_CI_high =
            ci_share["upper"]
        )
      },
      by = pollutant
    ]

  result <- list(
    analysis_revision = config$pipeline_revision,
    outcome_code = outcome_code,
    bootstrap_type = bootstrap_type,
    attempted =
      length(replicate_ids),
    successful =
      sum(ok),
    success_fraction =
      success_fraction,
    failed_replicates =
      replicate_ids[!ok],
    failed_reasons =
      lapply(
        reps[!ok],
        function(x) x$reason
      ),

    paper_results = list(
      risk_RR_per_IQR = risk_ci,
      P5_annual_joint =
        annual_joint_ci,
      P5_pooled_joint =
        pooled_joint_ci,
      P5_annual_shapley =
        annual_shapley_ci,
      P5_pooled_shapley =
        pooled_shapley_ci,
      mortality_change_annual =
        annual_change_ci,
      mortality_change_annual_shapley =
        annual_change_shapley_ci,
      mortality_change_cumulative_shapley =
        cumulative_change_shapley_ci,
      mortality_change_cumulative =
        data.table::data.table(
          CI_low =
            cumulative_change_ci[
              "lower"
            ],
          CI_high =
            cumulative_change_ci[
              "upper"
            ]
        )
    )
  )

  result$statistic_counts <- bootstrap_summarize_statistics(
    reps, config$bootstrap$primary_replicates, minimum_success_fraction
  )$statistic_counts

  atomic_save_rds(
    result,
    output_path,
    compress = FALSE
  )

  invisible(result)
}


finalize_combined_bootstrap <- function(
  bootstrap_type = "matched_set",
  replicate_ids = NULL,
  config = make_main_config(),
  minimum_success_fraction = 0.95,
  overwrite = FALSE
) {
  if (!identical(as.character(bootstrap_type)[1L], "matched_set")) {
    stop("Only the primary matched-set bootstrap is implemented.")
  }
if (is.null(replicate_ids)) {
    B <- config$bootstrap$primary_replicates

    replicate_ids <- seq_len(B)
  }

  outcome_codes <- names(
    config$outcomes
  )

  reps_by_outcome <- lapply(
    outcome_codes,
    function(code) {
      collect_bootstrap_files(
        outcome_code = code,
        bootstrap_type =
          bootstrap_type,
        replicate_ids =
          replicate_ids,
        config = config
      )
    }
  )

  names(reps_by_outcome) <-
    outcome_codes

  valid_rep <- vapply(
    seq_along(replicate_ids),
    function(i) {
      all(
        vapply(
          reps_by_outcome,
          function(x) {
            isTRUE(
              x[[i]]$successful
            )
          },
          logical(1)
        )
      )
    },
    logical(1)
  )

  success_fraction <- mean(
    valid_rep
  )

  valid_ids <- which(
    valid_rep
  )

  if (length(valid_ids) == 0L) {
    outcome_failure_summary <- vapply(
      outcome_codes,
      function(code) {
        reps <- reps_by_outcome[[code]]
        reasons <- vapply(
          reps,
          function(x) {
            if (isTRUE(x$successful)) {
              "SUCCESS"
            } else if (is.null(x$reason)) {
              "UNKNOWN_REASON"
            } else {
              as.character(x$reason)[1L]
            }
          },
          character(1)
        )

        paste0(
          code,
          ": ",
          paste(
            paste0(
              replicate_ids,
              "=",
              reasons
            ),
            collapse = "; "
          )
        )
      },
      character(1)
    )

    stop(
      "No bootstrap replicate was successful in all outcomes for ",
      bootstrap_type,
      ". ",
      paste(
        outcome_failure_summary,
        collapse = " | "
      )
    )
  }

  combined_rep <- lapply(
    valid_ids,
    function(i) {
      items <- lapply(
        reps_by_outcome,
        function(x) x[[i]]
      )

      # Annual P5 burden.
      annual <- data.table::rbindlist(
        lapply(
          items,
          function(z) {
            z$P5$annual_joint
          }
        )
      )[
        ,
        .(
          deaths = sum(deaths),
          joint_AN = sum(joint_AN)
        ),
        by = year
      ]

      annual[
        ,
        joint_AF :=
          joint_AN / deaths
      ]

      pooled <- data.table::rbindlist(
        lapply(
          items,
          function(z) {
            z$P5$pooled_joint
          }
        )
      )

      pooled_combined <-
        data.table::data.table(
          deaths =
            sum(pooled$deaths),
          joint_AN =
            sum(pooled$joint_AN)
        )

      pooled_combined[
        ,
        joint_AF :=
          joint_AN / deaths
      ]

      annual_shapley <-
        data.table::rbindlist(
          lapply(
            items,
            function(z) {
              z$P5$annual_shapley
            }
          )
        )[
          ,
          .(
            shapley_AN =
              sum(shapley_AN)
          ),
          by = .(year, pollutant)
        ]

      annual_shapley <- merge(
        annual_shapley,
        annual[
          ,
          .(year, joint_AN)
        ],
        by = "year",
        all.x = TRUE
      )

      annual_shapley[
        ,
        share := ifelse(
          joint_AN == 0,
          NA_real_,
          100 * shapley_AN /
            joint_AN
        )
      ]

      pooled_shapley <-
        data.table::rbindlist(
          lapply(
            items,
            function(z) {
              z$P5$pooled_shapley
            }
          )
        )[
          ,
          .(
            shapley_AN =
              sum(shapley_AN)
          ),
          by = pollutant
        ]

      pooled_shapley[
        ,
        share := ifelse(
          pooled_combined$joint_AN[1L] == 0,
          NA_real_,
          100 * shapley_AN /
            pooled_combined$joint_AN[1L]
        )
      ]

      annual_change <-
        data.table::rbindlist(
          lapply(
            items,
            function(z) {
              z$change_2013$
                annual_joint
            }
          )
        )[
          ,
          .(
            deaths = sum(deaths),
            joint_mortality_change =
              sum(
                joint_mortality_change
              )
          ),
          by = year
        ]

      cumulative_change <-
        sum(
          vapply(
            items,
            function(z) {
              z$change_2013$
                cumulative_joint$
                joint_mortality_change[
                  1L
                ]
            },
            numeric(1)
          )
        )

      annual_change_shapley <-
        data.table::rbindlist(
          lapply(
            items,
            function(z) {
              z$change_2013$
                annual_shapley
            }
          )
        )[
          ,
          .(
            mortality_change =
              sum(mortality_change)
          ),
          by = .(year, pollutant)
        ]

      annual_change_shapley <- merge(
        annual_change_shapley,
        annual_change[
          ,
          .(
            year,
            joint_mortality_change
          )
        ],
        by = "year",
        all.x = TRUE
      )

      annual_change_shapley[
        ,
        share := ifelse(
          joint_mortality_change == 0,
          NA_real_,
          100 * mortality_change /
            joint_mortality_change
        )
      ]

      cumulative_change_shapley <-
        data.table::rbindlist(
          lapply(
            items,
            function(z) {
              z$change_2013$
                cumulative_shapley
            }
          )
        )[
          ,
          .(
            mortality_change =
              sum(mortality_change)
          ),
          by = pollutant
        ]

      cumulative_change_shapley[
        ,
        share := ifelse(
          cumulative_change == 0,
          NA_real_,
          100 * mortality_change /
            cumulative_change
        )
      ]

      list(
        replicate_id =
          replicate_ids[i],
        annual = annual,
        pooled = pooled_combined,
        annual_shapley =
          annual_shapley,
        pooled_shapley =
          pooled_shapley,
        annual_change =
          annual_change,
        cumulative_change =
          cumulative_change,
        annual_change_shapley =
          annual_change_shapley,
        cumulative_change_shapley =
          cumulative_change_shapley
      )
    }
  )

  annual_long <-
    data.table::rbindlist(
      lapply(
        combined_rep,
        function(z) {
          x <- data.table::copy(
            z$annual
          )
          x[
            ,
            replicate_id :=
              z$replicate_id
          ]
          x
        }
      )
    )

  annual_ci <- annual_long[
    ,
    {
      ci_an <- ci_if_sufficient(
        joint_AN,
        success_fraction,
        minimum_success_fraction,
        n_planned = config$bootstrap$primary_replicates
      )
      ci_af <- ci_if_sufficient(
        joint_AF,
        success_fraction,
        minimum_success_fraction,
        n_planned = config$bootstrap$primary_replicates
      )
      .(
        joint_AN_CI_low =
          ci_an["lower"],
        joint_AN_CI_high =
          ci_an["upper"],
        joint_AF_CI_low =
          ci_af["lower"],
        joint_AF_CI_high =
          ci_af["upper"]
      )
    },
    by = year
  ]

  pooled_an <- vapply(
    combined_rep,
    function(z) z$pooled$joint_AN[1L],
    numeric(1)
  )

  pooled_af <- vapply(
    combined_rep,
    function(z) z$pooled$joint_AF[1L],
    numeric(1)
  )

  pooled_an_ci <- ci_if_sufficient(
    pooled_an,
    success_fraction,
    minimum_success_fraction,
    n_planned = config$bootstrap$primary_replicates
  )
  pooled_af_ci <- ci_if_sufficient(
    pooled_af,
    success_fraction,
    minimum_success_fraction,
    n_planned = config$bootstrap$primary_replicates
  )

  annual_change_long <-
    data.table::rbindlist(
      lapply(
        combined_rep,
        function(z) {
          x <- data.table::copy(
            z$annual_change
          )
          x[
            ,
            replicate_id :=
              z$replicate_id
          ]
          x
        }
      )
    )

  annual_change_ci <-
    annual_change_long[
      ,
      {
        ci <- ci_if_sufficient(
          joint_mortality_change,
          success_fraction,
          minimum_success_fraction,
          n_planned = config$bootstrap$primary_replicates
        )
        .(
          CI_low = ci["lower"],
          CI_high = ci["upper"]
        )
      },
      by = year
    ]

  cumulative_change_ci <-
    ci_if_sufficient(
      vapply(
        combined_rep,
        function(z) {
          z$cumulative_change
        },
        numeric(1)
      ),
      success_fraction,
      minimum_success_fraction,
      n_planned = config$bootstrap$primary_replicates
    )

  combined_annual_shapley_long <-
    data.table::rbindlist(
      lapply(
        combined_rep,
        function(z) {
          x <- data.table::copy(
            z$annual_shapley
          )
          x[
            ,
            replicate_id :=
              z$replicate_id
          ]
          x
        }
      )
    )

  combined_annual_shapley_ci <-
    combined_annual_shapley_long[
      ,
      {
        ci_num <- ci_if_sufficient(
          shapley_AN,
          success_fraction,
          minimum_success_fraction,
          n_planned = config$bootstrap$primary_replicates
        )
        ci_share <- ci_if_sufficient(
          share,
          success_fraction,
          minimum_success_fraction,
          n_planned = config$bootstrap$primary_replicates
        )
        .(
          shapley_AN_CI_low =
            ci_num["lower"],
          shapley_AN_CI_high =
            ci_num["upper"],
          share_CI_low =
            ci_share["lower"],
          share_CI_high =
            ci_share["upper"]
        )
      },
      by = .(year, pollutant)
    ]

  combined_pooled_shapley_long <-
    data.table::rbindlist(
      lapply(
        combined_rep,
        function(z) {
          x <- data.table::copy(
            z$pooled_shapley
          )
          x[
            ,
            replicate_id :=
              z$replicate_id
          ]
          x
        }
      )
    )

  combined_pooled_shapley_ci <-
    combined_pooled_shapley_long[
      ,
      {
        ci_num <- ci_if_sufficient(
          shapley_AN,
          success_fraction,
          minimum_success_fraction,
          n_planned = config$bootstrap$primary_replicates
        )
        ci_share <- ci_if_sufficient(
          share,
          success_fraction,
          minimum_success_fraction,
          n_planned = config$bootstrap$primary_replicates
        )
        .(
          shapley_AN_CI_low =
            ci_num["lower"],
          shapley_AN_CI_high =
            ci_num["upper"],
          share_CI_low =
            ci_share["lower"],
          share_CI_high =
            ci_share["upper"]
        )
      },
      by = pollutant
    ]

  combined_annual_change_shapley_long <-
    data.table::rbindlist(
      lapply(
        combined_rep,
        function(z) {
          x <- data.table::copy(
            z$annual_change_shapley
          )
          x[
            ,
            replicate_id :=
              z$replicate_id
          ]
          x
        }
      )
    )

  combined_annual_change_shapley_ci <-
    combined_annual_change_shapley_long[
      ,
      {
        ci_num <- ci_if_sufficient(
          mortality_change,
          success_fraction,
          minimum_success_fraction,
          n_planned = config$bootstrap$primary_replicates
        )
        ci_share <- ci_if_sufficient(
          share,
          success_fraction,
          minimum_success_fraction,
          n_planned = config$bootstrap$primary_replicates
        )
        .(
          mortality_change_CI_low =
            ci_num["lower"],
          mortality_change_CI_high =
            ci_num["upper"],
          share_CI_low =
            ci_share["lower"],
          share_CI_high =
            ci_share["upper"]
        )
      },
      by = .(year, pollutant)
    ]

  combined_cumulative_change_shapley_long <-
    data.table::rbindlist(
      lapply(
        combined_rep,
        function(z) {
          x <- data.table::copy(
            z$cumulative_change_shapley
          )
          x[
            ,
            replicate_id :=
              z$replicate_id
          ]
          x
        }
      )
    )

  combined_cumulative_change_shapley_ci <-
    combined_cumulative_change_shapley_long[
      ,
      {
        ci_num <- ci_if_sufficient(
          mortality_change,
          success_fraction,
          minimum_success_fraction,
          n_planned = config$bootstrap$primary_replicates
        )
        ci_share <- ci_if_sufficient(
          share,
          success_fraction,
          minimum_success_fraction,
          n_planned = config$bootstrap$primary_replicates
        )
        .(
          mortality_change_CI_low =
            ci_num["lower"],
          mortality_change_CI_high =
            ci_num["upper"],
          share_CI_low =
            ci_share["lower"],
          share_CI_high =
            ci_share["upper"]
        )
      },
      by = pollutant
    ]

  result <- list(
    analysis_revision = config$pipeline_revision,
    outcome_code = "COMBINED",
    bootstrap_type = bootstrap_type,
    attempted =
      length(replicate_ids),
    successful =
      length(valid_ids),
    success_fraction =
      success_fraction,
    valid_replicates =
      replicate_ids[valid_rep],

    paper_results = list(
      P5_annual_joint =
        annual_ci,
      P5_pooled_joint =
        data.table::data.table(
          joint_AN_CI_low =
            pooled_an_ci["lower"],
          joint_AN_CI_high =
            pooled_an_ci["upper"],
          joint_AF_CI_low =
            pooled_af_ci["lower"],
          joint_AF_CI_high =
            pooled_af_ci["upper"]
        ),
      P5_annual_shapley =
        combined_annual_shapley_ci,
      P5_pooled_shapley =
        combined_pooled_shapley_ci,
      mortality_change_annual =
        annual_change_ci,
      mortality_change_annual_shapley =
        combined_annual_change_shapley_ci,
      mortality_change_cumulative_shapley =
        combined_cumulative_change_shapley_ci,
      mortality_change_cumulative =
        data.table::data.table(
          CI_low =
            cumulative_change_ci[
              "lower"
            ],
          CI_high =
            cumulative_change_ci[
              "upper"
            ]
        )
    )
  )

  combined_dir <- file.path(
    bootstrap_type_directory(
      config,
      bootstrap_type
    ),
    "combined"
  )

  ensure_directory(
    combined_dir
  )

  output_path <- file.path(
    combined_dir,
    "bootstrap_inference.rds"
  )

  if (
    file.exists(output_path) &&
    !overwrite
  ) {
    stop(
      "Combined bootstrap summary already exists: ",
      output_path,
      ". Set overwrite = TRUE to replace it."
    )
  }

  combined_audit_reps <- lapply(seq_along(replicate_ids), function(i) {
    bootstrap_combine_replicate(lapply(reps_by_outcome, function(x) x[[i]]),
      replicate_ids[i])
  })
  combined_audit <- bootstrap_summarize_statistics(
    combined_audit_reps, config$bootstrap$primary_replicates,
    minimum_success_fraction
  )
  result$statistic_counts <- combined_audit$statistic_counts
  # A combined statistic needs the corresponding value from every outcome.
  # Replace the CI tables with the same checked values used by the count audit,
  # so a missing outcome row cannot silently become a two-outcome total.
  for (table_name in intersect(names(result$paper_results),
                               names(combined_audit$paper_results))) {
    result$paper_results[[table_name]] <- combined_audit$paper_results[[table_name]]
  }

  atomic_save_rds(
    result,
    output_path,
    compress = FALSE
  )

  invisible(result)
}


###############################################################################
# Example calls
###############################################################################
# config <- make_main_config()
# ids <- seq_len(config$bootstrap$primary_replicates)
# build_bootstrap_shared_reference(ids, config = config, overwrite = FALSE)
# for (code in names(config$outcomes)) {
#   run_outcome_bootstrap(code, ids, config = config, overwrite = FALSE)
#   finalize_outcome_bootstrap(code, replicate_ids = NULL, config = config, overwrite = TRUE)
# }
# finalize_combined_bootstrap(config = config, overwrite = TRUE)

###############################################################################
# Complete-refit sensitivity bootstrap. Existing primary estimators and paths
# above are retained. Each scenario is explicitly requested; no primary or
# simulation analysis is rerun by these interfaces.
###############################################################################

sensitivity_bootstrap_revision <- function() {
  "sensitivity_spline_aipw_v1_20260921"
}

bootstrap_file_signature <- function(paths) {
  paths <- unique(normalizePath(paths, winslash = "/", mustWork = TRUE))
  info <- file.info(paths)
  data.frame(path = paths, size = as.numeric(info$size),
             modified = as.numeric(info$mtime), stringsAsFactors = FALSE)
}

bootstrap_object_fingerprint <- function(x) {
  tmp <- tempfile("bootstrap_signature_", fileext = ".rds")
  on.exit(unlink(tmp), add = TRUE)
  saveRDS(x, tmp, version = 2)
  unname(tools::md5sum(tmp))
}

sensitivity_bootstrap_signature <- function(scenario, base_config) {
  cfg <- make_sensitivity_config(scenario, base_config)
  codes <- names(base_config$outcomes)
  source_files <- file.path(SCRIPT_DIR, c("00_config.R", "01_common_functions.R",
    "02_risk_analysis.R", "03_shared_reference.R", "04_burden_analysis.R",
    "06_bootstrap_inference.R", "07_sensitivity_analysis.R"))
  point_files <- file.path(cfg$result_dir, codes, "sensitivity_result.rds")
  primary_risk <- file.path(base_config$result_dir, codes, "risk_result.rds")
  input_files <- vapply(base_config$outcomes, function(x) x$data_path, character(1))
  ref_cfg <- if (sensitivity_requires_new_shared_reference(scenario)) cfg else base_config
  shared_path <- file.path(ref_cfg$result_dir, "shared", "shared_reference.rds")
  bootstrap_object_fingerprint(list(
    revision = sensitivity_bootstrap_revision(), scenario = scenario,
    configuration = cfg, code_md5 = tools::md5sum(source_files),
    # Input metadata detects normal replacement without rereading very large
    # mortality files merely to resume a bootstrap. overwrite=TRUE explicitly
    # invalidates checkpoints if source files were changed preserving metadata.
    input_files = bootstrap_file_signature(input_files),
    point_md5 = tools::md5sum(point_files),
    primary_risk_md5 = tools::md5sum(primary_risk),
    shared_reference_md5 = tools::md5sum(shared_path)
  ))
}

bootstrap_bind_reference <- function(path, signature, overwrite = FALSE) {
  marker <- paste0(path, ".sensitivity_signature.rds")
  if (file.exists(path) && file.exists(marker) && !overwrite) {
    previous <- readRDS(marker)
    if (!identical(previous, signature)) {
      stop("Sensitivity reference cache is stale: ", path,
           ". Rerun this scenario with overwrite = TRUE.")
    }
  }
  invisible(marker)
}

sensitivity_ensure_points <- function(scenario, base_config, overwrite = FALSE) {
  cfg <- make_sensitivity_config(scenario, base_config)
  if (sensitivity_requires_new_shared_reference(scenario)) {
    ref_path <- file.path(cfg$result_dir, "shared", "shared_reference.rds")
    if (!file.exists(ref_path) || overwrite) {
      build_sensitivity_shared_reference(scenario, base_config, overwrite = overwrite)
    }
  }
  for (code in names(base_config$outcomes)) {
    path <- file.path(cfg$result_dir, code, "sensitivity_result.rds")
    current <- if (file.exists(path)) readRDS(path) else NULL
    spline_current <- !identical(scenario, "flexible_spline") ||
      (!is.null(current) &&
       identical(current$sensitivity_revision, sensitivity_bootstrap_revision()) &&
       !is.null(current$analysis$beta_basis) &&
       !is.null(current$analysis$xgboost_best_parameters))
    if (is.null(current) || overwrite || !spline_current) {
      run_sensitivity_analysis(code, scenario, base_config,
        overwrite = overwrite || file.exists(path))
    } else if (identical(scenario, "flexible_spline")) {
      # The cached spline entry point also compares the frozen basis with the
      # current shared specification; old coefficients cannot follow a new basis.
      run_sensitivity_analysis(code, scenario, base_config, overwrite = FALSE)
    }
  }
  invisible(cfg)
}

bootstrap_add_change_shares <- function(change) {
  change <- lapply(change, data.table::copy)
  change$annual_shapley <- merge(
    change$annual_shapley[, setdiff(names(change$annual_shapley),
      c("joint_mortality_change", "share")), with = FALSE],
    change$annual_joint[, .(year, joint_mortality_change)],
    by = "year", all.x = TRUE, sort = FALSE)
  change$annual_shapley[, share := ifelse(joint_mortality_change == 0,
    NA_real_, 100 * mortality_change / joint_mortality_change)]
  total <- change$cumulative_joint$joint_mortality_change[1L]
  change$cumulative_shapley[, joint_mortality_change := total]
  change$cumulative_shapley[, share := ifelse(total == 0, NA_real_,
    100 * mortality_change / total)]
  change
}

bootstrap_compact_burden <- function(p5, change) {
  annual_shapley <- data.table::copy(p5$annual_shapley)
  pooled_shapley <- data.table::copy(p5$pooled_shapley)
  if (!"shapley_AF" %in% names(annual_shapley)) {
    annual_shapley <- merge(annual_shapley, p5$annual_joint[, .(year, deaths)],
      by = "year", all.x = TRUE, sort = FALSE, suffixes = c("", "_denom"))
    denom <- if ("deaths_denom" %in% names(annual_shapley))
      annual_shapley$deaths_denom else annual_shapley$deaths
    annual_shapley[, shapley_AF := shapley_AN / denom]
  }
  if (!"shapley_AF" %in% names(pooled_shapley)) {
    pooled_shapley[, shapley_AF := shapley_AN / p5$pooled_joint$deaths[1L]]
  }
  list(P5 = list(
    annual_joint = data.table::copy(p5$annual_joint),
    pooled_joint = data.table::copy(p5$pooled_joint),
    annual_shapley = annual_shapley[, .(year, pollutant, shapley_AN, shapley_AF, share)],
    pooled_shapley = pooled_shapley[, .(pollutant, shapley_AN, shapley_AF, share)]),
    change_2013 = bootstrap_add_change_shares(change))
}

run_one_spline_sensitivity_bootstrap <- function(prepared, point_result,
    replicate_id, shared_reference_path, base_config, outcome_code) {
  dt <- data.table::copy(prepared$data)
  fold_map <- point_result$analysis$fold_map
  if (is.null(fold_map)) stop("Spline point result lacks its retained fold map.")
  dt[fold_map[, .(id, saved_fold = fold)], saved_fold := i.saved_fold, on = "id"]
  if (anyNA(dt$saved_fold)) stop("Spline bootstrap fold map is incomplete.")
  dt[, fold := saved_fold]
  set_meta <- unique(dt[, .(id, city, year, month, fold)])
  draws <- get_bootstrap_draws(set_meta, replicate_id, outcome_code,
    bootstrap_type = "matched_set", config = base_config)
  boot_dt <- expand_bootstrap_data(dt, draws)
  fitted <- fit_spline_aipw(boot_dt,
    basis_spec = point_result$analysis$basis_spec,
    base_config = base_config,
    fixed_xgb_parameters = point_result$analysis$xgboost_best_parameters,
    outcome_code = outcome_code, collect_diagnostics = FALSE)
  if (length(fitted$beta_basis) != 18L || any(!is.finite(fitted$beta_basis))) {
    stop("Spline bootstrap produced invalid 18-dimensional coefficients.")
  }
  burden <- calculate_spline_burden(boot_dt, fitted$beta_basis,
    point_result$analysis$basis_spec, readRDS(shared_reference_path), base_config)
  compact <- bootstrap_compact_burden(burden$P5_joint_burden,
    burden$mortality_change_2013)
  c(list(replicate_id = replicate_id, bootstrap_type = "matched_set",
    outcome_code = outcome_code, successful = TRUE,
    beta_basis = fitted$beta_basis, diagnostics = fitted$diagnostics), compact)
}

run_one_p1_sensitivity_bootstrap <- function(prepared, risk_result,
    primary_replicate, replicate_id, shared_reference_path, base_config,
    outcome_code) {
  if (!isTRUE(primary_replicate$successful)) {
    return(list(replicate_id = replicate_id, bootstrap_type = "matched_set",
      outcome_code = outcome_code, successful = FALSE,
      reason = paste0("PRIMARY_REPLICATE_FAILED: ", primary_replicate$reason)))
  }
  dt <- data.table::copy(prepared$data)
  fmap <- risk_result$analysis$fold_map[, .(id, saved_fold = fold)]
  dt[fmap, saved_fold := i.saved_fold, on = "id"]
  if (anyNA(dt$saved_fold)) stop("P1 bootstrap fold map is incomplete.")
  dt[, fold := saved_fold]
  draws <- get_bootstrap_draws(unique(dt[, .(id, city, year, month, fold)]),
    replicate_id, outcome_code, "matched_set", base_config)
  boot_dt <- expand_bootstrap_data(dt, draws)
  pollutants <- base_config$model$pollutant_order
  shared <- readRDS(shared_reference_path)
  if (is.null(shared$reference$P1)) stop("P1 bootstrap reference is missing.")
  p1 <- summarize_joint_p5_burden(
    boot_dt[case == 1L, c("id", "city", "year", pollutants), with = FALSE],
    beta_original = primary_replicate$beta_original,
    p5 = shared$reference$P1, pollutants = pollutants)
  compact <- bootstrap_compact_burden(p1, primary_replicate$change_2013)
  c(list(replicate_id = replicate_id, bootstrap_type = "matched_set",
    outcome_code = outcome_code, successful = TRUE,
    beta_original = primary_replicate$beta_original,
    beta_scaled = primary_replicate$beta_scaled,
    RR_per_IQR = primary_replicate$RR_per_IQR), compact)
}

run_sensitivity_bootstrap <- function(scenario,
    base_config = make_main_config(), replicate_ids = NULL,
    overwrite = FALSE, outcome_codes = names(base_config$outcomes)) {
  assert_required_packages()
  cfg <- make_sensitivity_config(scenario, base_config)
  if (is.null(replicate_ids)) replicate_ids <- seq_len(base_config$bootstrap$primary_replicates)
  replicate_ids <- sort(unique(as.integer(replicate_ids)))
  if (!length(replicate_ids) || anyNA(replicate_ids) || any(replicate_ids < 1L) ||
      any(replicate_ids > base_config$bootstrap$primary_replicates)) {
    stop("replicate_ids must lie within the prespecified bootstrap sequence.")
  }
  if (!all(outcome_codes %in% names(base_config$outcomes))) stop("Unknown outcome code.")
  sensitivity_ensure_points(scenario, base_config, overwrite = overwrite)
  signature <- sensitivity_bootstrap_signature(scenario, base_config)
  uses_primary_reference <- !sensitivity_requires_new_shared_reference(scenario)
  reference_config <- if (uses_primary_reference) base_config else cfg
  ref_paths <- setNames(character(length(replicate_ids)), as.character(replicate_ids))
  for (b in replicate_ids) {
    path <- file.path(bootstrap_type_directory(reference_config), "shared",
      sprintf("shared_reference_%04d.rds", b))
    marker <- if (!uses_primary_reference)
      bootstrap_bind_reference(path, signature, overwrite) else NULL
    # Preserve valid primary P5 references. P1 adds its quantile using exactly
    # the primary sampling draws, without refitting the primary risk model.
    ref_paths[as.character(b)] <- build_one_bootstrap_shared_reference(
      b, "matched_set", reference_config,
      overwrite = !uses_primary_reference && overwrite,
      reference_probabilities = if (identical(scenario, "P1"))
        c(P1 = 0.01, P5 = 0.05) else c(P5 = 0.05))
    if (!is.null(marker)) atomic_save_rds(signature, marker)
  }
  for (code in outcome_codes) {
    outcome_cfg <- get_outcome_config(cfg, code)
    prepared <- prepare_outcome_data(outcome_cfg$data_path, code, cfg)
    point <- readRDS(file.path(cfg$result_dir, code, "sensitivity_result.rds"))
    risk_cfg <- if (scenario %in% c("P1", "flexible_spline")) base_config else cfg
    risk <- readRDS(file.path(risk_cfg$result_dir, code, "risk_result.rds"))
    out_dir <- file.path(bootstrap_type_directory(cfg), code)
    ensure_directory(out_dir)
    for (b in replicate_ids) {
      path <- file.path(out_dir, sprintf("replicate_%04d.rds", b))
      if (file.exists(path) && !overwrite) {
        previous <- readRDS(path)
        if (!identical(previous$cache_signature, signature)) {
          stop("Stale sensitivity bootstrap checkpoint: ", path,
            ". Rerun this scenario with overwrite = TRUE.")
        }
        next
      }
      cat(sprintf("%s | %s | %s | bootstrap %d START\n",
        format(Sys.time(), "%Y-%m-%d %H:%M:%S"), scenario, code, b))
      ans <- tryCatch({
        if (identical(scenario, "flexible_spline")) {
          run_one_spline_sensitivity_bootstrap(prepared, point, b,
            ref_paths[as.character(b)], base_config, code)
        } else if (identical(scenario, "P1")) {
          primary_path <- file.path(bootstrap_type_directory(base_config), code,
            sprintf("replicate_%04d.rds", b))
          if (!file.exists(primary_path)) stop("Missing primary replicate: ", primary_path)
          run_one_p1_sensitivity_bootstrap(prepared, risk, readRDS(primary_path),
            b, ref_paths[as.character(b)], base_config, code)
        } else {
          run_one_outcome_bootstrap(prepared, risk, b, "matched_set",
            ref_paths[as.character(b)], cfg)
        }
      }, error = function(e) list(replicate_id = b, bootstrap_type = "matched_set",
        outcome_code = code, successful = FALSE, reason = conditionMessage(e)))
      ans$scenario <- scenario
      ans$sensitivity_revision <- sensitivity_bootstrap_revision()
      ans$cache_signature <- signature
      atomic_save_rds(ans, path, compress = FALSE)
      cat(sprintf("%s | %s | %s | bootstrap %d %s\n",
        format(Sys.time(), "%Y-%m-%d %H:%M:%S"), scenario, code, b,
        if (isTRUE(ans$successful)) "COMPLETE" else paste("FAILED", ans$reason)))
      rm(ans)
      invisible(gc())
    }
    rm(prepared, point, risk)
    invisible(gc())
  }
  invisible(list(scenario = scenario, replicate_ids = replicate_ids,
    outcome_codes = outcome_codes, cache_signature = signature))
}

bootstrap_statistic_tables <- function(z) {
  if (!isTRUE(z$successful)) return(list())
  compact <- bootstrap_compact_burden(z$P5, z$change_2013)
  out <- list(
    P5_annual_joint = compact$P5$annual_joint,
    P5_pooled_joint = compact$P5$pooled_joint,
    P5_annual_shapley = compact$P5$annual_shapley,
    P5_pooled_shapley = compact$P5$pooled_shapley,
    mortality_change_annual = compact$change_2013$annual_joint,
    mortality_change_cumulative = compact$change_2013$cumulative_joint,
    mortality_change_annual_shapley = compact$change_2013$annual_shapley,
    mortality_change_cumulative_shapley = compact$change_2013$cumulative_shapley)
  if (!is.null(z$RR_per_IQR)) {
    out$risk_RR_per_IQR <- data.table::data.table(
      pollutant = names(z$RR_per_IQR), RR = as.numeric(z$RR_per_IQR))
  }
  if (!is.null(z$beta_basis)) {
    out$spline_basis_coefficients <- data.table::data.table(
      coefficient = names(z$beta_basis), estimate = as.numeric(z$beta_basis))
  }
  out
}

bootstrap_ci_specification <- function() {
  list(
    P5_annual_joint = list(keys = "year", values = c("joint_AN", "joint_AF")),
    P5_pooled_joint = list(keys = character(0), values = c("joint_AN", "joint_AF")),
    P5_annual_shapley = list(keys = c("year", "pollutant"),
      values = c("shapley_AN", "shapley_AF", "share")),
    P5_pooled_shapley = list(keys = "pollutant",
      values = c("shapley_AN", "shapley_AF", "share")),
    mortality_change_annual = list(keys = "year", values = "joint_mortality_change"),
    mortality_change_cumulative = list(keys = character(0), values = "joint_mortality_change"),
    mortality_change_annual_shapley = list(keys = c("year", "pollutant"),
      values = c("mortality_change", "share")),
    mortality_change_cumulative_shapley = list(keys = "pollutant",
      values = c("mortality_change", "share")),
    risk_RR_per_IQR = list(keys = "pollutant", values = "RR"),
    spline_basis_coefficients = list(keys = "coefficient", values = "estimate"))
}

bootstrap_summarize_statistics <- function(reps, n_planned,
    minimum_success_fraction = 0.95) {
  good <- reps[vapply(reps, function(z) isTRUE(z$successful), logical(1))]
  tables <- lapply(good, bootstrap_statistic_tables)
  specifications <- bootstrap_ci_specification()
  summaries <- list()
  count_tables <- list()
  for (table_name in names(specifications)) {
    spec <- specifications[[table_name]]
    parts <- lapply(seq_along(tables), function(i) {
      x <- tables[[i]][[table_name]]
      if (is.null(x) || !nrow(x)) return(NULL)
      x <- data.table::copy(x)
      x[, .replicate_id := good[[i]]$replicate_id]
      x
    })
    long <- data.table::rbindlist(parts, use.names = TRUE, fill = TRUE)
    if (!nrow(long)) next
    unique_keys <- c(".replicate_id", spec$keys)
    if (anyDuplicated(long[, ..unique_keys])) {
      stop("Duplicate rows for a bootstrap statistic: ", table_name)
    }
    summarize_group <- function(x) {
      ans <- list()
      for (value in spec$values) {
        values <- x[[value]]
        valid <- sum(is.finite(values))
        ci <- ci_if_sufficient(values, success_fraction = NA_real_,
          minimum_success_fraction = minimum_success_fraction,
          n_planned = n_planned)
        ci_prefix <- if (value %in% c("joint_mortality_change", "RR", "estimate"))
          "" else paste0(value, "_")
        ans[[paste0(ci_prefix, "CI_low")]] <- unname(ci["lower"])
        ans[[paste0(ci_prefix, "CI_high")]] <- unname(ci["upper"])
        ans[[paste0(value, "_n_valid")]] <- valid
        ans[[paste0(value, "_n_planned")]] <- n_planned
        ans[[paste0(value, "_valid_fraction")]] <- valid / n_planned
      }
      ans
    }
    summary <- if (length(spec$keys)) {
      long[, summarize_group(.SD), by = eval(spec$keys)]
    } else {
      data.table::as.data.table(summarize_group(long))
    }
    summaries[[table_name]] <- summary
    for (value in spec$values) {
      selected <- c(spec$keys, paste0(value, c("_n_valid", "_n_planned", "_valid_fraction")))
      counts <- data.table::copy(summary[, ..selected])
      data.table::setnames(counts,
        paste0(value, c("_n_valid", "_n_planned", "_valid_fraction")),
        c("n_valid", "n_planned", "valid_fraction"))
      counts[, `:=`(table = table_name, statistic = value,
        interval_reported = valid_fraction >= minimum_success_fraction)]
      count_tables[[length(count_tables) + 1L]] <- counts
    }
  }
  list(paper_results = summaries,
    statistic_counts = data.table::rbindlist(count_tables, use.names = TRUE, fill = TRUE))
}

bootstrap_sum_table <- function(items, component, table, keys, values) {
  pieces <- lapply(seq_along(items), function(i) {
    x <- data.table::copy(items[[i]][[component]][[table]])
    x[, .outcome_index := i]
    x
  })
  x <- data.table::rbindlist(pieces, use.names = TRUE, fill = TRUE)
  sum_group <- function(d) {
    complete <- nrow(d) == length(items) &&
      data.table::uniqueN(d$.outcome_index) == length(items)
    setNames(lapply(values, function(v) {
      if (!complete || any(!is.finite(d[[v]]))) NA_real_ else sum(d[[v]])
    }), values)
  }
  if (length(keys)) x[, sum_group(.SD), by = keys] else data.table::as.data.table(sum_group(x))
}

bootstrap_combine_replicate <- function(items, replicate_id) {
  if (!all(vapply(items, function(x) isTRUE(x$successful), logical(1)))) {
    return(list(replicate_id = replicate_id, successful = FALSE,
      reason = "At least one outcome bootstrap fit failed."))
  }
  annual <- bootstrap_sum_table(items, "P5", "annual_joint", "year", c("deaths", "joint_AN"))
  annual[, joint_AF := joint_AN / deaths]
  pooled <- bootstrap_sum_table(items, "P5", "pooled_joint", character(0), c("deaths", "joint_AN"))
  pooled[, joint_AF := joint_AN / deaths]
  annual_shapley <- bootstrap_sum_table(items, "P5", "annual_shapley",
    c("year", "pollutant"), "shapley_AN")
  annual_shapley <- merge(annual_shapley, annual[, .(year, deaths, joint_AN)],
    by = "year", all.x = TRUE, sort = FALSE)
  annual_shapley[, `:=`(shapley_AF = shapley_AN / deaths,
    share = ifelse(joint_AN == 0, NA_real_, 100 * shapley_AN / joint_AN))]
  pooled_shapley <- bootstrap_sum_table(items, "P5", "pooled_shapley", "pollutant", "shapley_AN")
  pooled_shapley[, `:=`(shapley_AF = shapley_AN / pooled$deaths[1L],
    share = ifelse(pooled$joint_AN[1L] == 0, NA_real_, 100 * shapley_AN / pooled$joint_AN[1L]))]
  change <- list(
    annual_joint = bootstrap_sum_table(items, "change_2013", "annual_joint",
      "year", c("deaths", "joint_mortality_change")),
    cumulative_joint = bootstrap_sum_table(items, "change_2013", "cumulative_joint",
      character(0), c("deaths", "joint_mortality_change")),
    annual_shapley = bootstrap_sum_table(items, "change_2013", "annual_shapley",
      c("year", "pollutant"), "mortality_change"),
    cumulative_shapley = bootstrap_sum_table(items, "change_2013", "cumulative_shapley",
      "pollutant", "mortality_change"))
  change$cumulative_joint[, period := "2014-2019"]
  compact <- bootstrap_compact_burden(list(annual_joint = annual,
    pooled_joint = pooled, annual_shapley = annual_shapley,
    pooled_shapley = pooled_shapley), change)
  c(list(replicate_id = replicate_id, successful = TRUE), compact)
}

finalize_sensitivity_bootstrap <- function(scenario,
    base_config = make_main_config(), replicate_ids = NULL, overwrite = TRUE) {
  cfg <- make_sensitivity_config(scenario, base_config)
  if (is.null(replicate_ids)) replicate_ids <- seq_len(cfg$bootstrap$primary_replicates)
  replicate_ids <- sort(unique(as.integer(replicate_ids)))
  codes <- names(base_config$outcomes)
  signature <- sensitivity_bootstrap_signature(scenario, base_config)
  reps_by_outcome <- lapply(codes, function(code) {
    reps <- collect_bootstrap_files(code, "matched_set", replicate_ids, cfg)
    valid <- vapply(seq_along(reps), function(i) {
      identical(reps[[i]]$cache_signature, signature) &&
        identical(as.integer(reps[[i]]$replicate_id), replicate_ids[i]) &&
        identical(reps[[i]]$sensitivity_revision, sensitivity_bootstrap_revision())
    }, logical(1))
    if (!all(valid)) stop("Stale/mismatched sensitivity checkpoints for ", code,
      ": ", paste(replicate_ids[!valid], collapse = ", "),
      ". Rerun that scenario with overwrite = TRUE.")
    reps
  })
  names(reps_by_outcome) <- codes
  reps_by_outcome$combined <- lapply(seq_along(replicate_ids), function(i) {
    bootstrap_combine_replicate(lapply(reps_by_outcome[codes], function(x) x[[i]]),
      replicate_ids[i])
  })
  outputs <- character(length(reps_by_outcome))
  names(outputs) <- names(reps_by_outcome)
  for (code in names(reps_by_outcome)) {
    reps <- reps_by_outcome[[code]]
    ok <- vapply(reps, function(x) isTRUE(x$successful), logical(1))
    summarized <- bootstrap_summarize_statistics(reps,
      n_planned = cfg$bootstrap$primary_replicates,
      minimum_success_fraction = cfg$bootstrap$minimum_success_fraction)
    result <- c(list(analysis_revision = cfg$pipeline_revision,
      sensitivity_revision = sensitivity_bootstrap_revision(),
      scenario = scenario, outcome_code = code, bootstrap_type = "matched_set",
      attempted = length(replicate_ids), planned = cfg$bootstrap$primary_replicates,
      successful = sum(ok), success_fraction = sum(ok) / cfg$bootstrap$primary_replicates,
      failed_replicates = replicate_ids[!ok],
      failed_reasons = lapply(reps[!ok], function(x) x$reason),
      cache_signature = signature), summarized)
    path <- file.path(bootstrap_type_directory(cfg), code, "bootstrap_inference.rds")
    if (file.exists(path) && !overwrite) stop("Sensitivity inference already exists: ", path)
    ensure_directory(dirname(path))
    atomic_save_rds(result, path, compress = FALSE)
    outputs[code] <- path
  }
  invisible(outputs)
}
