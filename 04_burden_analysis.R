###############################################################################
# File: 04_burden_analysis.R
# Project: Joint air-pollution mortality burden in China
# Module: 2 - Joint mortality burden and exact Shapley decomposition
# Revision: final empirical analysis
#
# Primary inputs:
#   1. One outcome-specific case-crossover RDS file.
#   2. The corresponding outcome-specific risk_result.rds.
#   3. The cross-outcome shared_reference.rds.
#
# Primary analyses:
#   A. Annual and pooled joint attributable burden under the pooled P5 reference.
#      All six pollutants are transformed simultaneously and the joint burden is
#      allocated to pollutants by exact Shapley decomposition.
#   B. Annual and cumulative mortality changes relative to city-specific 2013
#      sampled-risk-set exposure levels, with exact Shapley decomposition.
# Formal output:
#   <RESULT_DIR>/<OUTCOME_CODE>/burden_result.rds
#
# Uncertainty:
#   This file computes deterministic point estimates. Primary 95% confidence
#   intervals are added by 06_bootstrap_inference.R using the 1,000-replicate
#   matched-set complete-refit bootstrap.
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


all_nonempty_subsets <- function(p = 6L) {
  out <- vector("list", 2^p - 1L)
  idx <- 1L

  for (mask in seq_len(2^p - 1L)) {
    out[[idx]] <- which(
      as.logical(intToBits(mask)[seq_len(p)])
    )
    idx <- idx + 1L
  }

  out
}


shapley_exponential_matrix <- function(x, mode = c("attributable", "change")) {
  mode <- match.arg(mode)

  x <- as.matrix(x)
  storage.mode(x) <- "double"

  n <- nrow(x)
  p <- ncol(x)

  if (p != 6L) {
    stop("This implementation requires exactly six pollutants.")
  }

  # For v(S)=1-exp(-sum x_p), define q_p=exp(-x_p).
  # For v(S)=exp(sum x_p)-1, define q_p=exp(x_p).
  q <- if (mode == "attributable") {
    stable_exp(-x)
  } else {
    stable_exp(x)
  }

  # Shapley weight for subset size k among the remaining p-1 pollutants:
  # k!(p-k-1)! / p!
  weights <- vapply(
    0:(p - 1L),
    function(k) {
      factorial(k) * factorial(p - k - 1L) / factorial(p)
    },
    numeric(1)
  )

  phi <- matrix(
    0,
    nrow = n,
    ncol = p,
    dimnames = dimnames(x)
  )

  for (target in seq_len(p)) {
    others <- setdiff(seq_len(p), target)

    # Row-wise elementary symmetric polynomials of q_{-target}.
    # e[k+1] corresponds to subset size k.
    e <- matrix(0, nrow = n, ncol = p)
    e[, 1L] <- 1

    max_k <- 0L
    for (j in others) {
      max_k <- max_k + 1L
      for (k in seq(max_k, 1L, by = -1L)) {
        e[, k + 1L] <- e[, k + 1L] + e[, k] * q[, j]
      }
    }

    weighted_sum <- drop(e %*% weights)

    if (mode == "attributable") {
      phi[, target] <- (1 - q[, target]) * weighted_sum
    } else {
      phi[, target] <- (q[, target] - 1) * weighted_sum
    }
  }

  phi
}


summarize_joint_p5_burden <- function(
  case_dt,
  beta_original,
  p5,
  pollutants
) {
  delta <- sapply(
    pollutants,
    function(p) {
      pmax(case_dt[[p]] - p5[[p]], 0)
    }
  )

  colnames(delta) <- pollutants

  x <- sweep(
    delta,
    MARGIN = 2L,
    STATS = beta_original[pollutants],
    FUN = "*"
  )

  joint_af <- 1 - stable_exp(-rowSums(x))

  annual_joint <- data.table::data.table(
    year = case_dt$year,
    joint_AF_i = joint_af
  )[
    ,
    .(
      deaths = .N,
      joint_AN = sum(joint_AF_i),
      joint_AF = mean(joint_AF_i)
    ),
    by = year
  ]

  pooled_joint <- data.table::data.table(
    period = "2013-2019",
    deaths = nrow(case_dt),
    joint_AN = sum(joint_af),
    joint_AF = mean(joint_af)
  )

  phi <- shapley_exponential_matrix(
    x,
    mode = "attributable"
  )

  annual_shapley_parts <- vector("list", length(pollutants))

  for (j in seq_along(pollutants)) {
    p <- pollutants[j]

    tmp <- data.table::data.table(
      year = case_dt$year,
      value = phi[, j]
    )[
      ,
      .(
        shapley_AN = sum(value)
      ),
      by = year
    ]

    tmp[, pollutant := p]
    annual_shapley_parts[[j]] <- tmp
  }

  annual_shapley <- data.table::rbindlist(
    annual_shapley_parts,
    use.names = TRUE
  )

  annual_shapley <- merge(
    annual_shapley,
    annual_joint[, .(year, joint_AN)],
    by = "year",
    all.x = TRUE
  )

  annual_shapley[
    ,
    share := ifelse(
      joint_AN == 0,
      NA_real_,
      100 * shapley_AN / joint_AN
    )
  ]
  data.table::setorder(annual_shapley, year, pollutant)

  pooled_shapley <- data.table::data.table(
    pollutant = pollutants,
    shapley_AN = colSums(phi)
  )

  pooled_shapley[
    ,
    joint_AN := pooled_joint$joint_AN
  ]

  pooled_shapley[
    ,
    share := ifelse(
      joint_AN == 0,
      NA_real_,
      100 * shapley_AN / joint_AN
    )
  ]
  data.table::setorder(pooled_shapley, pollutant)

  # Additional AF-scale Shapley source tables. The established annual_shapley
  # and pooled_shapley objects above are left unchanged for full backward
  # compatibility with downstream combine/bootstrap modules.
  annual_shapley_AF <- merge(
    annual_shapley[, .(year, pollutant, shapley_AN)],
    annual_joint[, .(year, deaths)],
    by = "year",
    all.x = TRUE,
    sort = FALSE
  )
  annual_shapley_AF[
    ,
    shapley_AF := ifelse(
      deaths == 0,
      NA_real_,
      shapley_AN / deaths
    )
  ]
  data.table::setorder(annual_shapley_AF, year, pollutant)

  pooled_shapley_AF <- data.table::copy(
    pooled_shapley[, .(pollutant, shapley_AN)]
  )
  pooled_shapley_AF[, deaths := pooled_joint$deaths]
  pooled_shapley_AF[
    ,
    shapley_AF := ifelse(
      deaths == 0,
      NA_real_,
      shapley_AN / deaths
    )
  ]
  data.table::setorder(pooled_shapley_AF, pollutant)

  # Numerical Shapley efficiency check.
  max_error <- max(
    abs(rowSums(phi) - joint_af),
    na.rm = TRUE
  )

  list(
    annual_joint = annual_joint,
    pooled_joint = pooled_joint,
    annual_shapley = annual_shapley,
    pooled_shapley = pooled_shapley,
    annual_shapley_AF = annual_shapley_AF,
    pooled_shapley_AF = pooled_shapley_AF,
    shapley_efficiency_max_abs_error = max_error
  )
}


summarize_2013_change <- function(
  case_dt,
  beta_original,
  shared_reference,
  pollutants
) {
  death_counts <- case_dt[
    ,
    .(
      deaths = .N
    ),
    by = .(city, year)
  ]

  contrast <- data.table::copy(
    shared_reference$city_year$contrast_2013
  )

  delta_cols <- paste0("delta_", pollutants)

  contrast <- contrast[
    year > 2013L &
      has_2013_reference == TRUE &
      stats::complete.cases(contrast[, ..delta_cols])
  ]

  analysis_dt <- merge(
    death_counts,
    contrast[
      ,
      c("city", "year", delta_cols),
      with = FALSE
    ],
    by = c("city", "year"),
    all = FALSE,
    sort = FALSE
  )

  if (nrow(analysis_dt) == 0L) {
    stop(
      "No city-year observations are eligible for the 2013-reference ",
      "mortality-change analysis."
    )
  }

  delta <- as.matrix(
    analysis_dt[, ..delta_cols]
  )
  colnames(delta) <- pollutants

  x <- sweep(
    delta,
    MARGIN = 2L,
    STATS = beta_original[pollutants],
    FUN = "*"
  )

  rate_multiplier <- stable_exp(rowSums(x))
  joint_change <- analysis_dt$deaths * (rate_multiplier - 1)

  city_year_result <- analysis_dt[
    ,
    .(city, year, deaths)
  ]
  city_year_result[, rate_multiplier := rate_multiplier]
  city_year_result[, joint_mortality_change := joint_change]

  annual_joint <- city_year_result[
    ,
    .(
      deaths = sum(deaths),
      joint_mortality_change = sum(joint_mortality_change)
    ),
    by = year
  ]
  data.table::setorder(annual_joint, year)

  cumulative_joint <- data.table::data.table(
    period = "2014-2019",
    deaths = sum(city_year_result$deaths),
    joint_mortality_change = sum(
      city_year_result$joint_mortality_change
    )
  )

  # Shapley values are calculated for the rate-change function and then
  # multiplied by the observed city-year death count.
  phi_rate <- shapley_exponential_matrix(
    x,
    mode = "change"
  )

  phi_number <- phi_rate * analysis_dt$deaths

  annual_shapley_parts <- vector("list", length(pollutants))
  cumulative_shapley <- data.table::data.table(
    pollutant = pollutants,
    mortality_change = colSums(phi_number)
  )

  for (j in seq_along(pollutants)) {
    p <- pollutants[j]

    tmp <- data.table::data.table(
      year = analysis_dt$year,
      value = phi_number[, j]
    )[
      ,
      .(
        mortality_change = sum(value)
      ),
      by = year
    ]

    tmp[, pollutant := p]
    annual_shapley_parts[[j]] <- tmp
  }

  annual_shapley <- data.table::rbindlist(
    annual_shapley_parts,
    use.names = TRUE
  )

  annual_shapley <- merge(
    annual_shapley,
    annual_joint[
      ,
      .(year, joint_mortality_change)
    ],
    by = "year",
    all.x = TRUE
  )

  annual_shapley[
    ,
    share := ifelse(
      joint_mortality_change == 0,
      NA_real_,
      100 * mortality_change / joint_mortality_change
    )
  ]

  cumulative_shapley[
    ,
    joint_mortality_change :=
      cumulative_joint$joint_mortality_change
  ]

  cumulative_shapley[
    ,
    share := ifelse(
      joint_mortality_change == 0,
      NA_real_,
      100 * mortality_change / joint_mortality_change
    )
  ]

  max_error <- max(
    abs(
      rowSums(phi_number) -
        city_year_result$joint_mortality_change
    ),
    na.rm = TRUE
  )

  list(
    city_year_joint = city_year_result,
    annual_joint = annual_joint,
    cumulative_joint = cumulative_joint,
    annual_shapley = annual_shapley,
    cumulative_shapley = cumulative_shapley,
    shapley_efficiency_max_abs_error = max_error
  )
}


run_burden_analysis <- function(
  data_path,
  outcome_code,
  risk_result_path = NULL,
  shared_reference_path = NULL,
  outcome_name = NULL,
  config = make_main_config(),
  overwrite = FALSE
) {
  assert_required_packages()

  outcome_cfg <- get_outcome_config(config, outcome_code)

  if (is.null(outcome_name)) {
    outcome_name <- outcome_cfg$name
  }

  outcome_dir <- file.path(config$result_dir, outcome_code)
  ensure_directory(outcome_dir)

  output_path <- file.path(outcome_dir, "burden_result.rds")
  log_file <- file.path(outcome_dir, "burden_analysis.log")

  if (is.null(risk_result_path)) {
    risk_result_path <- file.path(
      outcome_dir,
      "risk_result.rds"
    )
  }

  if (is.null(shared_reference_path)) {
    shared_reference_path <- file.path(
      config$result_dir,
      "shared",
      "shared_reference.rds"
    )
  }

  if (!file.exists(risk_result_path)) {
    stop(
      "Risk result does not exist: ",
      risk_result_path
    )
  }

  if (!file.exists(shared_reference_path)) {
    stop(
      "Shared reference does not exist: ",
      shared_reference_path
    )
  }

  if (file.exists(output_path) && !overwrite) {
    stop(
      "Burden result already exists: ", output_path,
      ". Set overwrite = TRUE to replace it."
    )
  }

  if (file.exists(log_file)) {
    unlink(log_file)
  }

  analysis_log(
    paste0(
      "START BURDEN ANALYSIS | Outcome: ",
      outcome_code, " | ", outcome_name
    ),
    log_file
  )

  risk_result <- readRDS(risk_result_path)
  shared_reference <- readRDS(shared_reference_path)

  if (!identical(
    risk_result$outcome$code,
    outcome_code
  )) {
    stop(
      "The risk_result outcome code does not match the requested outcome."
    )
  }

  pollutants <- config$model$pollutant_order

  if (!identical(
    as.integer(risk_result$reproducibility$config$exposure$pollutant_lags),
    as.integer(config$exposure$pollutant_lags)
  )) {
    stop(
      "The risk_result pollutant lag specification does not match the current ",
      "burden-analysis configuration."
    )
  }

  if (!identical(
    as.integer(shared_reference$metadata$pollutant_lags),
    as.integer(config$exposure$pollutant_lags)
  )) {
    stop(
      "The shared_reference pollutant lag specification does not match the ",
      "current burden-analysis configuration."
    )
  }

  if (!identical(
    as.character(shared_reference$metadata$pollutant_order),
    as.character(pollutants)
  )) {
    stop(
      "Pollutant ordering in shared_reference does not match the analysis ",
      "configuration."
    )
  }

  beta_original <- risk_result$analysis$beta_original[pollutants]

  if (any(!is.finite(beta_original))) {
    stop(
      "Non-finite generalized AIPW coefficient detected in risk_result."
    )
  }

  prepared <- prepare_outcome_data(
    data_path = data_path,
    outcome_code = outcome_code,
    config = config,
    log_file = log_file
  )

  dt <- prepared$data

  case_dt <- dt[
    case == 1L,
    c("id", "city", "year", pollutants),
    with = FALSE
  ]

  analysis_log(
    paste0(
      "[", outcome_code,
      "] Calculating P5 joint attributable burden and exact Shapley values."
    ),
    log_file
  )

  p5_burden <- summarize_joint_p5_burden(
    case_dt = case_dt,
    beta_original = beta_original,
    p5 = shared_reference$reference$P5,
    pollutants = pollutants
  )

  if (
    !is.finite(p5_burden$shapley_efficiency_max_abs_error) ||
    p5_burden$shapley_efficiency_max_abs_error > 1e-8
  ) {
    stop(
      "P5 Shapley decomposition failed the numerical efficiency check."
    )
  }

  analysis_log(
    paste0(
      "[", outcome_code,
      "] Calculating mortality changes relative to city-specific 2013 exposure."
    ),
    log_file
  )

  change_2013 <- summarize_2013_change(
    case_dt = case_dt,
    beta_original = beta_original,
    shared_reference = shared_reference,
    pollutants = pollutants
  )

  if (
    !is.finite(change_2013$shapley_efficiency_max_abs_error) ||
    change_2013$shapley_efficiency_max_abs_error > 1e-6
  ) {
    stop(
      "2013-reference Shapley decomposition failed the numerical efficiency ",
      "check."
    )
  }



  result <- list(
    analysis_revision = config$pipeline_revision,
    outcome = list(
      code = outcome_code,
      name = outcome_name
    ),

    analysis = list(
      beta_original = beta_original,
      P5 = shared_reference$reference$P5,
      shared_reference_path = shared_reference_path,
      risk_result_path = risk_result_path
    ),

    paper_results = list(
      P5_joint_burden = p5_burden,
      mortality_change_2013 = change_2013
    ),

    uncertainty = list(
      status = "pending_matched_set_complete_refit_bootstrap"
    ),

    reproducibility = list(
      config = config,
      session_info = utils::sessionInfo()
    )
  )

  atomic_save_rds(
    result,
    output_path,
    compress = FALSE
  )

  analysis_log(
    paste0(
      "BURDEN ANALYSIS COMPLETE | Outcome: ",
      outcome_code,
      " | Saved: ",
      output_path
    ),
    log_file
  )

  rm(
    dt,
    case_dt,
    prepared,
    risk_result,
    shared_reference
  )
  invisible(gc())

  invisible(result)
}


###############################################################################
# Example calls
###############################################################################

# config <- make_main_config()
#
# burden_result <- run_burden_analysis(
#   data_path = config$outcomes$J00_J99$data_path,
#   outcome_code = "J00_J99",
#   outcome_name = config$outcomes$J00_J99$name,
#   config = config,
# #   overwrite = FALSE
# )
#
# burden_result <- run_burden_analysis(
#   data_path = config$outcomes$I00_I52$data_path,
#   outcome_code = "I00_I52",
#   outcome_name = config$outcomes$I00_I52$name,
#   config = config,
# #   overwrite = FALSE
# )
#
# burden_result <- run_burden_analysis(
#   data_path = config$outcomes$I60_I69$data_path,
#   outcome_code = "I60_I69",
#   outcome_name = config$outcomes$I60_I69$name,
#   config = config,
# #   overwrite = FALSE
# )
