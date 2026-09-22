###############################################################################
# File: 08_simulation_analysis.R
# Project: Joint air-pollution mortality burden in China
# Module: Strict double-robustness simulation analysis
#
# Purpose:
#   Compare the finite-sample performance of:
#     1) conventional six-pollutant conditional logistic regression;
#     2) outcome-model-only estimating equation;
#     3) exposure-model-only estimating equation; and
#     4) proposed generalized AIPW.
#
# Simulation objectives:
#   A. Verify the two double-robustness pathways using a correctly specified
#      prospective nuisance model and an analytic oracle retrospective
#      conditional-mean nuisance function.
#   B. Evaluate performance as multipollutant correlation varies.
#   C. Evaluate finite-sample behavior across matched-set sample sizes.
#   D. Compare linear and nonlinear nuisance-function data-generating mechanisms.
#
# Design:
#   - Four referent days per matched set.
#   - Six-dimensional log-linear structural mortality model.
#   - Exactly known retrospective conditional means under the correctly
#     specified exposure-nuisance scenarios.
#   - Deliberate prospective and retrospective misspecification pathways.
#   - Exact joint P5 burden and six-pollutant Shapley truth from independent
#     Monte Carlo reference and validation populations.
#
# Main performance targets:
#   - Six pollutant-specific beta coefficients.
#   - Joint P5 attributable fraction.
#   - Six pollutant-specific Shapley burden contributions.
#   - Numerical convergence.
#
# Formal output:
#   <RESULT_DIR>/simulation_strict_dr_v3/
#
# Compatibility:
#   Written for R 3.6.x syntax.
###############################################################################


###############################################################################
# 0. Script location and dependencies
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

# Source the validated estimating-equation solver used by the empirical pipeline.
BOOTSTRAP_SCRIPT <- file.path(SCRIPT_DIR, "06_bootstrap_inference.R")
if (file.exists(BOOTSTRAP_SCRIPT)) {
  source(BOOTSTRAP_SCRIPT)
}

suppressPackageStartupMessages({
  library(data.table)
  library(survival)
})


###############################################################################
# 1. Configuration
###############################################################################

make_simulation_config <- function(
  base_config = make_main_config()
) {
  B <- matrix(
    c(
      0.60,  0.20,  0.30, 0.15,  0.10,
      0.50,  0.25,  0.25, 0.10,  0.08,
      -0.40, -0.20, -0.20, 0.10, -0.05,
      0.35,  0.30,  0.20, 0.12,  0.10,
      0.45,  0.15,  0.15, 0.08,  0.05,
      0.30,  0.20,  0.10, 0.06,  0.05
    ),
    nrow = 6L,
    byrow = TRUE
  )
  
  pollutant_order <- c(
    "PM25",
    "PMcoarse",
    "O3",
    "NO2",
    "SO2",
    "CO"
  )
  
  rownames(B) <- pollutant_order
  colnames(B) <- c(
    "W1",
    "W2",
    "W1_sq_centered",
    "W1W2",
    "H"
  )
  
  beta0 <- c(
    PM25 = 0.040,
    PMcoarse = 0.030,
    O3 = 0.025,
    NO2 = 0.035,
    SO2 = 0.020,
    CO = 0.010
  )
  
  base_seed <- 20260917L
  
  if (
    !is.null(base_config$seeds) &&
    !is.null(base_config$seeds$simulation) &&
    is.finite(base_config$seeds$simulation)
  ) {
    base_seed <- as.integer(base_config$seeds$simulation)
  }
  
  list(
    pollutant_order = pollutant_order,
    B = B,
    beta0 = beta0,
    
    W1_values = seq(-1.5, 1.5, by = 0.5),
    W2_values = seq(-1.0, 1.0, by = 0.5),
    holiday_probability = 0.10,
    
    nuisance = list(
      W1 = 0.25,
      W2 = -0.15,
      W1_sq_centered = 0.20,
      W1W2 = 0.10,
      H = 0.20
    ),
    
    design = list(
      reference_n_sets = 5000L,
      n_referents = 4L,
      reference_rho = 0.70,
      reference_kappa = 1L,
      correlation_values = c(0.50, 0.70, 0.90),
      sample_size_values = c(1000L, 5000L, 10000L),
      kappa_values = c(0L, 1L)
    ),
    
    replication = list(
      n_replicates = 1000L
    ),
    
    validation = list(
      n_reference_sets = 50000L,
      n_validation_sets = 50000L
    ),
    
    solver = list(
      n_outer_folds = 3L
    ),
    
    simulation_version = "strict_dr_oracle_v3_20260918",
    seed = base_seed,
    base_config = base_config
  )
}


simulation_root <- function(sim_config) {
  out <- file.path(
    sim_config$base_config$result_dir,
    "simulation_strict_dr_v3"
  )
  
  dir.create(
    out,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  out
}


###############################################################################
# 2. Core data-generating mechanism
###############################################################################

sim_basis <- function(
  W1,
  W2,
  H,
  kappa
) {
  cbind(
    W1 = W1,
    W2 = W2,
    W1_sq_centered = kappa * (W1^2 - 1),
    W1W2 = kappa * W1 * W2,
    H = H
  )
}


sim_mu <- function(
  W1,
  W2,
  H,
  kappa,
  sim_config
) {
  basis <- sim_basis(
    W1,
    W2,
    H,
    kappa
  )
  
  out <- basis %*% t(sim_config$B)
  colnames(out) <- sim_config$pollutant_order
  out
}


sim_h <- function(
  W1,
  W2,
  H,
  kappa,
  sim_config
) {
  g <- sim_config$nuisance
  
  g$W1 * W1 +
    g$W2 * W2 +
    g$W1_sq_centered * kappa * (W1^2 - 1) +
    g$W1W2 * kappa * W1 * W2 +
    g$H * H
}


simulation_covariance <- function(
  rho,
  p = 6L
) {
  if (!is.finite(rho) || rho <= -1 / (p - 1) || rho >= 1) {
    stop("Invalid equicorrelation rho: ", rho)
  }
  
  out <- (1 - rho) * diag(p) +
    rho * matrix(1, p, p)
  
  dimnames(out) <- list(
    c("PM25", "PMcoarse", "O3", "NO2", "SO2", "CO"),
    c("PM25", "PMcoarse", "O3", "NO2", "SO2", "CO")
  )
  
  out
}


rmvnorm_zero <- function(
  n,
  Sigma
) {
  L <- chol(Sigma)
  
  Z <- matrix(
    stats::rnorm(n * ncol(Sigma)),
    nrow = n,
    ncol = ncol(Sigma)
  )
  
  Z %*% L
}


sample_sim_covariates <- function(
  n,
  sim_config
) {
  data.table(
    W1 = sample(
      sim_config$W1_values,
      n,
      replace = TRUE
    ),
    W2 = sample(
      sim_config$W2_values,
      n,
      replace = TRUE
    ),
    H = stats::rbinom(
      n,
      1L,
      sim_config$holiday_probability
    )
  )
}


case_exposure_tilt <- function(
  rho,
  sim_config
) {
  pollutants <- sim_config$pollutant_order
  Sigma <- simulation_covariance(
    rho,
    length(pollutants)
  )
  
  setNames(
    drop(
      Sigma %*%
        sim_config$beta0[pollutants]
    ),
    pollutants
  )
}


generate_simulated_matched_sets <- function(
  n_sets,
  n_referents,
  rho,
  kappa,
  sim_config,
  seed
) {
  set.seed(seed)
  
  pollutants <- sim_config$pollutant_order
  n_positions <- as.integer(n_referents + 1L)
  total <- as.integer(n_sets * n_positions)
  
  Sigma <- simulation_covariance(
    rho,
    length(pollutants)
  )
  
  W <- sample_sim_covariates(
    total,
    sim_config
  )
  
  mu <- sim_mu(
    W$W1,
    W$W2,
    W$H,
    kappa,
    sim_config
  )
  
  h <- sim_h(
    W$W1,
    W$W2,
    W$H,
    kappa,
    sim_config
  )
  
  beta <- sim_config$beta0[pollutants]
  tilt <- drop(Sigma %*% beta)
  log_mgf_constant <-
    0.5 * as.numeric(
      crossprod(
        beta,
        Sigma %*% beta
      )
    )
  
  log_normalizer <-
    drop(mu %*% beta) +
    log_mgf_constant
  
  prior_case_score <- h + log_normalizer
  prior_case_score <- matrix(
    prior_case_score,
    nrow = n_sets,
    ncol = n_positions,
    byrow = TRUE
  )
  
  case_position <- integer(n_sets)
  
  for (s in seq_len(n_sets)) {
    e <- prior_case_score[s, ]
    prob <- exp(e - max(e))
    prob <- prob / sum(prob)
    
    case_position[s] <- sample.int(
      n_positions,
      1L,
      prob = prob
    )
  }
  
  position <- rep(
    seq_len(n_positions),
    times = n_sets
  )
  
  id <- rep(
    seq_len(n_sets),
    each = n_positions
  )
  
  case <- as.integer(
    position == rep(
      case_position,
      each = n_positions
    )
  )
  
  A <- mu + rmvnorm_zero(
    total,
    Sigma
  )
  
  case_rows <- which(case == 1L)
  A[case_rows, ] <- sweep(
    A[case_rows, , drop = FALSE],
    2L,
    tilt,
    "+"
  )
  
  colnames(A) <- pollutants
  
  dt <- data.table(
    id = id,
    sampled_position = position,
    case = case,
    W1 = W$W1,
    W2 = W$W2,
    H = W$H
  )
  
  for (j in seq_along(pollutants)) {
    dt[, (pollutants[j]) := A[, j]]
  }
  
  dt[, W1_sq_centered := W1^2 - 1]
  dt[, W1W2 := W1 * W2]
  
  list(
    data = dt,
    Sigma = Sigma,
    case_tilt = setNames(
      tilt,
      pollutants
    )
  )
}


###############################################################################
# 3. Scenario grid
###############################################################################

nuisance_scenario_table <- function() {
  data.table(
    nuisance_scenario = c(
      "both_correct",
      "outcome_correct_exposure_misspecified",
      "outcome_misspecified_exposure_correct",
      "both_misspecified"
    ),
    outcome_correct = c(
      TRUE,
      TRUE,
      FALSE,
      FALSE
    ),
    exposure_correct = c(
      TRUE,
      FALSE,
      TRUE,
      FALSE
    ),
    primary_dr = c(
      TRUE,
      TRUE,
      TRUE,
      FALSE
    )
  )
}


build_simulation_scenario_grid <- function(
  sim_config = make_simulation_config()
) {
  d <- sim_config$design
  nuis <- nuisance_scenario_table()
  
  # 1. Reference experiment: all four nuisance scenarios.
  reference <- data.table(
    n_sets = d$reference_n_sets,
    rho = d$reference_rho,
    kappa = d$reference_kappa,
    nuisance_scenario = nuis$nuisance_scenario
  )
  
  # 2. Correlation extension:
  #    only the three primary DR scenarios; reference rho is shared.
  corr <- CJ(
    rho = d$correlation_values,
    nuisance_scenario =
      nuis[primary_dr == TRUE, nuisance_scenario],
    sorted = FALSE
  )
  
  corr[, `:=`(
    n_sets = d$reference_n_sets,
    kappa = d$reference_kappa
  )]
  
  # 3. Sample-size extension:
  #    only the three primary DR scenarios; reference N is shared.
  ssize <- CJ(
    n_sets = d$sample_size_values,
    nuisance_scenario =
      nuis[primary_dr == TRUE, nuisance_scenario],
    sorted = FALSE
  )
  
  ssize[, `:=`(
    rho = d$reference_rho,
    kappa = d$reference_kappa
  )]
  
  # 4. Nuisance nonlinearity extension:
  #    only the three primary DR scenarios; nonlinear kappa=1 reference is shared.
  nonlin <- CJ(
    kappa = d$kappa_values,
    nuisance_scenario =
      nuis[primary_dr == TRUE, nuisance_scenario],
    sorted = FALSE
  )
  
  nonlin[, `:=`(
    n_sets = d$reference_n_sets,
    rho = d$reference_rho
  )]
  
  grid <- unique(
    rbindlist(
      list(
        reference,
        corr,
        ssize,
        nonlin
      ),
      use.names = TRUE,
      fill = TRUE
    ),
    by = c(
      "n_sets",
      "rho",
      "kappa",
      "nuisance_scenario"
    )
  )
  
  grid <- merge(
    grid,
    nuis,
    by = "nuisance_scenario",
    all.x = TRUE,
    sort = FALSE
  )
  
  grid[, in_reference :=
         n_sets == d$reference_n_sets &
         abs(rho - d$reference_rho) < 1e-12 &
         kappa == d$reference_kappa]
  
  grid[, in_correlation :=
         primary_dr &
         n_sets == d$reference_n_sets &
         kappa == d$reference_kappa &
         rho %in% d$correlation_values]
  
  grid[, in_sample_size :=
         primary_dr &
         abs(rho - d$reference_rho) < 1e-12 &
         kappa == d$reference_kappa &
         n_sets %in% d$sample_size_values]
  
  grid[, in_nonlinearity :=
         primary_dr &
         n_sets == d$reference_n_sets &
         abs(rho - d$reference_rho) < 1e-12 &
         kappa %in% d$kappa_values]
  
  grid[
    ,
    scenario_id := sprintf(
      "N%d_rho%.2f_k%d_%s",
      n_sets,
      rho,
      kappa,
      nuisance_scenario
    )
  ]
  
  setorder(
    grid,
    -in_reference,
    n_sets,
    rho,
    kappa,
    nuisance_scenario
  )
  
  grid[, scenario_index := seq_len(.N)]
  
  if (nrow(grid) != 19L) {
    stop(
      "Expected 19 unique simulation scenarios, found ",
      nrow(grid),
      "."
    )
  }
  
  grid
}


###############################################################################
# 4. Cross-fitting and scaling
###############################################################################

assign_simulation_folds <- function(
  dt,
  k,
  seed
) {
  ids <- unique(dt[, .(id)])
  
  set.seed(seed)
  ids[, fold := sample(rep(seq_len(k), length.out = .N))]
  
  dt[
    ids,
    fold := i.fold,
    on = "id"
  ]
  
  dt
}


scale_simulation_exposures <- function(
  dt,
  pollutants
) {
  iqr <- vapply(
    pollutants,
    function(p) {
      stats::IQR(
        dt[[p]],
        na.rm = TRUE
      )
    },
    numeric(1)
  )
  
  if (any(!is.finite(iqr)) || any(iqr <= 0)) {
    stop("Invalid pollutant IQR in simulated dataset.")
  }
  
  for (p in pollutants) {
    dt[
      ,
      (paste0(p, "_sc")) :=
        get(p) / iqr[[p]]
    ]
  }
  
  list(
    data = dt,
    IQR = iqr
  )
}


###############################################################################
# 5. Ordered comparison construction
###############################################################################

build_sim_pairs <- function(
  dt,
  pollutants_sc
) {
  keep_cols <- c(
    "id",
    "W1",
    "W2",
    "H",
    "W1_sq_centered",
    "W1W2",
    pollutants_sc
  )
  
  # Held-out prospective nuisance predictions are needed only for test pairs.
  # Carry them through the pair constructor when they are present.
  if ("h_oof" %in% names(dt)) {
    keep_cols <- c(
      keep_cols,
      "h_oof"
    )
  }
  
  case_dt <- dt[
    case == 1L,
    keep_cols,
    with = FALSE
  ]
  
  ref_dt <- dt[
    case == 0L,
    keep_cols,
    with = FALSE
  ]
  
  ref_dt[, n_referent := .N, by = id]
  ref_dt[, pair_weight := 1 / (2 * n_referent)]
  ref_dt[, exposure_weight := 1 / n_referent]
  
  case_names <- setdiff(
    names(case_dt),
    "id"
  )
  
  ref_names <- setdiff(
    names(ref_dt),
    c(
      "id",
      "n_referent",
      "pair_weight",
      "exposure_weight"
    )
  )
  
  setnames(
    case_dt,
    case_names,
    paste0(case_names, "_case")
  )
  
  setnames(
    ref_dt,
    ref_names,
    paste0(ref_names, "_ctrl")
  )
  
  pairs <- merge(
    ref_dt,
    case_dt,
    by = "id",
    all.x = TRUE,
    sort = FALSE
  )
  
  for (p in pollutants_sc) {
    pairs[
      ,
      (paste0("z0_", p)) :=
        get(paste0(p, "_ctrl")) -
        get(paste0(p, "_case"))
    ]
  }
  
  pairs
}


###############################################################################
# 6. Prospective nuisance model
###############################################################################

prospective_rhs <- function(
  correct,
  kappa
) {
  # Correct specification follows the DGP.
  if (isTRUE(correct)) {
    if (kappa == 1L) {
      return(
        c(
          "W1",
          "W2",
          "W1_sq_centered",
          "W1W2",
          "H"
        )
      )
    }
    
    return(
      c(
        "W1",
        "W2",
        "H"
      )
    )
  }
  
  # Deliberate misspecification in both linear and nonlinear DGPs:
  # omit W2 and all nonlinear terms.
  c(
    "W1",
    "H"
  )
}


fit_prospective_nuisance <- function(
  train_dt,
  test_dt,
  pollutants_sc,
  correct,
  kappa
) {
  rhs_covars <- prospective_rhs(
    correct,
    kappa
  )
  
  form <- stats::as.formula(
    paste(
      "case ~",
      paste(
        c(
          pollutants_sc,
          rhs_covars,
          "strata(id)"
        ),
        collapse = " + "
      )
    )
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
  
  h_test <- rep(
    0,
    nrow(test_dt)
  )
  
  for (nm in rhs_covars) {
    if (
      nm %in% names(cf) &&
      is.finite(cf[[nm]])
    ) {
      h_test <- h_test +
        cf[[nm]] * test_dt[[nm]]
    }
  }
  
  list(
    fit = fit,
    h_test = h_test,
    covariates = rhs_covars
  )
}


fit_conventional_clogit <- function(
  dt,
  pollutants_sc,
  outcome_correct,
  kappa
) {
  rhs_covars <- prospective_rhs(
    outcome_correct,
    kappa
  )
  
  form <- stats::as.formula(
    paste(
      "case ~",
      paste(
        c(
          pollutants_sc,
          rhs_covars,
          "strata(id)"
        ),
        collapse = " + "
      )
    )
  )
  
  fit <- survival::clogit(
    form,
    data = dt,
    method = "efron",
    model = FALSE,
    x = FALSE,
    y = FALSE
  )
  
  beta <- stats::coef(fit)[pollutants_sc]
  
  list(
    beta_scaled = beta,
    converged =
      all(is.finite(beta))
  )
}


###############################################################################
# 7. Retrospective exposure nuisance model
###############################################################################

oracle_retrospective_means <- function(
  test_pairs,
  pollutant_iqr,
  rho,
  kappa,
  sim_config
) {
  pollutants <- sim_config$pollutant_order
  
  mu_ctrl <- sim_mu(
    test_pairs$W1_ctrl,
    test_pairs$W2_ctrl,
    test_pairs$H_ctrl,
    kappa,
    sim_config
  )
  
  mu_case <- sim_mu(
    test_pairs$W1_case,
    test_pairs$W2_case,
    test_pairs$H_case,
    kappa,
    sim_config
  )
  
  tilt <- case_exposure_tilt(
    rho,
    sim_config
  )[pollutants]
  
  f0_original <- sweep(
    mu_ctrl - mu_case,
    2L,
    tilt,
    "-"
  )
  
  f1_original <- sweep(
    mu_case - mu_ctrl,
    2L,
    tilt,
    "-"
  )
  
  f0 <- sweep(
    f0_original,
    2L,
    pollutant_iqr[pollutants],
    "/"
  )
  
  f1 <- sweep(
    f1_original,
    2L,
    pollutant_iqr[pollutants],
    "/"
  )
  
  colnames(f0) <- pollutants
  colnames(f1) <- pollutants
  
  list(
    f0 = f0,
    f1 = f1,
    type = "analytic_oracle"
  )
}


reduced_pair_features <- function(
  pairs,
  orientation = c(
    "control_first",
    "case_first"
  )
) {
  orientation <- match.arg(
    orientation
  )
  
  first <- if (
    orientation == "control_first"
  ) {
    "_ctrl"
  } else {
    "_case"
  }
  
  X <- cbind(
    intercept = 1,
    W1_first =
      pairs[[paste0("W1", first)]],
    W2_first =
      pairs[[paste0("W2", first)]],
    H_first =
      pairs[[paste0("H", first)]]
  )
  
  storage.mode(X) <- "double"
  X
}


fit_retrospective_misspecified <- function(
  train_pairs,
  test_pairs,
  pollutants_sc
) {
  Xtr <- reduced_pair_features(
    train_pairs,
    "control_first"
  )
  
  X0 <- reduced_pair_features(
    test_pairs,
    "control_first"
  )
  
  X1 <- reduced_pair_features(
    test_pairs,
    "case_first"
  )
  
  w <- train_pairs$exposure_weight
  
  f0 <- matrix(
    NA_real_,
    nrow = nrow(test_pairs),
    ncol = length(pollutants_sc)
  )
  
  f1 <- f0
  
  for (j in seq_along(pollutants_sc)) {
    y <- train_pairs[[
      paste0(
        "z0_",
        pollutants_sc[j]
      )
    ]]
    
    sw <- sqrt(w)
    
    fit <- stats::lm.fit(
      x = Xtr * sw,
      y = y * sw
    )
    
    cf <- fit$coefficients
    cf[!is.finite(cf)] <- 0
    
    f0[, j] <- drop(
      X0 %*% cf
    )
    
    f1[, j] <- drop(
      X1 %*% cf
    )
  }
  
  colnames(f0) <- sub(
    "_sc$",
    "",
    pollutants_sc
  )
  
  colnames(f1) <- colnames(f0)
  
  list(
    f0 = f0,
    f1 = f1,
    type = "restricted_linear_working_model"
  )
}


###############################################################################
# 8. AIPW score chunks and estimator fitting
###############################################################################

make_sim_chunk <- function(
  pairs,
  g_case_minus_ctrl,
  f0,
  f1,
  pollutants_sc
) {
  z0 <- as.matrix(
    pairs[
      ,
      paste0(
        "z0_",
        pollutants_sc
      ),
      with = FALSE
    ]
  )
  
  z1 <- -z0
  w <- pairs$pair_weight
  
  a <- (z1 - f1) *
    (
      w *
        exp(-g_case_minus_ctrl)
    )
  
  c0 <- (z0 - f0) * w
  
  list(
    id = pairs$id,
    n_sets = uniqueN(pairs$id),
    z1 = z1,
    a = a,
    c0 = c0
  )
}


safe_solve_aipw <- function(
  chunks,
  starts,
  config,
  label
) {
  tryCatch(
    solve_aipw(
      chunks = chunks,
      starts = starts,
      config = config,
      label = label
    ),
    error = function(e) {
      list(
        beta = rep(NA_real_, 6L),
        converged = FALSE,
        unresolved = TRUE,
        score = NULL,
        jacobian = NULL,
        error = conditionMessage(e)
      )
    }
  )
}


fit_four_estimators <- function(
  dt,
  n_sets,
  rho,
  kappa,
  outcome_correct,
  exposure_correct,
  sim_config,
  seed
) {
  base_config <- sim_config$base_config
  pollutants <- sim_config$pollutant_order
  
  scaled <- scale_simulation_exposures(
    copy(dt),
    pollutants
  )
  
  d <- scaled$data
  iqr <- scaled$IQR
  pollutants_sc <- paste0(
    pollutants,
    "_sc"
  )
  
  d <- assign_simulation_folds(
    d,
    sim_config$solver$n_outer_folds,
    seed + 10L
  )
  
  comparator <- tryCatch(
    fit_conventional_clogit(
      d,
      pollutants_sc,
      outcome_correct,
      kappa
    ),
    error = function(e) {
      list(
        beta_scaled =
          setNames(
            rep(NA_real_, length(pollutants)),
            pollutants_sc
          ),
        converged = FALSE,
        error = conditionMessage(e)
      )
    }
  )
  
  comparator_beta <- as.numeric(
    comparator$beta_scaled
  )
  
  if (
    length(comparator_beta) != 6L ||
    any(!is.finite(comparator_beta))
  ) {
    comparator_beta <- rep(
      0,
      6L
    )
  }
  
  K <- sim_config$solver$n_outer_folds
  
  chunks_aipw <- vector(
    "list",
    K
  )
  
  chunks_outcome_only <- vector(
    "list",
    K
  )
  
  chunks_exposure_only <- vector(
    "list",
    K
  )
  
  for (fold_id in seq_len(K)) {
    train_dt <- copy(
      d[fold != fold_id]
    )
    
    test_dt <- copy(
      d[fold == fold_id]
    )
    
    if (
      nrow(train_dt) == 0L ||
      nrow(test_dt) == 0L
    ) {
      stop(
        "Empty training or held-out fold in simulation."
      )
    }
    
    prospective <- fit_prospective_nuisance(
      train_dt = train_dt,
      test_dt = test_dt,
      pollutants_sc = pollutants_sc,
      correct = outcome_correct,
      kappa = kappa
    )
    
    test_dt[, h_oof := prospective$h_test]
    
    train_pairs <- build_sim_pairs(
      train_dt,
      pollutants_sc
    )
    
    test_pairs <- build_sim_pairs(
      test_dt,
      pollutants_sc
    )
    
    # test_pairs carries h_oof from each held-out sampled day.
    # This is safer than reconstructing control order after merge() and avoids
    # duplicate id columns created by data.table expressions such as
    # .(id, ...), by = id.
    if (
      !all(
        c(
          "h_oof_case",
          "h_oof_ctrl"
        ) %in% names(test_pairs)
      )
    ) {
      stop(
        "Held-out pair table is missing h_oof_case/h_oof_ctrl."
      )
    }
    
    g_case_minus_ctrl <-
      test_pairs$h_oof_case -
      test_pairs$h_oof_ctrl
    
    retrospective <- if (
      isTRUE(exposure_correct)
    ) {
      oracle_retrospective_means(
        test_pairs = test_pairs,
        pollutant_iqr = iqr,
        rho = rho,
        kappa = kappa,
        sim_config = sim_config
      )
    } else {
      fit_retrospective_misspecified(
        train_pairs = train_pairs,
        test_pairs = test_pairs,
        pollutants_sc = pollutants_sc
      )
    }
    
    f0 <- retrospective$f0
    f1 <- retrospective$f1
    
    chunks_aipw[[fold_id]] <-
      make_sim_chunk(
        test_pairs,
        g_case_minus_ctrl,
        f0,
        f1,
        pollutants_sc
      )
    
    zero_f <- matrix(
      0,
      nrow = nrow(test_pairs),
      ncol = length(pollutants)
    )
    
    chunks_outcome_only[[fold_id]] <-
      make_sim_chunk(
        test_pairs,
        g_case_minus_ctrl,
        zero_f,
        zero_f,
        pollutants_sc
      )
    
    chunks_exposure_only[[fold_id]] <-
      make_sim_chunk(
        test_pairs,
        rep(
          0,
          nrow(test_pairs)
        ),
        f0,
        f1,
        pollutants_sc
      )
  }
  
  starts <- list(
    comparator_beta,
    rep(0, 6L),
    0.5 * comparator_beta
  )
  
  aipw <- safe_solve_aipw(
    chunks_aipw,
    starts,
    base_config,
    "[simulation AIPW]"
  )
  
  outcome_only <- safe_solve_aipw(
    chunks_outcome_only,
    starts,
    base_config,
    "[simulation outcome-only]"
  )
  
  exposure_only <- safe_solve_aipw(
    chunks_exposure_only,
    starts,
    base_config,
    "[simulation exposure-only]"
  )
  
  convert_beta <- function(
    beta_scaled,
    converged,
    unresolved = FALSE
  ) {
    if (
      !isTRUE(converged) ||
      isTRUE(unresolved) ||
      length(beta_scaled) != 6L ||
      any(!is.finite(beta_scaled))
    ) {
      return(
        setNames(
          rep(NA_real_, 6L),
          pollutants
        )
      )
    }
    
    setNames(
      as.numeric(beta_scaled) / iqr[pollutants],
      pollutants
    )
  }
  
  comparator_original <- if (
    isTRUE(comparator$converged)
  ) {
    setNames(
      as.numeric(comparator$beta_scaled) /
        iqr[pollutants],
      pollutants
    )
  } else {
    setNames(
      rep(NA_real_, 6L),
      pollutants
    )
  }
  
  list(
    IQR = iqr,
    
    clogit = list(
      beta_original = comparator_original,
      converged =
        isTRUE(comparator$converged),
      unresolved = FALSE
    ),
    
    outcome_model_only = list(
      beta_original = convert_beta(
        outcome_only$beta,
        outcome_only$converged,
        outcome_only$unresolved
      ),
      converged =
        isTRUE(outcome_only$converged),
      unresolved =
        isTRUE(outcome_only$unresolved)
    ),
    
    exposure_model_only = list(
      beta_original = convert_beta(
        exposure_only$beta,
        exposure_only$converged,
        exposure_only$unresolved
      ),
      converged =
        isTRUE(exposure_only$converged),
      unresolved =
        isTRUE(exposure_only$unresolved)
    ),
    
    AIPW = list(
      beta_original = convert_beta(
        aipw$beta,
        aipw$converged,
        aipw$unresolved
      ),
      converged =
        isTRUE(aipw$converged),
      unresolved =
        isTRUE(aipw$unresolved)
    )
  )
}


###############################################################################
# 9. P5 truth, validation population, and burden recovery
###############################################################################

truth_cache_path <- function(
  sim_config,
  rho,
  kappa
) {
  d <- file.path(
    simulation_root(sim_config),
    "truth_cache"
  )
  
  dir.create(
    d,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  file.path(
    d,
    sprintf(
      "truth_rho%.2f_k%d.rds",
      rho,
      kappa
    )
  )
}


truth_seed <- function(
  sim_config,
  rho,
  kappa
) {
  as.integer(
    sim_config$seed +
      round(rho * 1000) * 1000L +
      kappa * 100000L +
      7000000L
  )
}


create_validation_truth <- function(
  rho,
  kappa,
  sim_config
) {
  pollutants <- sim_config$pollutant_order
  seed <- truth_seed(
    sim_config,
    rho,
    kappa
  )
  
  ref <- generate_simulated_matched_sets(
    n_sets =
      sim_config$validation$n_reference_sets,
    n_referents =
      sim_config$design$n_referents,
    rho = rho,
    kappa = kappa,
    sim_config = sim_config,
    seed = seed + 1L
  )$data
  
  P5 <- setNames(
    vapply(
      pollutants,
      function(p) {
        as.numeric(
          stats::quantile(
            ref[[p]],
            probs = 0.05,
            na.rm = TRUE,
            names = FALSE,
            type = 7
          )
        )
      },
      numeric(1)
    ),
    pollutants
  )
  
  rm(ref)
  invisible(gc())
  
  val_sets <- generate_simulated_matched_sets(
    n_sets =
      sim_config$validation$n_validation_sets,
    n_referents =
      sim_config$design$n_referents,
    rho = rho,
    kappa = kappa,
    sim_config = sim_config,
    seed = seed + 2L
  )$data
  
  validation_cases <- val_sets[
    case == 1L,
    c(
      "id",
      pollutants
    ),
    with = FALSE
  ]
  
  A <- as.matrix(
    validation_cases[
      ,
      ..pollutants
    ]
  )
  
  delta <- sweep(
    A,
    2L,
    P5[pollutants],
    "-"
  )
  
  delta[delta < 0] <- 0
  
  x_true <- sweep(
    delta,
    2L,
    sim_config$beta0[pollutants],
    "*"
  )
  
  joint_true <- mean(
    1 - exp(-rowSums(x_true))
  )
  
  shapley_true <- setNames(
    colMeans(
      shapley_exponential_matrix(
        x_true,
        mode = "attributable"
      )
    ),
    pollutants
  )
  
  list(
    rho = rho,
    kappa = kappa,
    P5 = P5,
    validation_cases =
      validation_cases,
    joint_AF = joint_true,
    shapley_AF = shapley_true,
    beta_original =
      sim_config$beta0
  )
}


get_validation_truth <- function(
  rho,
  kappa,
  sim_config,
  overwrite = FALSE
) {
  path <- truth_cache_path(
    sim_config,
    rho,
    kappa
  )
  
  if (
    file.exists(path) &&
    !overwrite
  ) {
    return(readRDS(path))
  }
  
  truth <- create_validation_truth(
    rho,
    kappa,
    sim_config
  )
  
  saveRDS(
    truth,
    path,
    compress = FALSE
  )
  
  truth
}


precompute_simulation_truth <- function(
  sim_config = make_simulation_config(),
  overwrite = FALSE
) {
  grid <- build_simulation_scenario_grid(
    sim_config
  )
  
  keys <- unique(
    grid[
      ,
      .(
        rho,
        kappa
      )
    ]
  )
  
  for (i in seq_len(nrow(keys))) {
    cat(
      sprintf(
        "%s | truth cache | rho=%.2f | kappa=%d\n",
        format(
          Sys.time(),
          "%Y-%m-%d %H:%M:%S"
        ),
        keys$rho[i],
        keys$kappa[i]
      )
    )
    
    get_validation_truth(
      rho = keys$rho[i],
      kappa = keys$kappa[i],
      sim_config = sim_config,
      overwrite = overwrite
    )
  }
  
  invisible(TRUE)
}


estimate_validation_burden <- function(
  beta_original,
  truth,
  pollutants
) {
  if (
    is.null(beta_original) ||
    any(!is.finite(beta_original[pollutants]))
  ) {
    return(
      list(
        joint_AF = NA_real_,
        shapley_AF =
          setNames(
            rep(NA_real_, length(pollutants)),
            pollutants
          )
      )
    )
  }
  
  A <- as.matrix(
    truth$validation_cases[
      ,
      ..pollutants
    ]
  )
  
  delta <- sweep(
    A,
    2L,
    truth$P5[pollutants],
    "-"
  )
  
  delta[delta < 0] <- 0
  
  x <- sweep(
    delta,
    2L,
    beta_original[pollutants],
    "*"
  )
  
  list(
    joint_AF = mean(
      1 - exp(-rowSums(x))
    ),
    shapley_AF = setNames(
      colMeans(
        shapley_exponential_matrix(
          x,
          mode = "attributable"
        )
      ),
      pollutants
    )
  )
}


###############################################################################
# 10. Replicate checkpointing
###############################################################################

scenario_directory <- function(
  sim_config,
  scenario_id
) {
  out <- file.path(
    simulation_root(sim_config),
    "replicates",
    scenario_id
  )
  
  dir.create(
    out,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  out
}


replicate_path <- function(
  sim_config,
  scenario_id,
  replicate_id
) {
  file.path(
    scenario_directory(
      sim_config,
      scenario_id
    ),
    sprintf(
      "replicate_%04d.rds",
      replicate_id
    )
  )
}


simulation_seed <- function(
  sim_config,
  scenario_index,
  replicate_id
) {
  as.integer(
    sim_config$seed +
      scenario_index * 100000L +
      replicate_id
  )
}


run_simulation_replicate <- function(
  scenario_row,
  replicate_id,
  sim_config,
  overwrite = FALSE
) {
  output_path <- replicate_path(
    sim_config,
    scenario_row$scenario_id,
    replicate_id
  )
  
  if (
    file.exists(output_path) &&
    !overwrite
  ) {
    return(invisible(output_path))
  }
  
  seed <- simulation_seed(
    sim_config,
    scenario_row$scenario_index,
    replicate_id
  )
  
  gen <- generate_simulated_matched_sets(
    n_sets = scenario_row$n_sets,
    n_referents =
      sim_config$design$n_referents,
    rho = scenario_row$rho,
    kappa = scenario_row$kappa,
    sim_config = sim_config,
    seed = seed
  )
  
  # Programming/runtime errors must be visible and stop the run.
  # Numerical non-convergence of individual estimators is already handled
  # inside fit_four_estimators()/safe_solve_aipw().
  fits <- fit_four_estimators(
    dt = gen$data,
    n_sets = scenario_row$n_sets,
    rho = scenario_row$rho,
    kappa = scenario_row$kappa,
    outcome_correct =
      scenario_row$outcome_correct,
    exposure_correct =
      scenario_row$exposure_correct,
    sim_config = sim_config,
    seed = seed + 1000L
  )
  
  truth <- get_validation_truth(
    rho = scenario_row$rho,
    kappa = scenario_row$kappa,
    sim_config = sim_config,
    overwrite = FALSE
  )
  
  pollutants <- sim_config$pollutant_order
  
  estimator_names <- c(
    "clogit",
    "outcome_model_only",
    "exposure_model_only",
    "AIPW"
  )
  
  estimates <- vector(
    "list",
    length(estimator_names)
  )
  
  names(estimates) <-
    estimator_names
  
  for (est in estimator_names) {
    beta_est <- fits[[est]]$beta_original
    
    burden <- estimate_validation_burden(
      beta_original = beta_est,
      truth = truth,
      pollutants = pollutants
    )
    
    estimates[[est]] <- list(
      beta_original = beta_est,
      joint_AF = burden$joint_AF,
      shapley_AF = burden$shapley_AF,
      converged =
        isTRUE(fits[[est]]$converged),
      unresolved =
        isTRUE(fits[[est]]$unresolved)
    )
  }
  
  result <- list(
    simulation_version = sim_config$simulation_version,
    replicate_id = replicate_id,
    scenario_id =
      scenario_row$scenario_id,
    
    settings = list(
      n_sets =
        scenario_row$n_sets,
      n_referents =
        sim_config$design$n_referents,
      rho =
        scenario_row$rho,
      kappa =
        scenario_row$kappa,
      nuisance_scenario =
        scenario_row$nuisance_scenario,
      outcome_correct =
        scenario_row$outcome_correct,
      exposure_correct =
        scenario_row$exposure_correct,
      retrospective_nuisance =
        if (isTRUE(scenario_row$exposure_correct)) {
          "analytic_oracle"
        } else {
          "restricted_linear_working_model"
        },
      primary_dr =
        scenario_row$primary_dr
    ),
    
    truth = list(
      beta_original =
        truth$beta_original,
      joint_AF =
        truth$joint_AF,
      shapley_AF =
        truth$shapley_AF,
      P5 =
        truth$P5
    ),
    
    estimates = estimates,
    
    error = NULL
  )
  
  saveRDS(
    result,
    output_path,
    compress = FALSE
  )
  
  invisible(output_path)
}


###############################################################################
# 10B. Replicate validation
###############################################################################

validate_simulation_replicate_result <- function(
  result,
  require_all_estimators = TRUE
) {
  pollutants <- c(
    "PM25",
    "PMcoarse",
    "O3",
    "NO2",
    "SO2",
    "CO"
  )
  
  estimators <- c(
    "clogit",
    "outcome_model_only",
    "exposure_model_only",
    "AIPW"
  )
  
  if (
    is.null(result$estimates) ||
    !all(estimators %in% names(result$estimates))
  ) {
    stop(
      "Replicate result is missing one or more estimator objects."
    )
  }
  
  ok <- vapply(
    estimators,
    function(est) {
      x <- result$estimates[[est]]
      
      isTRUE(x$converged) &&
        !isTRUE(x$unresolved) &&
        length(x$beta_original) == length(pollutants) &&
        all(
          is.finite(
            x$beta_original[pollutants]
          )
        ) &&
        is.finite(x$joint_AF) &&
        length(x$shapley_AF) == length(pollutants) &&
        all(
          is.finite(
            x$shapley_AF[pollutants]
          )
        )
    },
    logical(1)
  )
  
  if (
    isTRUE(require_all_estimators) &&
    !all(ok)
  ) {
    stop(
      paste0(
        "Smoke-test replicate did not return finite results for all four estimators. ",
        "Estimator status: ",
        paste(
          names(ok),
          ok,
          sep = "=",
          collapse = ", "
        )
      )
    )
  }
  
  invisible(ok)
}


###############################################################################
# 11. High-level simulation runner
###############################################################################

select_simulation_scenarios <- function(
  component = c(
    "reference",
    "correlation",
    "sample_size",
    "nonlinearity",
    "all"
  ),
  sim_config = make_simulation_config()
) {
  component <- match.arg(component)
  
  grid <- build_simulation_scenario_grid(
    sim_config
  )
  
  if (component == "reference") {
    return(
      grid[in_reference == TRUE]
    )
  }
  
  if (component == "correlation") {
    return(
      grid[in_correlation == TRUE]
    )
  }
  
  if (component == "sample_size") {
    return(
      grid[in_sample_size == TRUE]
    )
  }
  
  if (component == "nonlinearity") {
    return(
      grid[in_nonlinearity == TRUE]
    )
  }
  
  grid
}


run_simulation_analysis <- function(
  component = c(
    "reference",
    "correlation",
    "sample_size",
    "nonlinearity",
    "all"
  ),
  replicate_ids,
  sim_config = make_simulation_config(),
  overwrite = FALSE
) {
  component <- match.arg(component)
  
  grid <- select_simulation_scenarios(
    component,
    sim_config
  )
  
  for (g in seq_len(nrow(grid))) {
    row <- grid[g]
    
    for (b in replicate_ids) {
      cat(
        sprintf(
          paste0(
            "%s | %s | %s | ",
            "replicate %d\n"
          ),
          format(
            Sys.time(),
            "%Y-%m-%d %H:%M:%S"
          ),
          component,
          row$scenario_id,
          b
        )
      )
      
      run_simulation_replicate(
        scenario_row = row,
        replicate_id = b,
        sim_config = sim_config,
        overwrite = overwrite
      )
    }
  }
  
  invisible(TRUE)
}


###############################################################################
# 12. Summary helpers
###############################################################################

list_replicate_files <- function(
  sim_config,
  scenario_id,
  max_replicate_id = NULL
) {
  d <- scenario_directory(
    sim_config,
    scenario_id
  )
  
  files <- list.files(
    d,
    pattern = "^replicate_[0-9]+\\.rds$",
    full.names = TRUE
  )
  
  if (
    is.null(max_replicate_id) ||
    length(files) == 0L
  ) {
    return(files)
  }
  
  id <- suppressWarnings(
    as.integer(
      sub(
        "^replicate_([0-9]+)\\.rds$",
        "\\1",
        basename(files)
      )
    )
  )
  
  files[
    !is.na(id) &
      id >= 1L &
      id <= max_replicate_id
  ]
}


safe_mean <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0L) {
    return(NA_real_)
  }
  mean(x)
}


safe_sd <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) <= 1L) {
    return(NA_real_)
  }
  stats::sd(x)
}


summarize_one_scenario <- function(
  results,
  scenario_row,
  sim_config
) {
  pollutants <- sim_config$pollutant_order
  
  estimators <- c(
    "clogit",
    "outcome_model_only",
    "exposure_model_only",
    "AIPW"
  )
  
  coefficient_rows <- list()
  burden_rows <- list()
  shapley_rows <- list()
  convergence_rows <- list()
  
  for (est in estimators) {
    converged <- vapply(
      results,
      function(z) {
        x <- z$estimates[[est]]
        isTRUE(x$converged) &&
          !isTRUE(x$unresolved) &&
          all(
            is.finite(
              x$beta_original[pollutants]
            )
          )
      },
      logical(1)
    )
    
    convergence_rows[[
      length(convergence_rows) + 1L
    ]] <- data.table(
      scenario_id =
        scenario_row$scenario_id,
      estimator = est,
      n_total = length(results),
      n_success = sum(converged),
      convergence_rate =
        mean(converged)
    )
    
    for (p in pollutants) {
      estimate <- vapply(
        results,
        function(z) {
          z$estimates[[est]]$beta_original[[p]]
        },
        numeric(1)
      )
      
      truth <- vapply(
        results,
        function(z) {
          z$truth$beta_original[[p]]
        },
        numeric(1)
      )
      
      ok <- is.finite(estimate) &
        is.finite(truth)
      
      err <- estimate[ok] -
        truth[ok]
      
      coefficient_rows[[
        length(coefficient_rows) + 1L
      ]] <- data.table(
        scenario_id =
          scenario_row$scenario_id,
        estimator = est,
        pollutant = p,
        n_success = sum(ok),
        bias =
          if (length(err) > 0L) {
            mean(err)
          } else {
            NA_real_
          },
        absolute_bias =
          if (length(err) > 0L) {
            abs(mean(err))
          } else {
            NA_real_
          },
        RMSE =
          if (length(err) > 0L) {
            sqrt(mean(err^2))
          } else {
            NA_real_
          },
        empirical_SD =
          if (sum(ok) > 1L) {
            stats::sd(estimate[ok])
          } else {
            NA_real_
          },
        bias_MCSE =
          if (length(err) > 1L) {
            stats::sd(err) /
              sqrt(length(err))
          } else {
            NA_real_
          }
      )
    }
    
    af_est <- vapply(
      results,
      function(z) {
        z$estimates[[est]]$joint_AF
      },
      numeric(1)
    )
    
    af_true <- vapply(
      results,
      function(z) {
        z$truth$joint_AF
      },
      numeric(1)
    )
    
    ok_af <- is.finite(af_est) &
      is.finite(af_true)
    
    err_af <- af_est[ok_af] -
      af_true[ok_af]
    
    burden_rows[[
      length(burden_rows) + 1L
    ]] <- data.table(
      scenario_id =
        scenario_row$scenario_id,
      estimator = est,
      n_success = sum(ok_af),
      bias =
        if (length(err_af) > 0L) {
          mean(err_af)
        } else {
          NA_real_
        },
      absolute_bias =
        if (length(err_af) > 0L) {
          abs(mean(err_af))
        } else {
          NA_real_
        },
      RMSE =
        if (length(err_af) > 0L) {
          sqrt(mean(err_af^2))
        } else {
          NA_real_
        },
      empirical_SD =
        if (sum(ok_af) > 1L) {
          stats::sd(af_est[ok_af])
        } else {
          NA_real_
        },
      bias_MCSE =
        if (length(err_af) > 1L) {
          stats::sd(err_af) /
            sqrt(length(err_af))
        } else {
          NA_real_
        }
    )
    
    for (p in pollutants) {
      phi_est <- vapply(
        results,
        function(z) {
          z$estimates[[est]]$shapley_AF[[p]]
        },
        numeric(1)
      )
      
      phi_true <- vapply(
        results,
        function(z) {
          z$truth$shapley_AF[[p]]
        },
        numeric(1)
      )
      
      ok_phi <- is.finite(phi_est) &
        is.finite(phi_true)
      
      err_phi <- phi_est[ok_phi] -
        phi_true[ok_phi]
      
      shapley_rows[[
        length(shapley_rows) + 1L
      ]] <- data.table(
        scenario_id =
          scenario_row$scenario_id,
        estimator = est,
        pollutant = p,
        n_success = sum(ok_phi),
        bias =
          if (length(err_phi) > 0L) {
            mean(err_phi)
          } else {
            NA_real_
          },
        absolute_bias =
          if (length(err_phi) > 0L) {
            abs(mean(err_phi))
          } else {
            NA_real_
          },
        RMSE =
          if (length(err_phi) > 0L) {
            sqrt(mean(err_phi^2))
          } else {
            NA_real_
          },
        bias_MCSE =
          if (length(err_phi) > 1L) {
            stats::sd(err_phi) /
              sqrt(length(err_phi))
          } else {
            NA_real_
          }
      )
    }
  }
  
  list(
    coefficient =
      rbindlist(
        coefficient_rows,
        fill = TRUE
      ),
    burden =
      rbindlist(
        burden_rows,
        fill = TRUE
      ),
    shapley =
      rbindlist(
        shapley_rows,
        fill = TRUE
      ),
    convergence =
      rbindlist(
        convergence_rows,
        fill = TRUE
      )
  )
}


attach_scenario_metadata <- function(
  table,
  grid
) {
  if (
    is.null(table) ||
    nrow(table) == 0L
  ) {
    return(table)
  }
  
  merge(
    table,
    grid,
    by = "scenario_id",
    all.x = TRUE,
    sort = FALSE
  )
}


make_reference_dr_summary <- function(
  coefficient,
  burden,
  shapley,
  grid,
  sim_config
) {
  ref_ids <- grid[
    in_reference == TRUE &
      primary_dr == TRUE,
    scenario_id
  ]
  
  coef_ref <- coefficient[
    scenario_id %in% ref_ids
  ]
  
  coef_mab <- coef_ref[
    ,
    .(
      scenario_MAB =
        mean(
          abs(bias),
          na.rm = TRUE
        )
    ),
    by = .(
      scenario_id,
      estimator
    )
  ]
  
  coef_summary <- coef_mab[
    ,
    .(
      metric = "coefficient_MAB",
      overall_mean =
        mean(
          scenario_MAB,
          na.rm = TRUE
        ),
      worst_case =
        max(
          scenario_MAB,
          na.rm = TRUE
        )
    ),
    by = estimator
  ]
  
  burden_ref <- burden[
    scenario_id %in% ref_ids
  ]
  
  burden_summary <- burden_ref[
    ,
    .(
      metric = "joint_AF_absolute_bias",
      overall_mean =
        mean(
          abs(bias),
          na.rm = TRUE
        ),
      worst_case =
        max(
          abs(bias),
          na.rm = TRUE
        )
    ),
    by = estimator
  ]
  
  shap_ref <- shapley[
    scenario_id %in% ref_ids
  ]
  
  shap_mab <- shap_ref[
    ,
    .(
      scenario_MAB =
        mean(
          abs(bias),
          na.rm = TRUE
        )
    ),
    by = .(
      scenario_id,
      estimator
    )
  ]
  
  shap_summary <- shap_mab[
    ,
    .(
      metric = "shapley_MAB",
      overall_mean =
        mean(
          scenario_MAB,
          na.rm = TRUE
        ),
      worst_case =
        max(
          scenario_MAB,
          na.rm = TRUE
        )
    ),
    by = estimator
  ]
  
  rbindlist(
    list(
      coef_summary,
      burden_summary,
      shap_summary
    ),
    fill = TRUE
  )
}


###############################################################################
# 13. Finalize simulation analysis
###############################################################################

finalize_simulation_analysis <- function(
  sim_config = make_simulation_config(),
  max_replicate_id =
    sim_config$replication$n_replicates,
  overwrite = TRUE
) {
  root <- simulation_root(
    sim_config
  )
  
  tables_dir <- file.path(
    root,
    "tables"
  )
  
  dir.create(
    tables_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  final_path <- file.path(
    root,
    "simulation_result.rds"
  )
  
  if (
    file.exists(final_path) &&
    !overwrite
  ) {
    stop(
      "Final simulation result already exists: ",
      final_path
    )
  }
  
  grid <- build_simulation_scenario_grid(
    sim_config
  )
  
  coefficient_list <- list()
  burden_list <- list()
  shapley_list <- list()
  convergence_list <- list()
  scenario_status <- list()
  
  for (g in seq_len(nrow(grid))) {
    row <- grid[g]
    
    files <- list_replicate_files(
      sim_config,
      row$scenario_id,
      max_replicate_id =
        max_replicate_id
    )
    
    scenario_status[[
      length(scenario_status) + 1L
    ]] <- data.table(
      scenario_id =
        row$scenario_id,
      n_files =
        length(files),
      expected =
        max_replicate_id,
      complete =
        length(files) ==
        max_replicate_id
    )
    
    if (length(files) == 0L) {
      next
    }
    
    results <- lapply(
      files,
      readRDS
    )
    
    s <- summarize_one_scenario(
      results,
      row,
      sim_config
    )
    
    coefficient_list[[
      length(coefficient_list) + 1L
    ]] <- s$coefficient
    
    burden_list[[
      length(burden_list) + 1L
    ]] <- s$burden
    
    shapley_list[[
      length(shapley_list) + 1L
    ]] <- s$shapley
    
    convergence_list[[
      length(convergence_list) + 1L
    ]] <- s$convergence
  }
  
  bind_or_empty <- function(x) {
    if (length(x) == 0L) {
      return(data.table())
    }
    
    rbindlist(
      x,
      fill = TRUE
    )
  }
  
  coefficient <- attach_scenario_metadata(
    bind_or_empty(
      coefficient_list
    ),
    grid
  )
  
  burden <- attach_scenario_metadata(
    bind_or_empty(
      burden_list
    ),
    grid
  )
  
  shapley <- attach_scenario_metadata(
    bind_or_empty(
      shapley_list
    ),
    grid
  )
  
  convergence <- attach_scenario_metadata(
    bind_or_empty(
      convergence_list
    ),
    grid
  )
  
  scenario_status_dt <- merge(
    rbindlist(
      scenario_status,
      fill = TRUE
    ),
    grid,
    by = "scenario_id",
    all.x = TRUE,
    sort = FALSE
  )
  
  reference_summary <-
    make_reference_dr_summary(
      coefficient,
      burden,
      shapley,
      grid,
      sim_config
    )
  
  fwrite(
    grid,
    file.path(
      tables_dir,
      "simulation_scenario_grid.csv"
    )
  )
  
  fwrite(
    scenario_status_dt,
    file.path(
      tables_dir,
      "simulation_scenario_status.csv"
    )
  )
  
  fwrite(
    coefficient,
    file.path(
      tables_dir,
      "table_simulation_coefficient_performance.csv"
    )
  )
  
  fwrite(
    burden,
    file.path(
      tables_dir,
      "table_simulation_joint_AF_performance.csv"
    )
  )
  
  fwrite(
    shapley,
    file.path(
      tables_dir,
      "table_simulation_shapley_performance.csv"
    )
  )
  
  fwrite(
    convergence,
    file.path(
      tables_dir,
      "table_simulation_convergence.csv"
    )
  )
  
  fwrite(
    reference_summary,
    file.path(
      tables_dir,
      "table_simulation_reference_double_robustness_summary.csv"
    )
  )
  
  result <- list(
    scenario_grid = grid,
    
    paper_results = list(
      coefficient_performance =
        coefficient,
      joint_AF_performance =
        burden,
      shapley_performance =
        shapley,
      convergence =
        convergence,
      reference_double_robustness_summary =
        reference_summary,
      scenario_status =
        scenario_status_dt
    ),
    
    reproducibility = list(
      simulation_config =
        sim_config,
      max_replicate_id =
        max_replicate_id,
      session_info =
        utils::sessionInfo()
    )
  )
  
  saveRDS(
    result,
    final_path,
    compress = FALSE
  )
  
  invisible(result)
}


###############################################################################
# 14. Convenience validation
###############################################################################

validate_simulation_design <- function(
  sim_config = make_simulation_config()
) {
  grid <- build_simulation_scenario_grid(
    sim_config
  )
  
  cat(
    "Strict double-robustness simulation design\n"
  )
  
  cat(
    "Unique scenarios:",
    nrow(grid),
    "\n"
  )
  
  cat(
    "Reference scenarios:",
    sum(grid$in_reference),
    "\n"
  )
  
  cat(
    "Correlation scenarios:",
    sum(grid$in_correlation),
    "\n"
  )
  
  cat(
    "Sample-size scenarios:",
    sum(grid$in_sample_size),
    "\n"
  )
  
  cat(
    "Nonlinearity scenarios:",
    sum(grid$in_nonlinearity),
    "\n"
  )
  
  cat(
    "Referents per matched set:",
    sim_config$design$n_referents,
    "\n"
  )
  
  invisible(grid)
}


###############################################################################
# 15. Standard usage examples
###############################################################################

# Example interactive call:
# source(file.path("path", "to", "code", "08_simulation_analysis.R"))
#
# sim_config <- make_simulation_config()
#
# validate_simulation_design(sim_config)
#
# # Precompute the four DGP-specific P5/validation truths.
# precompute_simulation_truth(
#   sim_config = sim_config,
#   overwrite = FALSE
# )
#
# # Reference double-robustness analysis.
# run_simulation_analysis(
#   component = "reference",
#   replicate_ids = 1:1000,
#   sim_config = sim_config,
#   overwrite = FALSE
# )
#
# # Correlation extension: rho = 0.50, 0.70, 0.90.
# # Reference rho=0.70 checkpoints are automatically reused.
# run_simulation_analysis(
#   component = "correlation",
#   replicate_ids = 1:1000,
#   sim_config = sim_config,
#   overwrite = FALSE
# )
#
# # Sample-size extension: N = 1,000, 5,000, 10,000.
# # Reference N=5,000 checkpoints are automatically reused.
# run_simulation_analysis(
#   component = "sample_size",
#   replicate_ids = 1:1000,
#   sim_config = sim_config,
#   overwrite = FALSE
# )
#
# # Linear versus nonlinear nuisance relationships.
# # Reference kappa=1 checkpoints are automatically reused.
# run_simulation_analysis(
#   component = "nonlinearity",
#   replicate_ids = 1:1000,
#   sim_config = sim_config,
#   overwrite = FALSE
# )
#
# # Final summary restricted to replicate IDs 1:1000.
# finalize_simulation_analysis(
#   sim_config = sim_config,
#   max_replicate_id = 1000L,
#   overwrite = TRUE
# )
###############################################################################
