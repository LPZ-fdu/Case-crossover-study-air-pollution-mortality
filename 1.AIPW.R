#Codes for "Reduced mortality burden associated with the clean air policy in China: An integrated assessment based on causal machine learning"
#Authors for codes: Yuchang Zhou, Peizheng Li, Ya Gao, Yi Guo, Yixiang Zhu, Lu Zhou, Peng Yin, Haidong Kan, Maigeng Zhou, Renjie Chen
#Correspondence to Renjie Chen, Maigeng Zhou.
###########################################################################################################

##########################################################################################################
# Case cross-over analysis for AIPW model (Figure 1, Supplementary Tables 5)
###########################################################################################################

rm(list = ls()); options(stringsAsFactors = FALSE)

# ========= Reproducibility =========
SEED_MASTER <- 20251016L
set.seed(SEED_MASTER)
Sys.setenv(OMP_NUM_THREADS = "10")

suppressPackageStartupMessages({
  library(data.table)
  library(survival)
  library(splines)
  library(xgboost)
  library(jsonlite)
})
# ========= User parameters =========
DATA_PATH <- "/XXX.rds"
OUT_DIR   <- "/XXX/"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

K_fold          <- 3L
tune_try_random <- 10L
LR_CLIP         <- c(1/50, 50)
# LR_CLIP <- c(0, Inf)

# The main manuscript reports per 1-unit RR and IQR RR, so compute them directly.
DELTA_MAP <- c(PM25=1.0, PM2510=1.0, O3=1.0, NO2=1.0, SO2=1.0, CO=1.0)
VF_FLOOR_MAP <- c(PM25=0.01, PM2510=0.01, O3=0.01, NO2=0.01, SO2=0.01, CO=0.01)
VF_CAP_MAP   <- c(PM25=0.99, PM2510=0.99, O3=0.99, NO2=0.99, SO2=0.99, CO=0.99)

# If your data contain an explicit sampled-day order variable, add it here.
ORDER_COLS_CANDIDATE <- c("sample_date", "date", "ymd", "death_date", "day")

# Optional full matched-set bootstrap, aligned with Section A.5.
RUN_BOOTSTRAP <- TRUE
N_BOOT        <- 1000L
BOOT_SEED     <- 20251017L

# ========= Logging =========
log_file  <- file.path(OUT_DIR, sprintf("runlog_%s.txt", format(Sys.time(), "%Y%m%d_%H%M%S")))
sink(log_file, split = TRUE)

# ========= Pollutants =========
pollutants  <- c("NO2","PM25","O3","SO2","CO","PM2510")
pollutants2 <- c("SO2","CO","NO2","PM25","O3","PM2510")

LAG_PLAN <- list(
  NO2    = list(type = "cum", k = 2),
  PM25   = list(type = "cum", k = 2),
  O3     = list(type = "cum", k = 2),
  PM2510 = list(type = "cum", k = 2),
  SO2    = list(type = "cum", k = 2),
  CO     = list(type = "cum", k = 2)
)
stopifnot(all(pollutants2 %in% names(LAG_PLAN)))

# ========= Small utilities =========
lag_tag_from_mode <- function(mode) {
  stopifnot(is.list(mode), !is.null(mode$type), !is.null(mode$k), mode$k >= 0)
  if (mode$type == "single") sprintf("lag%d", mode$k) else sprintf("lag0%d", mode$k)
}

tic <- function() as.numeric(Sys.time())
toc <- function(t0, msg="") {
  cost <- as.numeric(Sys.time()) - t0
  message(sprintf("[%.2fs] %s", cost, msg))
  invisible(cost)
}

make_folds <- function(ids, K, seed = SEED_MASTER + 1L) {
  K <- min(max(2L, K), length(ids))
  set.seed(seed)
  fid <- sample(rep(1:K, length.out = length(ids)))
  data.table(id = ids, fold = fid)
}

predict_xgb_in_chunks <- function(bst, Xmat, rows_idx, chunk_rows = 200000L) {
  n <- length(rows_idx)
  pred <- numeric(n)
  if (n == 0L) return(pred)
  p <- ncol(Xmat)
  if (is.finite(p) && p > 0) {
    chunk_est <- floor(3e8 / max(8 * p, 1))
    chunk_rows <- max(20000L, min(chunk_rows, chunk_est))
  }
  starts <- seq(1L, n, by = chunk_rows)
  for (s in starts) {
    e <- min(s + chunk_rows - 1L, n)
    idx <- rows_idx[s:e]
    dtmp <- xgb.DMatrix(Xmat[idx, , drop = FALSE])
    pred[s:e] <- predict(bst, dtmp)
    rm(dtmp); gc(FALSE)
  }
  pred
}

xgb_random_search_reg <- function(dtrain,
                                  n_try = 50L,
                                  nfold_cv = 2L,
                                  nrounds_grid = seq(200, 500, by = 50),
                                  es_rounds = 10L,
                                  seed = SEED_MASTER + 100L) {
  set.seed(seed)
  best <- NULL; best_rmse <- Inf
  for (i in seq_len(n_try)) {
    t0 <- tic()
    pars <- list(
      max_depth        = sample(3:8, 1),
      eta              = runif(1, 0.02, 0.30),
      subsample        = runif(1, 0.70, 1.00),
      colsample_bytree = runif(1, 0.70, 1.00),
      min_child_weight = sample(1:10, 1),
      tree_method      = "hist",
      max_bin          = 256,
      nthread          = 4,
      objective        = "reg:squarederror",
      eval_metric      = "rmse",
      verbosity        = 0
    )
    nrounds_cap <- sample(nrounds_grid, 1)
    cv <- xgb.cv(
      params = pars,
      data = dtrain,
      nrounds = nrounds_cap,
      nfold = nfold_cv,
      verbose = 0,
      early_stopping_rounds = es_rounds,
      showsd = TRUE,
      stratified = FALSE,
      maximize = FALSE,
      seed = seed + i
    )
    best_it <- cv$best_iteration
    rmse <- cv$evaluation_log$test_rmse_mean[best_it]
    if (is.finite(rmse) && rmse < best_rmse) {
      best_rmse <- rmse
      best <- c(pars, list(nrounds = as.integer(best_it)))
    }
    toc(t0, sprintf("XGBoost(regression) random search [%d] done (best_it=%d, rmse=%.6f)", i, best_it, rmse))
  }
  list(best = best, rmse = best_rmse)
}

# ========= Data-order helpers =========
detect_order_cols <- function(DT, candidates = ORDER_COLS_CANDIDATE) {
  cols <- intersect(candidates, names(DT))
  if (length(cols) > 0L) return(cols)
  character(0)
}

add_matched_set_order <- function(DT, order_cols = character(0)) {
  DT <- copy(DT)
  DT[, .row_id__ := .I]
  if (length(order_cols) > 0L) {
    setorderv(DT, c("id", order_cols, ".row_id__"))
  } else {
    setorderv(DT, c("id", ".row_id__"))
  }
  DT[, ord_in_set := seq_len(.N), by = id]
  setorder(DT, .row_id__)
  DT[, .row_id__ := NULL]
  DT[]
}

# ========= Core data constructors =========
make_X_lag <- function(DT, pol, mode) {
  if (mode$type == "single") {
    col <- sprintf("%s_lag%d", pol, mode$k)
    stopifnot(col %in% names(DT))
    return(DT[[col]])
  } else {
    cols <- sprintf("%s_lag%d", pol, 0:mode$k)
    stopifnot(all(cols %in% names(DT)))
    return(rowMeans(DT[, ..cols], na.rm = TRUE))
  }
}

make_T_current <- function(DT, pol, mode) {
  others <- setdiff(pollutants, pol)
  if (pol == "PM2510") others <- setdiff(others, "PM10")
  
  if (length(others)) {
    if (mode$type == "single") {
      other_cols <- unlist(lapply(others, function(p) sprintf("%s_lag%d", p, mode$k)))
      stopifnot(all(other_cols %in% names(DT)))
      Xothers <- DT[, ..other_cols]
      setnames(Xothers, others)
    } else {
      Xothers <- as.data.table(lapply(others, function(p) {
        cols <- sprintf("%s_lag%d", p, 0:mode$k)
        stopifnot(all(cols %in% names(DT)))
        rowMeans(DT[, ..cols], na.rm = TRUE)
      }))
      setnames(Xothers, others)
    }
  } else {
    Xothers <- NULL
  }
  
  temp_lag03 <- rowMeans(DT[, sprintf("temp_lag%d", 0:3), with = FALSE], na.rm = TRUE)
  rh_lag03   <- rowMeans(DT[, sprintf("rh_lag%d",   0:3), with = FALSE], na.rm = TRUE)
  holiday    <- DT[["holiday"]]
  
  out <- cbind(
    if (!is.null(Xothers)) Xothers else NULL,
    data.table(temp_lag03 = temp_lag03, rh_lag03 = rh_lag03, holiday = holiday)
  )
  as.data.table(out)
}

# Demean over all observed sampled days within each matched set, consistent with A.3.2.1.
demean_by_set_mean <- function(DT, cols) {
  mu <- DT[, lapply(.SD, function(v) mean(v, na.rm = TRUE)), by = id, .SDcols = cols]
  setkey(mu, id)
  DT2 <- merge(copy(DT), mu, by = "id", suffixes = c("", "_setmean"), sort = FALSE)
  for (cc in cols) {
    mcol <- paste0(cc, "_setmean")
    DT2[!is.na(get(cc)), (cc) := get(cc) - get(mcol)]
    DT2[, (mcol) := NULL]
  }
  DT2[]
}

# ========= Exposure-model conditioning set =========
# Current-day predictors + deterministic ordered encoding of all non-target sampled-day information.
# Padding with NA keeps the dimension fixed across matched sets.
build_target_conditioning_matrix <- function(DT,
                                             current_df,
                                             A_dm,
                                             include_other_case = TRUE) {
  stopifnot(nrow(DT) == nrow(current_df), length(A_dm) == nrow(DT))
  stopifnot("id" %in% names(DT), "ord_in_set" %in% names(DT))
  
  DT <- copy(DT)
  cur <- as.data.table(current_df)
  cur[, A_dm := A_dm]
  if (include_other_case) cur[, case := DT$case]
  
  vars_other <- c("A_dm", setdiff(names(current_df), character(0)))
  if (include_other_case) vars_other <- c(vars_other, "case")
  vars_other <- unique(vars_other)
  
  # max_set_n <- DT[, max(.N), by = id][[1]]
  # max_other <- max_set_n - 1L
  # 
  max_set_n <- DT[, .N, by = id][, max(N)]
  max_other <- as.integer(max_set_n - 1L)
  
  # out <- as.data.table(lapply(names(current_df), function(nm) cur[[nm]]))
  # setnames(out, names(current_df), paste0("cur_", names(current_df)))
  # 
  
  cols_cur <- names(current_df)
  out <- copy(cur[, cols_cur, with = FALSE])
  setnames(out, paste0("cur_", cols_cur))
  
  # Pre-create padded other-day slots.
  for (slot in seq_len(max_other)) {
    for (vv in vars_other) {
      out[, (sprintf("oth%02d_%s", slot, vv)) := NA_real_]
    }
  }
  
  idx_by_id <- split(seq_len(nrow(DT)), DT$id)
  for (idx in idx_by_id) {
    idx_ord <- idx[order(DT$ord_in_set[idx])]
    m <- length(idx_ord)
    if (m <= 1L) next
    base_mat <- as.matrix(cur[idx_ord, ..vars_other])
    storage.mode(base_mat) <- "numeric"
    for (p in seq_len(m)) {
      ii <- idx_ord[p]
      others <- idx_ord[-p]
      others_ord <- others[order(DT$ord_in_set[others])]
      vals <- as.matrix(cur[others_ord, ..vars_other])
      storage.mode(vals) <- "numeric"
      for (slot in seq_len(nrow(vals))) {
        out[ii, (sprintf("oth%02d_%s", slot, vars_other)) := as.list(vals[slot, ])]
      }
    }
  }
  as.data.frame(out)
}

prepare_exposure_design <- function(DT, pol, mode) {
  X_raw <- make_X_lag(DT, pol, mode)
  T_cur <- make_T_current(DT, pol, mode)
  
  dm_keep <- setdiff(names(T_cur), "holiday")
  tmp0 <- cbind(DT[, .(id)], T_cur, data.table(A_target = X_raw))
  tmp1 <- demean_by_set_mean(tmp0, cols = c(dm_keep, "A_target"))
  
  T_cur_dm <- copy(T_cur)
  if (length(dm_keep) > 0L) {
    T_cur_dm[, (dm_keep) := tmp1[, .SD, .SDcols = dm_keep]]
  }
  A_dm <- tmp1$A_target
  
  C_df <- build_target_conditioning_matrix(
    DT = DT,
    current_df = T_cur_dm,
    A_dm = A_dm,
    include_other_case = TRUE
  )
  
  list(
    X_raw = X_raw,
    A_dm = A_dm,
    T_current_raw = T_cur,
    T_current_dm = T_cur_dm,
    C_df = C_df
  )
}

# ========= Outcome model =========
fit_outcome_clogit_AIPW <- function(DT, T_current_raw, A_vec) {
  other_names <- setdiff(colnames(T_current_raw), c("temp_lag03", "rh_lag03", "holiday"))
  Aname <- "A_expo"
  rhs <- c(Aname)
  if (length(other_names)) rhs <- c(rhs, other_names)
  rhs <- c(rhs, "ns(temp_lag03, df=6)", "ns(rh_lag03, df=3)", "holiday")
  fml <- as.formula(paste0("case ~ ", paste(rhs, collapse = " + "), " + strata(id)"))
  
  DF  <- cbind(DT[, .(case, id)], T_current_raw, data.table(A_expo = A_vec))
  fit <- clogit(fml, data = DF, method = "efron", x = TRUE)
  Xmat <- fit$x
  beta <- coef(fit)
  eta  <- drop(Xmat %*% beta)
  
  softmax_by_strata <- function(eta, strata_vec) {
    p <- numeric(length(eta))
    uu <- split(seq_along(eta), strata_vec)
    for (idx in uu) {
      z <- eta[idx] - max(eta[idx], na.rm = TRUE)
      ez <- exp(z); s <- sum(ez, na.rm = TRUE)
      p[idx] <- if (is.finite(s) && s > 0) ez / s else 1 / length(idx)
    }
    p[!is.finite(p)] <- mean(p[is.finite(p)], na.rm = TRUE)
    p
  }
  
  phat <- softmax_by_strata(eta, strata_vec = DF$id)
  beta_A <- as.numeric(beta["A_expo"])
  if (!is.finite(beta_A)) stop("Coefficient for A_expo not found. A_expo must enter linearly.")
  
  list(fit = fit, beta = beta, eta = eta, phat = phat, beta_A = beta_A)
}

# ========= Exposure nuisance models =========
fit_exposure_nuisance_cf <- function(DT, C_df, A_dm, tune_obj, K_fold, seed_base = SEED_MASTER + 500L,
                                     vf_floor = 0.01, vf_cap = 0.99) {
  stopifnot(nrow(DT) == nrow(C_df), length(A_dm) == nrow(DT))
  
  id2fold <- make_folds(unique(DT$id), K_fold, seed = seed_base)
  DTfold <- merge(copy(DT), id2fold, by = "id", all.x = TRUE, sort = FALSE)
  MM <- data.matrix(C_df)
  
  # Mean model
  ghat <- rep(NA_real_, nrow(DTfold))
  rmse_tr_vec <- c(); rmse_te_vec <- c()
  r2_tr_vec   <- c(); r2_te_vec   <- c()
  
  r2_score <- function(y, yhat) {
    sse <- sum((y - yhat)^2, na.rm = TRUE)
    sst <- sum((y - mean(y, na.rm = TRUE))^2, na.rm = TRUE)
    if (!is.finite(sst) || sst <= 0) return(NA_real_)
    1 - sse/sst
  }
  rmse <- function(y, yhat) sqrt(mean((y - yhat)^2, na.rm = TRUE))
  
  for (k in seq_len(K_fold)) {
    tr_idx <- which(DTfold$fold != k)
    te_idx <- which(DTfold$fold == k)
    dtr <- xgb.DMatrix(data = MM[tr_idx, , drop = FALSE], label = A_dm[tr_idx])
    bst <- xgb.train(params = tune_obj$best, data = dtr,
                     nrounds = tune_obj$best$nrounds, verbose = 0)
    pred_tr <- predict_xgb_in_chunks(bst, MM, tr_idx)
    pred_te <- predict_xgb_in_chunks(bst, MM, te_idx)
    ghat[te_idx] <- pred_te
    
    rmse_tr_vec <- c(rmse_tr_vec, rmse(A_dm[tr_idx], pred_tr))
    rmse_te_vec <- c(rmse_te_vec, rmse(A_dm[te_idx], pred_te))
    r2_tr_vec   <- c(r2_tr_vec,   r2_score(A_dm[tr_idx], pred_tr))
    r2_te_vec   <- c(r2_te_vec,   r2_score(A_dm[te_idx], pred_te))
    
    rm(dtr, bst, pred_tr, pred_te); gc(FALSE)
  }
  A_resid <- A_dm - ghat
  
  # Variance model on log residual^2
  sigma2_hat <- rep(NA_real_, nrow(DTfold))
  for (k in seq_len(K_fold)) {
    tr_idx <- which(DTfold$fold != k)
    te_idx <- which(DTfold$fold == k)
    ytr_v  <- log(pmax(A_resid[tr_idx]^2, 1e-12))
    dtr_v  <- xgb.DMatrix(MM[tr_idx, , drop = FALSE], label = ytr_v)
    bst_v  <- xgb.train(params = tune_obj$best,
                        data = dtr_v,
                        nrounds = max(50L, as.integer(round(tune_obj$best$nrounds / 2))),
                        verbose = 0)
    sigma2_hat[te_idx] <- exp(pmin(predict_xgb_in_chunks(bst_v, MM, te_idx), 20))
    rm(dtr_v, bst_v, ytr_v); gc(FALSE)
  }
  
  # Regularization + calibration exactly on residual^2 quantiles
  res2   <- A_resid^2
  floor2 <- as.numeric(quantile(res2, vf_floor, na.rm = TRUE))
  cap2   <- as.numeric(quantile(res2, vf_cap,   na.rm = TRUE))
  sigma2_hat <- pmax(pmin(sigma2_hat, cap2), floor2)
  infl <- mean(res2, na.rm = TRUE) / mean(sigma2_hat, na.rm = TRUE)
  sigma2_hat <- pmax(sigma2_hat * infl, 1e-12)
  
  list(
    ghat = ghat,
    sigma2_hat = sigma2_hat,
    A_resid = A_resid,
    diagnostics = list(
      RMSE_train = mean(rmse_tr_vec, na.rm = TRUE),
      RMSE_test  = mean(rmse_te_vec, na.rm = TRUE),
      R2_train   = mean(r2_tr_vec,   na.rm = TRUE),
      R2_test    = mean(r2_te_vec,   na.rm = TRUE),
      dRMSE_pct  = 100 * (mean(rmse_te_vec, na.rm = TRUE) - mean(rmse_tr_vec, na.rm = TRUE)) /
        max(1e-12, mean(rmse_tr_vec, na.rm = TRUE)),
      dR2_pct    = 100 * (mean(r2_te_vec, na.rm = TRUE) - mean(r2_tr_vec, na.rm = TRUE)) /
        max(1e-12, abs(mean(r2_tr_vec, na.rm = TRUE))),
      floor2 = floor2,
      cap2   = cap2,
      infl   = infl
    )
  )
}

# ========= Theory-consistent target sampled-day shift =========
compute_shifted_prob_all <- function(phat, beta_A, delta) {
  mult <- exp(beta_A * delta)
  denom <- 1 + phat * (mult - 1)
  p_shift <- (phat * mult) / pmax(denom, 1e-300)
  list(p_shift = p_shift, mult = mult, denom = denom)
}

compute_density_ratio_all <- function(A_dm, ghat, sigma2_hat, delta, lr_clip = c(1/50, 50)) {
  sdv <- sqrt(pmax(sigma2_hat, 1e-12))
  num <- dnorm(A_dm - delta, mean = ghat, sd = sdv)
  den <- dnorm(A_dm,         mean = ghat, sd = sdv)
  LR  <- num / pmax(den, 1e-300)
  pmax(pmin(LR, lr_clip[2]), lr_clip[1])
}

estimate_shift_from_nuisance <- function(ids, case_vec, mA, m_shift, LR, delta_label = "delta") {
  dtx <- data.table(id = ids, case = case_vec, mA = mA, m_shift = m_shift, LR = LR)
  dtx[, pseudo := m_shift + LR * (case - mA)]
  
  byset <- dtx[, .(
    mu_bar = mean(pseudo, na.rm = TRUE),
    y_bar  = mean(case,   na.rm = TRUE),
    n_set  = .N
  ), by = id]
  
  S <- nrow(byset)
  theta_shift <- mean(byset$mu_bar)
  theta0      <- mean(byset$y_bar)
  logRR       <- log(pmax(theta_shift, 1e-300)) - log(pmax(theta0, 1e-300))
  RR          <- exp(logRR)
  
  IF_logRR <- (byset$mu_bar - theta_shift) / pmax(theta_shift, 1e-300) -
    (byset$y_bar  - theta0)      / pmax(theta0,      1e-300)
  se_logRR <- sqrt(sum(IF_logRR^2, na.rm = TRUE)) / S
  ci_logRR <- c(logRR - 1.96 * se_logRR, logRR + 1.96 * se_logRR)
  ci_RR    <- exp(ci_logRR)
  zval     <- logRR / se_logRR
  pval     <- 2 * pnorm(-abs(zval))
  
  list(
    theta_shift = theta_shift,
    theta0      = theta0,
    logRR       = logRR,
    RR          = RR,
    se_logRR    = se_logRR,
    ci_logRR    = ci_logRR,
    ci_RR       = ci_RR,
    z           = zval,
    p           = pval,
    IF_logRR_by_set = IF_logRR,
    byset       = byset,
    pseudo      = dtx$pseudo
  )
}

# ========= One complete estimation pass for a fixed pollutant and delta =========
estimate_one_delta <- function(DT, pol, mode, tune_obj, delta,
                               lr_clip = LR_CLIP,
                               K_fold_arg = K_fold,
                               vf_floor = 0.01,
                               vf_cap = 0.99) {
  exp_design <- prepare_exposure_design(DT, pol, mode)
  out_fit    <- fit_outcome_clogit_AIPW(DT, exp_design$T_current_raw, exp_design$X_raw)
  nuis_fit   <- fit_exposure_nuisance_cf(
    DT = DT,
    C_df = exp_design$C_df,
    A_dm = exp_design$A_dm,
    tune_obj = tune_obj,
    K_fold = K_fold_arg,
    vf_floor = vf_floor,
    vf_cap = vf_cap
  )
  
  mA      <- out_fit$phat
  beta_A  <- out_fit$beta_A
  m_shift <- compute_shifted_prob_all(mA, beta_A, delta)$p_shift
  LR      <- compute_density_ratio_all(exp_design$A_dm, nuis_fit$ghat, nuis_fit$sigma2_hat, delta, lr_clip)
  
  est <- estimate_shift_from_nuisance(
    ids      = DT$id,
    case_vec = DT$case,
    mA       = mA,
    m_shift  = m_shift,
    LR       = LR,
    delta_label = as.character(delta)
  )
  
  # Residual diagnostics
  U <- DT$case - mA
  num_cols_U <- which(sapply(exp_design$T_current_raw, is.numeric))
  if (length(num_cols_U) > 0) {
    Tmat_U <- as.matrix(as.data.frame(exp_design$T_current_raw)[, num_cols_U, drop = FALSE])
    cor_vec_U <- apply(Tmat_U, 2, function(col) suppressWarnings(cor(col, U, use = "pairwise.complete.obs")))
    AC_Y <- mean(abs(cor_vec_U[is.finite(cor_vec_U)]), na.rm = TRUE)
  } else AC_Y <- NA_real_
  
  num_cols_A <- which(sapply(exp_design$C_df, is.numeric))
  if (length(num_cols_A) > 0) {
    Tmat_A <- as.matrix(exp_design$C_df[, num_cols_A, drop = FALSE])
    cor_vec_A <- apply(Tmat_A, 2, function(col) suppressWarnings(cor(col, nuis_fit$A_resid, use = "pairwise.complete.obs")))
    AC_A <- mean(abs(cor_vec_A[is.finite(cor_vec_A)]), na.rm = TRUE)
  } else AC_A <- NA_real_
  
  list(
    pol = pol,
    mode = mode,
    delta = delta,
    X_raw = exp_design$X_raw,
    A_dm  = exp_design$A_dm,
    T_current_raw = exp_design$T_current_raw,
    C_df = exp_design$C_df,
    mA = mA,
    m_shift = m_shift,
    LR = LR,
    ghat = nuis_fit$ghat,
    sigma2_hat = nuis_fit$sigma2_hat,
    beta_A = beta_A,
    est = est,
    AC_Y = AC_Y,
    AC_A = AC_A,
    exp_diag = nuis_fit$diagnostics
  )
}

# ========= Optional matched-set bootstrap =========
make_boot_sample <- function(DT, seed) {
  ids <- unique(DT$id)
  set.seed(seed)
  samp <- sample(ids, length(ids), replace = TRUE)
  pieces <- vector("list", length(samp))
  for (b in seq_along(samp)) {
    tmp <- copy(DT[id == samp[b]])
    tmp[, id := sprintf("boot%05d_%s", b, as.character(id))]
    pieces[[b]] <- tmp
  }
  rbindlist(pieces, use.names = TRUE, fill = TRUE)
}

bootstrap_one_delta <- function(DT, pol, mode, tune_obj, delta, n_boot,
                                vf_floor, vf_cap, seed = BOOT_SEED) {
  out <- numeric(n_boot)
  for (b in seq_len(n_boot)) {
    t0 <- tic()
    DTb <- make_boot_sample(DT, seed = seed + b)
    fitb <- estimate_one_delta(
      DT = DTb, pol = pol, mode = mode, tune_obj = tune_obj, delta = delta,
      vf_floor = vf_floor, vf_cap = vf_cap
    )
    out[b] <- fitb$est$logRR
    toc(t0, sprintf("bootstrap %d/%d finished | %s | %s", b, n_boot, pol, lag_tag_from_mode(mode)))
  }
  out
}

# ========= Tuning subset sampling =========
sample_tune_ids <- function(DT, n_id_target, seed = SEED_MASTER + 2L) {
  setDT(DT)
  keycols <- intersect(c("year", "city"), names(DT))
  if (length(keycols) < 2L) {
    set.seed(seed)
    return(sample(unique(DT$id), min(n_id_target, uniqueN(DT$id))))
  }
  
  tmp <- unique(DT[, c("id", keycols), with = FALSE])
  group_counts <- tmp[!is.na(year) & !is.na(city), .N, by = .(year, city)]
  total_ids <- nrow(tmp)
  n_id_target <- as.numeric(n_id_target)
  group_counts[, target_n := as.integer(round((N / total_ids) * n_id_target))]
  current_total <- sum(group_counts$target_n)
  
  if (current_total != n_id_target) {
    diff <- n_id_target - current_total
    if (diff > 0) {
      group_counts <- group_counts[order(-N)]
      for (i in seq_len(abs(diff))) group_counts[i, target_n := target_n + 1L]
    } else {
      group_counts <- group_counts[order(N)]
      for (i in seq_len(abs(diff))) {
        idx <- which(group_counts$target_n > 1L)[1]
        if (!is.na(idx)) group_counts[idx, target_n := target_n - 1L]
      }
    }
  }
  group_counts[target_n == 0 & N > 0, target_n := 1L]
  
  set.seed(seed)
  tmp2 <- tmp[group_counts, on = keycols][, .(id = id[sample(.N, min(.N, target_n))]), by = keycols]
  result_ids <- unique(tmp2$id)
  if (length(result_ids) > n_id_target) {
    result_ids <- sample(result_ids, n_id_target)
  } else if (length(result_ids) < n_id_target) {
    remaining_ids <- setdiff(tmp$id, result_ids)
    need_more <- n_id_target - length(result_ids)
    if (length(remaining_ids) > 0L) result_ids <- c(result_ids, sample(remaining_ids, min(need_more, length(remaining_ids))))
  }
  unique(result_ids)
}

# ========= Load and preprocess data =========
DT0 <- readRDS(DATA_PATH)
setDT(DT0)
# #########################
# # ===== test run: keep 10% matched sets =====
# TEST_FRAC <- 0.10
# set.seed(SEED_MASTER + 999L)
# test_ids <- sample(unique(DT0$id), size = max(2, ceiling(TEST_FRAC * uniqueN(DT0$id))))
# DT0 <- DT0[id %in% test_ids]
# 
# cat("Test run matched sets:", uniqueN(DT0$id), "\n")
# cat("Test run rows:", nrow(DT0), "\n")
# ########################################

# Create PM2.5-10 = max(PM10 - PM2.5, 0)
for (k in 0:7) {
  c10  <- sprintf("PM10_lag%d", k)
  c25  <- sprintf("PM25_lag%d", k)
  newc <- sprintf("PM2510_lag%d", k)
  stopifnot(c10 %in% names(DT0), c25 %in% names(DT0))
  DT0[, (newc) := pmax(get(c10) - get(c25), 0)]
}

# Numeric mean imputation
for (col in names(DT0)) {
  if (is.numeric(DT0[[col]])) {
    DT0[[col]][is.na(DT0[[col]])] <- mean(DT0[[col]], na.rm = TRUE)
  }
}

# Stable within-matched-set order
order_cols <- detect_order_cols(DT0)
DT0 <- add_matched_set_order(DT0, order_cols = order_cols)

# Tune subset size
n_id_total <- uniqueN(DT0$id)
tune_sample_n_id <- max(as.integer(ceiling(0.10 * n_id_total)), 2L)

# ========= Main loop =========
all_results <- list()
t_all0 <- tic()

for (pol in pollutants2) {
  t_pol0 <- tic()
  mode   <- LAG_PLAN[[pol]]
  lag_tag <- lag_tag_from_mode(mode)
  pol_dir <- file.path(OUT_DIR, pol)
  dir.create(pol_dir, showWarnings = FALSE, recursive = TRUE)
  
  DELTA_1  <- as.numeric(DELTA_MAP[[pol]])
  vf_floor <- as.numeric(VF_FLOOR_MAP[[pol]])
  vf_cap   <- as.numeric(VF_CAP_MAP[[pol]])
  
  message(sprintf("============================================================"))
  message(sprintf("Start revised target-sampled-day AIPW | pollutant=%s | lag=%s", pol, lag_tag))
  message(sprintf("============================================================"))
  
  # --- Tuning on a smaller subset using the revised conditioning set ---
  t0 <- tic()
  tune_ids <- sample_tune_ids(DT0, tune_sample_n_id, seed = SEED_MASTER + 10L)
  DT_tune  <- copy(DT0[id %in% tune_ids])
  tune_design <- prepare_exposure_design(DT_tune, pol, mode)
  dtrain_exp_tune <- xgb.DMatrix(data = data.matrix(tune_design$C_df), label = tune_design$A_dm)
  xgb_tune_exp <- xgb_random_search_reg(dtrain_exp_tune, n_try = tune_try_random, seed = SEED_MASTER + 100L)
  saveRDS(xgb_tune_exp, file.path(pol_dir, paste0("xgbEXP_tune_", lag_tag, ".rds")))
  rm(dtrain_exp_tune, tune_design, DT_tune); gc(FALSE)
  toc(t0, sprintf("Exposure-model tuning finished | pollutant=%s | lag=%s", pol, lag_tag))
  
  # --- Main estimation: per 1-unit shift ---
  fit_1 <- estimate_one_delta(
    DT = DT0, pol = pol, mode = mode, tune_obj = xgb_tune_exp, delta = DELTA_1,
    vf_floor = vf_floor, vf_cap = vf_cap
  )
  
  # --- Main estimation: per IQR shift ---
  IQR_x <- IQR(fit_1$X_raw, na.rm = TRUE)
  fit_IQR <- estimate_one_delta(
    DT = DT0, pol = pol, mode = mode, tune_obj = xgb_tune_exp, delta = IQR_x,
    vf_floor = vf_floor, vf_cap = vf_cap
  )
  
  # --- Optional bootstrap with fixed tuning, aligned with Section A.5 ---
  boot_logRR_1 <- boot_logRR_IQR <- NULL
  if (RUN_BOOTSTRAP) {
    boot_logRR_1 <- bootstrap_one_delta(DT0, pol, mode, xgb_tune_exp, DELTA_1, N_BOOT, vf_floor, vf_cap, seed = BOOT_SEED)
    boot_logRR_IQR <- bootstrap_one_delta(DT0, pol, mode, xgb_tune_exp, IQR_x, N_BOOT, vf_floor, vf_cap, seed = BOOT_SEED + 5000L)
  }
  
  # Bootstrap-normal inference if requested; otherwise use influence-function approximation.
  if (RUN_BOOTSTRAP) {
    boot_mean_1 <- mean(boot_logRR_1, na.rm = TRUE)
    boot_se_1   <- sd(boot_logRR_1, na.rm = TRUE)
    ci_logRR_1  <- c(fit_1$est$logRR - 1.96 * boot_se_1, fit_1$est$logRR + 1.96 * boot_se_1)
    p_boot_1    <- 2 * pnorm(-abs(fit_1$est$logRR / boot_se_1))
    
    boot_mean_I <- mean(boot_logRR_IQR, na.rm = TRUE)
    boot_se_I   <- sd(boot_logRR_IQR, na.rm = TRUE)
    ci_logRR_I  <- c(fit_IQR$est$logRR - 1.96 * boot_se_I, fit_IQR$est$logRR + 1.96 * boot_se_I)
    p_boot_I    <- 2 * pnorm(-abs(fit_IQR$est$logRR / boot_se_I))
    
    SE_logRR_1 <- boot_se_1;  CI_logRR_1 <- ci_logRR_1;  P_1 <- p_boot_1
    SE_logRR_I <- boot_se_I;  CI_logRR_I <- ci_logRR_I;  P_I <- p_boot_I
  } else {
    SE_logRR_1 <- fit_1$est$se_logRR;  CI_logRR_1 <- fit_1$est$ci_logRR;  P_1 <- fit_1$est$p
    SE_logRR_I <- fit_IQR$est$se_logRR; CI_logRR_I <- fit_IQR$est$ci_logRR; P_I <- fit_IQR$est$p
  }
  
  RR_1     <- exp(fit_1$est$logRR)
  RR_IQR   <- exp(fit_IQR$est$logRR)
  CI_RR_1  <- exp(CI_logRR_1)
  CI_RR_I  <- exp(CI_logRR_I)
  
  message(sprintf(
    paste0("[Result] %s | %s | RR(1-unit)=%.4f [%.4f, %.4f] | logRR(1-unit)=%.4e (SE=%.4e, p=%.3g)",
           " | IQR=%.4f | RR(IQR)=%.4f [%.4f, %.4f] | logRR(IQR)=%.4e (SE=%.4e, p=%.3g)",
           " | theta1=%.6e theta0=%.6e | AC_Y=%.3f AC_A=%.3f | dRMSE=%.1f%% dR2=%.1f%%"),
    pol, lag_tag,
    RR_1, CI_RR_1[1], CI_RR_1[2], fit_1$est$logRR, SE_logRR_1, P_1,
    IQR_x, RR_IQR, CI_RR_I[1], CI_RR_I[2], fit_IQR$est$logRR, SE_logRR_I, P_I,
    fit_1$est$theta_shift, fit_1$est$theta0,
    fit_1$AC_Y, fit_1$AC_A,
    fit_1$exp_diag$dRMSE_pct, fit_1$exp_diag$dR2_pct
  ))
  
  saveRDS(list(
    pollutant      = pol,
    lag_mode       = lag_tag,
    X_raw          = fit_1$X_raw,
    A_dm           = fit_1$A_dm,
    ghat           = fit_1$ghat,
    sigma2_hat     = fit_1$sigma2_hat,
    mA             = fit_1$mA,
    m_shift_1unit  = fit_1$m_shift,
    LR_1unit       = fit_1$LR,
    theta_shift_1  = fit_1$est$theta_shift,
    theta0         = fit_1$est$theta0,
    logRR_1unit    = fit_1$est$logRR,
    SE_logRR_1unit = SE_logRR_1,
    CI_logRR_1unit = CI_logRR_1,
    RR_1unit       = RR_1,
    CI_RR_1unit    = CI_RR_1,
    IQR_x          = IQR_x,
    m_shift_IQR    = fit_IQR$m_shift,
    LR_IQR         = fit_IQR$LR,
    theta_shift_I  = fit_IQR$est$theta_shift,
    logRR_IQR      = fit_IQR$est$logRR,
    SE_logRR_IQR   = SE_logRR_I,
    CI_logRR_IQR   = CI_logRR_I,
    RR_IQR         = RR_IQR,
    CI_RR_IQR      = CI_RR_I,
    AC_Y           = fit_1$AC_Y,
    AC_A           = fit_1$AC_A,
    exp_diag       = fit_1$exp_diag,
    boot_logRR_1   = boot_logRR_1,
    boot_logRR_IQR = boot_logRR_IQR
  ), file = file.path(pol_dir, sprintf("%s_%s_targetShift.rds", pol, lag_tag)))
  
  all_results[[length(all_results) + 1L]] <- data.table(
    pollutant       = pol,
    lag_mode        = lag_tag,
    DELTA_1unit     = DELTA_1,
    theta_shift_1   = fit_1$est$theta_shift,
    theta0          = fit_1$est$theta0,
    logRR_1unit     = fit_1$est$logRR,
    SE_logRR_1unit  = SE_logRR_1,
    logRR_1_L       = CI_logRR_1[1],
    logRR_1_U       = CI_logRR_1[2],
    RR_1unit        = RR_1,
    RR_1_L          = CI_RR_1[1],
    RR_1_U          = CI_RR_1[2],
    P_1unit         = P_1,
    IQR             = IQR_x,
    theta_shift_IQR = fit_IQR$est$theta_shift,
    logRR_IQR       = fit_IQR$est$logRR,
    SE_logRR_IQR    = SE_logRR_I,
    logRR_IQR_L     = CI_logRR_I[1],
    logRR_IQR_U     = CI_logRR_I[2],
    RR_IQR          = RR_IQR,
    RR_IQR_L        = CI_RR_I[1],
    RR_IQR_U        = CI_RR_I[2],
    P_IQR           = P_I,
    AC_Y            = fit_1$AC_Y,
    AC_A            = fit_1$AC_A,
    RMSE_train      = fit_1$exp_diag$RMSE_train,
    RMSE_test       = fit_1$exp_diag$RMSE_test,
    R2_train        = fit_1$exp_diag$R2_train,
    R2_test         = fit_1$exp_diag$R2_test,
    dRMSE_pct       = fit_1$exp_diag$dRMSE_pct,
    dR2_pct         = fit_1$exp_diag$dR2_pct,
    LR_P01_1unit    = as.numeric(quantile(fit_1$LR, 0.01, na.rm = TRUE)),
    LR_P50_1unit    = as.numeric(quantile(fit_1$LR, 0.50, na.rm = TRUE)),
    LR_P95_1unit    = as.numeric(quantile(fit_1$LR, 0.95, na.rm = TRUE)),
    LR_P99_1unit    = as.numeric(quantile(fit_1$LR, 0.99, na.rm = TRUE))
  )
  
  toc(t_pol0, sprintf("Pollutant %s finished under the revised target-sampled-day design", pol))
}

# ========= Save summary =========
resDT <- rbindlist(all_results, use.names = TRUE, fill = TRUE)
resDT[, P_BH_1unit := p.adjust(P_1unit, method = "BH")]
resDT[, P_BH_IQR   := p.adjust(P_IQR,   method = "BH")]
setorder(resDT, pollutant, lag_mode)

f_csv <- file.path(OUT_DIR, "targetShift_summary.csv")
fwrite(resDT, f_csv)
message(sprintf("Summary saved: %s", f_csv))

toc(t_all0, "All pollutants completed under the revised target-sampled-day AIPW design")

SESSION_INFO <- capture.output({ print(sessionInfo()) })
writeLines(SESSION_INFO, con = file.path(OUT_DIR, "SESSION_INFO.txt"))

run_summary <- list(
  runtime = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
  params = list(
    K_fold = K_fold,
    tune_try_random = tune_try_random,
    LR_CLIP = as.numeric(LR_CLIP),
    DELTA_MAP = as.list(DELTA_MAP),
    VF_FLOOR_MAP = as.list(VF_FLOOR_MAP),
    VF_CAP_MAP = as.list(VF_CAP_MAP),
    RUN_BOOTSTRAP = RUN_BOOTSTRAP,
    N_BOOT = N_BOOT,
    ORDER_COLS_USED = order_cols,
    shift_type = "target-sampled-day",
    demeaning = "matched-set mean over all observed sampled days",
    exposure_conditioning = "current-day predictors + ordered non-target sampled-day encoding"
  ),
  outputs = list(
    summary_csv = "targetShift_summary.csv",
    per_pollutant_rds_template = "<pollutant>_<lag>_targetShift.rds"
  )
)
jsonlite::write_json(run_summary,
                     path = file.path(OUT_DIR, "RUN_SUMMARY.json"),
                     pretty = TRUE, auto_unbox = TRUE)

sink()
