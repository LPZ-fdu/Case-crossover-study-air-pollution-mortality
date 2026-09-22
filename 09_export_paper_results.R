###############################################################################
# File: 09_export_paper_results.R
# Project: Joint air-pollution mortality burden in China
# Purpose:
#   Collect completed formal empirical outputs and export the manuscript- and
#   supplement-facing result tables required by the final analysis plan.
#
# This module reads completed RDS objects from the primary risk, burden,
# matched-set bootstrap, and sensitivity modules and reconstructs descriptive
# summaries from the prepared empirical data.
#
# Sensitivity exports retain annual and pooled joint burdens, six-pollutant
# Shapley AFs/shares, and annual/cumulative 2013 changes, together with
# bootstrap confidence intervals and statistic-specific finite replicate counts.
# Simulation results are handled by the independent simulation workflow.
#
# Formal outputs:
#   <RESULT_DIR>/paper_results/paper_results.xlsx
#   <RESULT_DIR>/paper_results/paper_results.rds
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


###############################################################################
# 1. Utilities
###############################################################################

safe_read_rds <- function(path) {
  if (!file.exists(path)) return(NULL)
  readRDS(path)
}

bind_nonempty <- function(x) {
  x <- x[!vapply(x, is.null, logical(1))]
  x <- x[vapply(x, function(z) is.data.frame(z) && nrow(z) > 0L, logical(1))]
  if (length(x) == 0L) return(data.table::data.table())
  data.table::rbindlist(x, use.names = TRUE, fill = TRUE)
}

safe_quantile <- function(x, probs) {
  x <- x[is.finite(x)]
  if (length(x) == 0L) return(rep(NA_real_, length(probs)))
  stats::quantile(x, probs = probs, na.rm = TRUE, names = FALSE, type = 7)
}

summarize_numeric_vector <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0L) {
    return(data.table::data.table(
      n = 0L, mean = NA_real_, SD = NA_real_, P1 = NA_real_, P5 = NA_real_,
      P25 = NA_real_, P50 = NA_real_, P75 = NA_real_, P99 = NA_real_, IQR = NA_real_
    ))
  }
  q <- safe_quantile(x, c(0.01, 0.05, 0.25, 0.50, 0.75, 0.99))
  data.table::data.table(
    n = length(x), mean = mean(x), SD = stats::sd(x),
    P1 = q[1L], P5 = q[2L], P25 = q[3L], P50 = q[4L],
    P75 = q[5L], P99 = q[6L], IQR = q[5L] - q[3L]
  )
}

add_outcome <- function(x, code, name) {
  if (is.null(x) || !is.data.frame(x) || nrow(x) == 0L) return(NULL)
  y <- data.table::as.data.table(data.table::copy(x))
  y[, `:=`(outcome_code = code, outcome_name = name)]
  data.table::setcolorder(
    y,
    c("outcome_code", "outcome_name", setdiff(names(y), c("outcome_code", "outcome_name")))
  )
  y
}

write_sheet_if_nonempty <- function(workbook, sheet_name, x) {
  x <- data.table::as.data.table(x)
  if (nrow(x) == 0L) return(invisible(FALSE))
  sheet_name <- substr(sheet_name, 1L, 31L)
  openxlsx::addWorksheet(workbook, sheet_name)
  openxlsx::writeData(workbook, sheet_name, as.data.frame(x), withFilter = TRUE)
  openxlsx::freezePane(workbook, sheet_name, firstRow = TRUE)
  openxlsx::setColWidths(workbook, sheet_name, cols = seq_len(ncol(x)), widths = "auto")
  invisible(TRUE)
}

outcome_name_from_code <- function(config, code) {
  if (identical(code, "COMBINED")) {
    return("Combined respiratory, cardiovascular, and cerebrovascular mortality")
  }
  config$outcomes[[code]]$name
}




first_existing_name <- function(nms, candidates) {
  hit <- candidates[candidates %in% nms]
  if (length(hit) == 0L) return(NA_character_)
  hit[1L]
}


demographic_candidate_map <- function() {
  list(
    age = c("age", "Age", "AGE", "age_years", "age_year", "NL", "nl"),
    sex = c("sex", "Sex", "SEX", "gender", "Gender", "XB", "xb"),
    ethnicity = c("nation", "Nation", "NATION", "ethnicity", "Ethnicity", "nationality", "race", "MZ", "mz"),
    education = c("education", "Education", "EDUCATION", "edu", "EDU", "education_level", "WHCD", "whcd"),
    marital_status = c("marital", "marriage", "marital_status", "MaritalStatus", "HYZK", "hyzk"),
    occupation = c("occupation", "Occupation", "job", "profession", "ZY", "zy")
  )
}


summarize_raw_demographics <- function(data_path, outcome_code, outcome_name) {
  raw <- readRDS(data_path)
  data.table::setDT(raw)

  if (!("case" %in% names(raw))) {
    return(list(
      age = data.table::data.table(),
      categorical = data.table::data.table(),
      detected = data.table::data.table(
        outcome_code = outcome_code, outcome_name = outcome_name,
        field = "case", source_column = NA_character_, status = "NOT_FOUND"
      )
    ))
  }

  case_value <- suppressWarnings(as.numeric(as.character(raw$case)))
  cases <- raw[is.finite(case_value) & case_value == 1]
  cmap <- demographic_candidate_map()

  detected <- data.table::rbindlist(
    lapply(names(cmap), function(field) {
      nm <- first_existing_name(names(cases), cmap[[field]])
      data.table::data.table(
        outcome_code = outcome_code, outcome_name = outcome_name,
        field = field, source_column = nm,
        status = ifelse(is.na(nm), "NOT_FOUND", "FOUND")
      )
    }),
    use.names = TRUE, fill = TRUE
  )

  age_summary <- data.table::data.table()
  age_col <- detected[field == "age" & status == "FOUND", source_column]
  if (length(age_col) > 0L) {
    age_x <- suppressWarnings(as.numeric(as.character(cases[[age_col[1L]]])))
    age_summary <- summarize_numeric_vector(age_x)
    age_summary[, `:=`(
      outcome_code = outcome_code, outcome_name = outcome_name,
      source_column = age_col[1L]
    )]
    data.table::setcolorder(
      age_summary,
      c("outcome_code", "outcome_name", "source_column",
        setdiff(names(age_summary), c("outcome_code", "outcome_name", "source_column")))
    )
  }

  categorical_parts <- list()
  for (field in setdiff(names(cmap), "age")) {
    current_field <- field
    nm <- detected[detected[["field"]] == current_field & status == "FOUND", source_column]
    if (length(nm) == 0L) next
    x <- as.character(cases[[nm[1L]]])
    x[is.na(x) | !nzchar(trimws(x))] <- "<MISSING>"
    tab <- data.table::data.table(level = x)[, .(n = .N), by = level]
    tab[, percent_of_cases := 100 * n / nrow(cases)]
    tab[, `:=`(
      outcome_code = outcome_code, outcome_name = outcome_name,
      field = field, source_column = nm[1L]
    )]
    data.table::setorder(tab, -n, level)
    categorical_parts[[length(categorical_parts) + 1L]] <- tab
  }

  categorical <- bind_nonempty(categorical_parts)
  rm(raw, cases)
  invisible(gc())
  list(age = age_summary, categorical = categorical, detected = detected)
}


###############################################################################
# 2. Risk results and final model diagnostics
###############################################################################

collect_risk_results <- function(config) {
  codes <- names(config$outcomes)
  aipw <- list()
  diag_sx <- list()
  diag_sy <- list()
  diag_brier <- list()
  qc <- list()

  for (code in codes) {
    risk <- safe_read_rds(file.path(config$result_dir, code, "risk_result.rds"))
    if (is.null(risk)) next
    nm <- risk$outcome$name

    boot <- safe_read_rds(file.path(
      config$result_dir, "bootstrap", "matched_set", code, "bootstrap_inference.rds"
    ))

    x <- data.table::copy(risk$paper_results$generalized_aipw)
    if (!is.null(boot) && !is.null(boot$paper_results$risk_RR_per_IQR)) {
      x <- merge(x, boot$paper_results$risk_RR_per_IQR,
                 by = "pollutant", all.x = TRUE, sort = FALSE)
      if ("CI_low" %in% names(x)) {
        data.table::setnames(x, "CI_low", "bootstrap_RR_CI_low")
        x[, bootstrap_percent_change_CI_low := (bootstrap_RR_CI_low - 1) * 100]
      }
      if ("CI_high" %in% names(x)) {
        data.table::setnames(x, "CI_high", "bootstrap_RR_CI_high")
        x[, bootstrap_percent_change_CI_high := (bootstrap_RR_CI_high - 1) * 100]
      }
    }
    aipw[[code]] <- add_outcome(x, code, nm)
    d <- risk$paper_results$diagnostics
    if (!is.null(d)) {
      diag_sx[[code]] <- data.table::data.table(
        outcome_code = code,
        outcome_name = nm,
        minimum_eigenvalue_conditional_information =
          d$conditional_information$minimum_eigenvalue,
        conditional_information_condition_number =
          d$conditional_information$condition_number,
        minimum_singular_value_AIPW_Jacobian =
          d$aipw_jacobian$minimum_singular_value,
        AIPW_Jacobian_condition_number =
          d$aipw_jacobian$condition_number,
        converged_starting_values = paste0(
          d$solver$n_converged_starting_values, "/", d$solver$n_starting_values
        ),
        solver_iterations = d$solver$iterations,
        maximum_absolute_final_score = d$solver$final_score_max_abs,
        maximum_root_disagreement = d$solver$maximum_root_disagreement
      )

      rv <- d$conditional_information$residual_variance
      met <- data.table::as.data.table(data.table::copy(d$retrospective_xgboost_metrics))
      if (!is.null(rv) && nrow(met) > 0L) {
        agg <- met[
          ,
          .(
            heldout_RMSE = mean(heldout_rmse, na.rm = TRUE),
            heldout_MAE = mean(heldout_mae, na.rm = TRUE),
            heldout_R2 = mean(heldout_r2, na.rm = TRUE),
            R2_min = min(heldout_r2, na.rm = TRUE),
            R2_max = max(heldout_r2, na.rm = TRUE),
            maximum_absolute_weighted_mean_residual =
              max(abs(heldout_weighted_mean_residual), na.rm = TRUE)
          ),
          by = pollutant
        ]
        agg[, conditional_residual_variance := as.numeric(rv[pollutant])]
        agg[, `:=`(outcome_code = code, outcome_name = nm)]
        data.table::setcolorder(
          agg,
          c(
            "outcome_code", "outcome_name", "pollutant",
            "conditional_residual_variance", "heldout_RMSE", "heldout_MAE",
            "heldout_R2", "R2_min", "R2_max",
            "maximum_absolute_weighted_mean_residual"
          )
        )
        diag_sy[[code]] <- agg
      }

      pn <- d$prospective_nuisance
      if (!is.null(pn)) {
        brier <- if (is.matrix(pn) && "weighted_brier_score" %in% colnames(pn)) {
          as.numeric(pn[, "weighted_brier_score"])
        } else if (is.data.frame(pn) && "weighted_brier_score" %in% names(pn)) {
          as.numeric(pn$weighted_brier_score)
        } else {
          numeric(0)
        }
        if (length(brier) > 0L) {
          diag_brier[[code]] <- data.table::data.table(
            outcome_code = code,
            outcome_name = nm,
            mean_weighted_Brier_score = mean(brier, na.rm = TRUE),
            minimum_fold_Brier_score = min(brier, na.rm = TRUE),
            maximum_fold_Brier_score = max(brier, na.rm = TRUE)
          )
        }
      }
    }

    if (!is.null(risk$qc$unit_summary)) {
      qc[[code]] <- add_outcome(risk$qc$unit_summary, code, nm)
    }
  }

  list(
    AIPW = bind_nonempty(aipw),
    table_Sx = bind_nonempty(diag_sx),
    table_Sy = bind_nonempty(diag_sy),
    brier = bind_nonempty(diag_brier),
    unit_QC = bind_nonempty(qc)
  )
}


###############################################################################
# 3. Primary burden results and matched-set bootstrap confidence intervals
###############################################################################

collect_burden_results <- function(config) {
  codes <- c(names(config$outcomes), "COMBINED")
  out <- list(
    annual_joint = list(), pooled_joint = list(),
    annual_shapley = list(), pooled_shapley = list(),
    annual_change = list(), cumulative_change = list(),
    annual_change_shapley = list(), cumulative_change_shapley = list()
  )

  for (code in codes) {
    nm <- outcome_name_from_code(config, code)
    point_path <- if (code == "COMBINED") {
      file.path(config$result_dir, "combined", "combined_burden_result.rds")
    } else {
      file.path(config$result_dir, code, "burden_result.rds")
    }
    boot_path <- file.path(
      config$result_dir, "bootstrap", "matched_set",
      if (code == "COMBINED") "combined" else code,
      "bootstrap_inference.rds"
    )

    obj <- safe_read_rds(point_path)
    if (is.null(obj)) next
    boot <- safe_read_rds(boot_path)
    p5 <- obj$paper_results$P5_joint_burden
    ch <- obj$paper_results$mortality_change_2013

    x <- data.table::copy(p5$annual_joint)
    if (!is.null(boot) && !is.null(boot$paper_results$P5_annual_joint)) {
      x <- merge(x, boot$paper_results$P5_annual_joint, by = "year", all.x = TRUE, sort = FALSE)
    }
    out$annual_joint[[code]] <- add_outcome(x, code, nm)

    x <- data.table::copy(p5$pooled_joint)
    if (!is.null(boot) && !is.null(boot$paper_results$P5_pooled_joint)) {
      x <- cbind(x, boot$paper_results$P5_pooled_joint)
    }
    out$pooled_joint[[code]] <- add_outcome(x, code, nm)

    x <- data.table::copy(p5$annual_shapley)
    deaths_by_year <- p5$annual_joint[, .(year, deaths)]
    x <- merge(x, deaths_by_year, by = "year", all.x = TRUE, sort = FALSE)
    x[, shapley_AF := ifelse(deaths == 0, NA_real_, shapley_AN / deaths)]
    if (!is.null(boot) && !is.null(boot$paper_results$P5_annual_shapley)) {
      x <- merge(x, boot$paper_results$P5_annual_shapley,
                 by = c("year", "pollutant"), all.x = TRUE, sort = FALSE)
    }
    if ("shapley_AN_CI_low" %in% names(x)) {
      x[, shapley_AF_CI_low := ifelse(deaths == 0, NA_real_, shapley_AN_CI_low / deaths)]
    }
    if ("shapley_AN_CI_high" %in% names(x)) {
      x[, shapley_AF_CI_high := ifelse(deaths == 0, NA_real_, shapley_AN_CI_high / deaths)]
    }
    out$annual_shapley[[code]] <- add_outcome(x, code, nm)

    x <- data.table::copy(p5$pooled_shapley)
    x[, deaths := p5$pooled_joint$deaths[1L]]
    x[, shapley_AF := ifelse(deaths == 0, NA_real_, shapley_AN / deaths)]
    if (!is.null(boot) && !is.null(boot$paper_results$P5_pooled_shapley)) {
      x <- merge(x, boot$paper_results$P5_pooled_shapley,
                 by = "pollutant", all.x = TRUE, sort = FALSE)
    }
    if ("shapley_AN_CI_low" %in% names(x)) {
      x[, shapley_AF_CI_low := ifelse(deaths == 0, NA_real_, shapley_AN_CI_low / deaths)]
    }
    if ("shapley_AN_CI_high" %in% names(x)) {
      x[, shapley_AF_CI_high := ifelse(deaths == 0, NA_real_, shapley_AN_CI_high / deaths)]
    }
    out$pooled_shapley[[code]] <- add_outcome(x, code, nm)

    x <- data.table::copy(ch$annual_joint)
    if (!is.null(boot) && !is.null(boot$paper_results$mortality_change_annual)) {
      x <- merge(x, boot$paper_results$mortality_change_annual,
                 by = "year", all.x = TRUE, sort = FALSE)
    }
    out$annual_change[[code]] <- add_outcome(x, code, nm)

    x <- data.table::copy(ch$cumulative_joint)
    if (!is.null(boot) && !is.null(boot$paper_results$mortality_change_cumulative)) {
      x <- cbind(x, boot$paper_results$mortality_change_cumulative)
    }
    out$cumulative_change[[code]] <- add_outcome(x, code, nm)

    x <- data.table::copy(ch$annual_shapley)
    if (!is.null(boot) && !is.null(boot$paper_results$mortality_change_annual_shapley)) {
      x <- merge(x, boot$paper_results$mortality_change_annual_shapley,
                 by = c("year", "pollutant"), all.x = TRUE, sort = FALSE)
    }
    out$annual_change_shapley[[code]] <- add_outcome(x, code, nm)

    x <- data.table::copy(ch$cumulative_shapley)
    if (!is.null(boot) && !is.null(boot$paper_results$mortality_change_cumulative_shapley)) {
      x <- merge(x, boot$paper_results$mortality_change_cumulative_shapley,
                 by = "pollutant", all.x = TRUE, sort = FALSE)
    }
    out$cumulative_change_shapley[[code]] <- add_outcome(x, code, nm)

  }

  lapply(out, bind_nonempty)
}




collect_bootstrap_status <- function(config) {
  codes <- c(names(config$outcomes), "COMBINED")
  rows <- list()

  for (code in codes) {
    path <- file.path(
      config$result_dir,
      "bootstrap",
      "matched_set",
      if (code == "COMBINED") "combined" else code,
      "bootstrap_inference.rds"
    )
    x <- safe_read_rds(path)
    if (is.null(x)) next

    failed_n <- if (!is.null(x$failed_replicates)) {
      length(x$failed_replicates)
    } else if (!is.null(x$valid_replicates)) {
      as.integer(x$attempted) - length(x$valid_replicates)
    } else {
      as.integer(x$attempted) - as.integer(x$successful)
    }

    rows[[code]] <- data.table::data.table(
      outcome_code = code,
      outcome_name = outcome_name_from_code(config, code),
      attempted_replicates = as.integer(x$attempted),
      successful_replicates = as.integer(x$successful),
      failed_replicates = as.integer(failed_n),
      success_fraction = as.numeric(x$success_fraction)
    )
  }

  bind_nonempty(rows)
}


###############################################################################
# 4. Sensitivity-analysis tables
###############################################################################

sensitivity_export_revision <- function() {
  "sensitivity_spline_aipw_v1_20260921"
}

read_sensitivity_result <- function(config, scenario, code) {
  x <- safe_read_rds(file.path(
    config$result_dir, "sensitivity", scenario, code, "sensitivity_result.rds"
  ))
  if (is.null(x)) return(NULL)
  # The former flexible_spline scenario fitted conventional conditional logistic
  # regression. Its output must never be exported as the revised spline AIPW.
  if (identical(scenario, "flexible_spline") &&
      !identical(x$sensitivity_revision, sensitivity_export_revision())) {
    warning("Skipping legacy flexible_spline result for ", code,
            ": rerun the revised 07 sensitivity module before exporting spline AIPW.",
            call. = FALSE)
    return(NULL)
  }
  x
}

read_sensitivity_bootstrap <- function(config, scenario, code) {
  x <- safe_read_rds(file.path(
    config$result_dir, "sensitivity", scenario, "bootstrap", "matched_set",
    if (identical(code, "COMBINED")) "combined" else code,
    "bootstrap_inference.rds"
  ))
  if (is.null(x)) return(NULL)
  if (!identical(x$sensitivity_revision, sensitivity_export_revision())) {
    warning("Skipping incompatible sensitivity bootstrap for ", scenario, "/", code,
            ": rerun/finalize the revised 06 sensitivity bootstrap.", call. = FALSE)
    return(NULL)
  }
  x
}

extract_sensitivity_burden <- function(obj) {
  if (is.null(obj)) return(NULL)
  if (!is.null(obj$paper_results$P5_joint_burden)) return(obj$paper_results$P5_joint_burden)
  if (!is.null(obj$paper_results$joint_burden)) return(obj$paper_results$joint_burden)
  NULL
}

sensitivity_table_specification <- function() {
  list(
    annual_joint = list(group = "P5_joint_burden", table = "annual_joint",
                        ci = "P5_annual_joint", keys = "year"),
    pooled_joint = list(group = "P5_joint_burden", table = "pooled_joint",
                        ci = "P5_pooled_joint", keys = character(0)),
    annual_shapley = list(group = "P5_joint_burden", table = "annual_shapley",
                          ci = "P5_annual_shapley", keys = c("year", "pollutant")),
    pooled_shapley = list(group = "P5_joint_burden", table = "pooled_shapley",
                          ci = "P5_pooled_shapley", keys = "pollutant"),
    annual_change = list(group = "mortality_change_2013", table = "annual_joint",
                         ci = "mortality_change_annual", keys = "year"),
    cumulative_change = list(group = "mortality_change_2013", table = "cumulative_joint",
                             ci = "mortality_change_cumulative", keys = character(0)),
    annual_change_shapley = list(group = "mortality_change_2013", table = "annual_shapley",
                                 ci = "mortality_change_annual_shapley",
                                 keys = c("year", "pollutant")),
    cumulative_change_shapley = list(group = "mortality_change_2013", table = "cumulative_shapley",
                                     ci = "mortality_change_cumulative_shapley", keys = "pollutant")
  )
}

# Keyed joins prevent a changed pollutant/year ordering from attaching an
# interval to the wrong estimate. Pooled joint summaries are true singletons.
merge_sensitivity_interval <- function(point, interval, keys, label) {
  x <- data.table::as.data.table(data.table::copy(point))
  if (is.null(interval) || !is.data.frame(interval) || nrow(interval) == 0L) return(x)
  y <- data.table::as.data.table(data.table::copy(interval))
  replace_ci <- intersect(names(x), names(y))
  replace_ci <- replace_ci[grepl("(^CI_(low|high)$|_CI_|_n_valid$|_n_planned$|_valid_fraction$)", replace_ci)]
  if (length(replace_ci) > 0L) x[, (replace_ci) := NULL]
  if (length(keys) == 0L) {
    if (nrow(x) != 1L || nrow(y) != 1L) stop("Expected singleton summary: ", label)
    add <- setdiff(names(y), names(x))
    for (nm in add) data.table::set(x, j = nm, value = y[[nm]])
    return(x)
  }
  if (!all(keys %in% names(x)) || !all(keys %in% names(y))) {
    stop("Missing merge key in sensitivity summary: ", label)
  }
  if (anyDuplicated(x[, ..keys]) || anyDuplicated(y[, ..keys])) {
    stop("Duplicate merge keys in sensitivity summary: ", label)
  }
  if (nrow(y[!x, on = keys]) > 0L) {
    stop("Bootstrap keys do not belong to the point results: ", label)
  }
  add <- setdiff(names(y), names(x))
  if (length(add) == 0L) return(x)
  merge(x, y[, c(keys, add), with = FALSE], by = keys, all.x = TRUE, sort = FALSE)
}

normalize_sensitivity_shapley <- function(shapley, joint, annual = TRUE, change = FALSE) {
  if (is.null(shapley) || !is.data.frame(shapley) || nrow(shapley) == 0L) return(NULL)
  x <- data.table::as.data.table(data.table::copy(shapley))
  if (is.null(joint) || !is.data.frame(joint) || nrow(joint) == 0L) {
    stop("A Shapley summary has no matching joint burden summary.")
  }
  j <- data.table::as.data.table(data.table::copy(joint))
  denominator <- if (change) "joint_mortality_change" else "joint_AN"
  value <- if (change) "mortality_change" else "shapley_AN"
  obsolete <- intersect(c(denominator, "deaths", "share", "shapley_AF"), names(x))
  if (length(obsolete) > 0L) x[, (obsolete) := NULL]
  keep <- c(if (annual) "year" else character(0), denominator,
            if ("deaths" %in% names(j)) "deaths" else character(0))
  if (annual) {
    if (anyDuplicated(j$year)) stop("Duplicate year in sensitivity joint summary.")
    x <- merge(x, j[, ..keep], by = "year", all.x = TRUE, sort = FALSE)
  } else {
    if (nrow(j) != 1L) stop("Expected one pooled/cumulative joint summary.")
    for (nm in keep) data.table::set(x, j = nm, value = rep(j[[nm]][1L], nrow(x)))
  }
  x[, share := ifelse(get(denominator) == 0, NA_real_, 100 * get(value) / get(denominator))]
  if (!change) {
    if (!"deaths" %in% names(x)) stop("Missing deaths for Shapley attributable fractions.")
    x[, shapley_AF := ifelse(deaths == 0, NA_real_, shapley_AN / deaths)]
  }
  x
}

sensitivity_point_tables <- function(obj) {
  b <- extract_sensitivity_burden(obj)
  ch <- obj$paper_results$mortality_change_2013
  list(
    annual_joint = b$annual_joint,
    pooled_joint = b$pooled_joint,
    annual_shapley = normalize_sensitivity_shapley(b$annual_shapley, b$annual_joint),
    pooled_shapley = normalize_sensitivity_shapley(b$pooled_shapley, b$pooled_joint, annual = FALSE),
    annual_change = ch$annual_joint,
    cumulative_change = ch$cumulative_joint,
    annual_change_shapley = normalize_sensitivity_shapley(ch$annual_shapley, ch$annual_joint, change = TRUE),
    cumulative_change_shapley = normalize_sensitivity_shapley(ch$cumulative_shapley,
                                                            ch$cumulative_joint,
                                                            annual = FALSE, change = TRUE)
  )
}

# Outcomes are mutually exclusive. Sum attributable numbers first, then derive
# combined AFs and shares from the combined denominator; never average shares.
combine_sensitivity_point_tables <- function(items) {
  specs <- sensitivity_table_specification()
  out <- setNames(vector("list", length(specs)), names(specs))
  for (nm in c("annual_joint", "pooled_joint", "annual_change", "cumulative_change")) {
    parts <- lapply(items, function(z) z[[nm]])
    if (any(vapply(parts, function(z) is.null(z) || nrow(z) == 0L, logical(1)))) next
    keys <- specs[[nm]]$keys
    if (length(keys) > 0L) {
      reference_keys <- as.character(parts[[1L]][[keys]])
      if (any(!vapply(parts, function(z) setequal(as.character(z[[keys]]), reference_keys), logical(1)))) {
        stop("Outcome years differ in combined sensitivity summary: ", nm)
      }
    }
    z <- data.table::rbindlist(parts, use.names = TRUE, fill = TRUE)
    is_change <- grepl("change", nm, fixed = TRUE)
    val <- if (is_change) "joint_mortality_change" else "joint_AN"
    sums <- c(val, if (all(vapply(parts, function(a) "deaths" %in% names(a), logical(1)))) "deaths")
    if (length(keys) > 0L) {
      x <- z[, lapply(.SD, sum), by = keys, .SDcols = sums]
    } else {
      x <- data.table::as.data.table(lapply(z[, ..sums], sum))
      x[, period := if (is_change) "2014-2019" else "2013-2019"]
    }
    if (!is_change) x[, joint_AF := ifelse(deaths == 0, NA_real_, joint_AN / deaths)]
    out[[nm]] <- x
  }
  shp_names <- c("annual_shapley", "pooled_shapley", "annual_change_shapley", "cumulative_change_shapley")
  joint_names <- c("annual_joint", "pooled_joint", "annual_change", "cumulative_change")
  for (i in seq_along(shp_names)) {
    nm <- shp_names[i]
    parts <- lapply(items, function(z) z[[nm]])
    if (any(vapply(parts, function(z) is.null(z) || nrow(z) == 0L, logical(1)))) next
    if (is.null(out[[joint_names[i]]])) next
    keys <- specs[[nm]]$keys
    ref <- data.table::as.data.table(parts[[1L]])[, ..keys]
    for (part in parts) {
      pk <- data.table::as.data.table(part)[, ..keys]
      if (anyDuplicated(pk) || nrow(pk) != nrow(ref) || nrow(pk[!ref, on = keys]) > 0L) {
        stop("Outcome keys differ in combined sensitivity Shapley summary: ", nm)
      }
    }
    z <- data.table::rbindlist(parts, use.names = TRUE, fill = TRUE)
    is_change <- grepl("change", nm, fixed = TRUE)
    val <- if (is_change) "mortality_change" else "shapley_AN"
    x <- z[, lapply(.SD, sum), by = keys, .SDcols = val]
    out[[nm]] <- normalize_sensitivity_shapley(x, out[[joint_names[i]]],
                                              annual = "year" %in% keys, change = is_change)
  }
  out
}

collect_sensitivity_results <- function(config, primary_burden) {
  scenarios <- c("P1", "pollutant_lag03", "meteo_lag07", "pmcoarse_invalid",
                 "xgb_tuning_20pct", "flexible_spline")
  risk_scenarios <- c("pollutant_lag03", "meteo_lag07", "pmcoarse_invalid", "xgb_tuning_20pct")
  codes <- names(config$outcomes)
  specs <- sensitivity_table_specification()
  rows <- lapply(specs, function(z) list())
  risk_rows <- list()
  count_rows <- list()
  status_rows <- list()

  # Existing primary estimates are copied unchanged into comparison tables.
  for (nm in names(specs)) {
    x <- primary_burden[[nm]]
    if (is.null(x) || !is.data.frame(x) || nrow(x) == 0L) next
    x <- data.table::as.data.table(data.table::copy(x))
    x[, scenario := "primary"]
    rows[[nm]][[1L]] <- x
  }
  for (code in codes) {
    risk <- safe_read_rds(file.path(config$result_dir, code, "risk_result.rds"))
    if (is.null(risk)) next
    x <- data.table::copy(risk$paper_results$generalized_aipw)
    keep <- intersect(c("pollutant", "label", "unit", "IQR", "beta_original", "beta_scaled",
                        "RR_per_IQR", "percent_change_per_IQR"), names(x))
    x <- x[, ..keep]
    x <- add_outcome(x, code, risk$outcome$name)
    x[, scenario := "primary"]
    risk_rows[[length(risk_rows) + 1L]] <- x
  }

  append_tables <- function(tables, boot, scenario, code) {
    for (nm in names(specs)) {
      x <- tables[[nm]]
      if (is.null(x) || !is.data.frame(x) || nrow(x) == 0L) next
      spec <- specs[[nm]]
      interval <- if (is.null(boot)) NULL else boot$paper_results[[spec$ci]]
      x <- merge_sensitivity_interval(x, interval, spec$keys, paste(scenario, code, nm, sep = "/"))
      x <- add_outcome(x, code, outcome_name_from_code(config, code))
      x[, scenario := scenario]
      rows[[nm]][[length(rows[[nm]]) + 1L]] <<- x
    }
    if (!is.null(boot)) {
      counts <- boot$statistic_counts
      if (is.null(counts)) counts <- boot$paper_results$statistic_counts
      if (!is.null(counts) && is.data.frame(counts) && nrow(counts) > 0L) {
        counts <- add_outcome(counts, code, outcome_name_from_code(config, code))
        counts[, scenario := scenario]
        count_rows[[length(count_rows) + 1L]] <<- counts
      }
      status_rows[[length(status_rows) + 1L]] <<- data.table::data.table(
        scenario = scenario, outcome_code = code,
        outcome_name = outcome_name_from_code(config, code),
        attempted_replicates = as.integer(if (is.null(boot$attempted)) NA_integer_ else boot$attempted),
        successful_replicates = as.integer(if (is.null(boot$successful)) NA_integer_ else boot$successful),
        success_fraction = as.numeric(if (is.null(boot$success_fraction)) NA_real_ else boot$success_fraction),
        sensitivity_revision = boot$sensitivity_revision,
        status = "BOOTSTRAP_AVAILABLE"
      )
    } else {
      status_rows[[length(status_rows) + 1L]] <<- data.table::data.table(
        scenario = scenario, outcome_code = code,
        outcome_name = outcome_name_from_code(config, code),
        status = "POINT_ONLY_BOOTSTRAP_NOT_AVAILABLE"
      )
    }
  }

  for (scenario in scenarios) {
    items <- list()
    for (code in codes) {
      obj <- read_sensitivity_result(config, scenario, code)
      if (is.null(obj)) next
      tables <- sensitivity_point_tables(obj)
      items[[code]] <- tables
      boot <- read_sensitivity_bootstrap(config, scenario, code)
      append_tables(tables, boot, scenario, code)
      if (scenario %in% risk_scenarios && !is.null(obj$paper_results$risk)) {
        x <- data.table::as.data.table(data.table::copy(obj$paper_results$risk))
        keep <- intersect(c("pollutant", "label", "unit", "IQR", "beta_original", "beta_scaled",
                            "RR_per_IQR", "percent_change_per_IQR"), names(x))
        x <- x[, ..keep]
        if (!is.null(boot$paper_results$risk_RR_per_IQR)) {
          x <- merge_sensitivity_interval(x, boot$paper_results$risk_RR_per_IQR,
                                          "pollutant", paste(scenario, code, "risk", sep = "/"))
          if ("CI_low" %in% names(x)) x[, percent_change_CI_low := 100 * (CI_low - 1)]
          if ("CI_high" %in% names(x)) x[, percent_change_CI_high := 100 * (CI_high - 1)]
        }
        x <- add_outcome(x, code, outcome_name_from_code(config, code))
        x[, scenario := scenario]
        risk_rows[[length(risk_rows) + 1L]] <- x
      }
    }
    if (length(items) == length(codes)) {
      combined <- combine_sensitivity_point_tables(items)
      boot <- read_sensitivity_bootstrap(config, scenario, "COMBINED")
      append_tables(combined, boot, scenario, "COMBINED")
    }
  }

  tables <- lapply(rows, bind_nonempty)
  # Retain the former result names for downstream readers, including the mixed
  # JOINT/POLLUTANT cumulative-change table, while retaining all CI/count columns.
  change_rows <- list()
  cj <- data.table::copy(tables$cumulative_change)
  if (nrow(cj) > 0L) {
    cj[, `:=`(component = "JOINT", pollutant = NA_character_,
              cumulative_mortality_change = joint_mortality_change)]
    change_rows[[1L]] <- cj
  }
  cs <- data.table::copy(tables$cumulative_change_shapley)
  if (nrow(cs) > 0L) {
    cs[, `:=`(component = "POLLUTANT", cumulative_mortality_change = mortality_change)]
    change_rows[[length(change_rows) + 1L]] <- cs
  }
  c(list(risk = bind_nonempty(risk_rows),
         pooled_joint_burden = tables$pooled_joint,
         pooled_shapley_shares = tables$pooled_shapley,
         cumulative_2013_change = bind_nonempty(change_rows),
         statistic_counts = bind_nonempty(count_rows),
         bootstrap_status = bind_nonempty(status_rows)), tables)
}


###############################################################################
# 5. Descriptive results required for the manuscript and supplement
###############################################################################

collect_descriptive_results <- function(config, correlation_sample_per_outcome = 1000000L) {
  codes <- names(config$outcomes)
  pollutants <- config$model$pollutant_order
  env_vars <- c(pollutants, "temp_mean", "rh_mean")
  units <- c(
    setNames(config$pollutants$unit, config$pollutants$pollutant),
    temp_mean = "degC", rh_mean = "%"
  )

  env_summary <- list()
  annual_env <- list()
  death_counts <- list()
  corr_samples <- list()
  demographic_age <- list()
  demographic_categorical <- list()
  demographic_detected <- list()

  for (i in seq_along(codes)) {
    code <- codes[i]
    ocfg <- config$outcomes[[code]]
    prepared <- prepare_outcome_data(
      data_path = ocfg$data_path, outcome_code = code, config = config
    )
    dt <- prepared$data
    cases <- dt[case == 1L]

    env_summary[[code]] <- data.table::rbindlist(lapply(env_vars, function(v) {
      z <- summarize_numeric_vector(cases[[v]])
      z[, `:=`(
        outcome_code = code, outcome_name = ocfg$name,
        variable = v, unit = units[[v]], basis = "observed_case_days"
      )]
      z
    }), use.names = TRUE, fill = TRUE)

    annual_env[[code]] <- data.table::rbindlist(lapply(pollutants, function(v) {
      cases[is.finite(get(v)), .(n_case_days = .N, mean = mean(get(v))), by = year][
        , `:=`(
          outcome_code = code, outcome_name = ocfg$name,
          pollutant = v, unit = units[[v]], basis = "observed_case_days"
        )
      ]
    }), use.names = TRUE, fill = TRUE)

    death_counts[[code]] <- cases[, .(deaths = .N), by = year][
      , `:=`(outcome_code = code, outcome_name = ocfg$name)
    ]

    n_take <- min(nrow(cases), as.integer(correlation_sample_per_outcome))
    set.seed(config$seeds$master + 9000L + i)
    idx <- if (n_take < nrow(cases)) sample.int(nrow(cases), n_take) else seq_len(nrow(cases))
    corr_samples[[code]] <- data.table::copy(cases[idx, ..env_vars])

    rm(dt, cases, prepared)
    invisible(gc())

    dem <- tryCatch(
      summarize_raw_demographics(
        data_path = ocfg$data_path,
        outcome_code = code,
        outcome_name = ocfg$name
      ),
      error = function(e) {
        list(
          age = data.table::data.table(),
          categorical = data.table::data.table(),
          detected = data.table::data.table(
            outcome_code = code, outcome_name = ocfg$name,
            field = "demographic_summary", source_column = NA_character_,
            status = paste0("ERROR: ", conditionMessage(e))
          )
        )
      }
    )
    demographic_age[[code]] <- dem$age
    demographic_categorical[[code]] <- dem$categorical
    demographic_detected[[code]] <- dem$detected
    rm(dem)
    invisible(gc())
  }

  annual_dt <- bind_nonempty(annual_env)
  combined_annual <- annual_dt[
    , .(n_case_days = sum(n_case_days), mean = sum(mean * n_case_days) / sum(n_case_days)),
    by = .(year, pollutant, unit, basis)
  ]
  combined_annual[, `:=`(
    outcome_code = "COMBINED",
    outcome_name = outcome_name_from_code(config, "COMBINED")
  )]
  annual_dt <- data.table::rbindlist(list(annual_dt, combined_annual), fill = TRUE)

  deaths_dt <- bind_nonempty(death_counts)
  combined_deaths <- deaths_dt[, .(deaths = sum(deaths)), by = year]
  combined_deaths[, `:=`(
    outcome_code = "COMBINED",
    outcome_name = outcome_name_from_code(config, "COMBINED")
  )]
  deaths_dt <- data.table::rbindlist(list(deaths_dt, combined_deaths), fill = TRUE)

  corr_dt <- data.table::rbindlist(corr_samples, use.names = TRUE, fill = TRUE)
  corr_mat <- stats::cor(
    as.matrix(corr_dt[, ..env_vars]), method = "spearman", use = "pairwise.complete.obs"
  )
  corr_table <- data.table::as.data.table(corr_mat, keep.rownames = "variable")
  corr_meta <- data.table::data.table(
    basis = "deterministic_case_day_sample",
    rows_used = nrow(corr_dt),
    maximum_rows_per_outcome = as.integer(correlation_sample_per_outcome)
  )

  list(
    environmental_summary = bind_nonempty(env_summary),
    annual_pollutant_concentrations = annual_dt,
    annual_death_counts = deaths_dt,
    demographic_age_summary = bind_nonempty(demographic_age),
    demographic_categorical_frequencies = bind_nonempty(demographic_categorical),
    demographic_variable_detection = bind_nonempty(demographic_detected),
    spearman_correlation = corr_table,
    spearman_correlation_metadata = corr_meta
  )
}


###############################################################################
# 6. Formal titles and notes for the two model-diagnostic supplement tables
###############################################################################

diagnostic_table_notes <- function() {
  data.table::data.table(
    table_id = c("Table Sx", "Table Sy"),
    title = c(
      "Identification and numerical stability diagnostics of the generalized AIPW estimator.",
      "Out-of-fold nuisance-model performance in the generalized AIPW analyses."
    ),
    note = c(
      paste(
        "The conditional-information matrix was constructed from out-of-fold residualized within-risk-set pollutant contrasts after the same outcome-specific interquartile-range scaling used for estimation. The minimum eigenvalue characterizes the weakest residualized exposure direction, whereas the condition number summarizes relative ill-conditioning of the six-dimensional conditional-information matrix. The AIPW Jacobian was evaluated at the estimated coefficient vector; its minimum singular value and condition number characterize local identification and numerical conditioning of the estimating equation. The generalized AIPW equation was solved from three prespecified starting values: the six-pollutant conditional-logistic estimate, the zero vector, and one-half of the conditional-logistic estimate. Converged solutions were considered numerically equivalent when their maximum coefficient difference was below the prespecified root-agreement tolerance of 1 x 10^-5."
      ),
      paste(
        "Conditional residual variance quantifies the remaining pollutant-specific within-risk-set exposure variation after out-of-fold residualization by the retrospective nuisance model. Retrospective nuisance-model performance was evaluated in held-out outer folds using RMSE, MAE, R2, and weighted mean prediction residuals. RMSE, MAE, and R2 are averages across the three outer folds; the R2 range is represented by the fold-specific minimum and maximum. The weighted Brier score summarizes held-out performance of the prospective nuisance model and is reported separately by mortality outcome."
      )
    )
  )
}


###############################################################################
# 7. Export
###############################################################################

export_paper_results <- function(
  config = make_main_config(),
  overwrite = FALSE,
  correlation_sample_per_outcome = 1000000L
) {
  if (!requireNamespace("openxlsx", quietly = TRUE)) {
    stop("Package 'openxlsx' is required for the paper-results workbook.")
  }

  out_dir <- file.path(config$result_dir, "paper_results")
  ensure_directory(out_dir)
  output_path <- file.path(out_dir, "paper_results.xlsx")
  rds_path <- file.path(out_dir, "paper_results.rds")

  if (file.exists(output_path) && !overwrite) {
    stop("Paper-results workbook already exists: ", output_path,
         ". Set overwrite = TRUE to replace it.")
  }

  risk <- collect_risk_results(config)
  burden <- collect_burden_results(config)
  bootstrap_status <- collect_bootstrap_status(config)
  sensitivity <- collect_sensitivity_results(config, burden)
  descriptive <- collect_descriptive_results(config, correlation_sample_per_outcome)
  shared <- safe_read_rds(file.path(config$result_dir, "shared", "shared_reference.rds"))

  wb <- openxlsx::createWorkbook(
    creator = "Joint air-pollution mortality burden analysis"
  )

  write_sheet_if_nonempty(wb, "Risk_AIPW", risk$AIPW)
  write_sheet_if_nonempty(wb, "Table_Sx_Diagnostics", risk$table_Sx)
  write_sheet_if_nonempty(wb, "Table_Sy_Nuisance", risk$table_Sy)
  write_sheet_if_nonempty(wb, "Table_Sy_Brier", risk$brier)
  write_sheet_if_nonempty(wb, "Diagnostic_Table_Notes", diagnostic_table_notes())
  write_sheet_if_nonempty(wb, "Unit_QC", risk$unit_QC)
  write_sheet_if_nonempty(wb, "Bootstrap_Status", bootstrap_status)

  if (!is.null(shared)) {
    write_sheet_if_nonempty(wb, "Exposure_Reference", shared$reference$table)
    write_sheet_if_nonempty(wb, "CityYear_Exposure", shared$city_year$exposure)
    write_sheet_if_nonempty(wb, "CityYear_2013_Contrast", shared$city_year$contrast_2013)
  }

  write_sheet_if_nonempty(wb, "Burden_Annual", burden$annual_joint)
  write_sheet_if_nonempty(wb, "Burden_Pooled", burden$pooled_joint)
  write_sheet_if_nonempty(wb, "Shapley_Burden_Annual", burden$annual_shapley)
  write_sheet_if_nonempty(wb, "Shapley_Burden_Pooled", burden$pooled_shapley)
  write_sheet_if_nonempty(wb, "MortalityChange_Annual", burden$annual_change)
  write_sheet_if_nonempty(wb, "MortalityChange_Cumulative", burden$cumulative_change)
  write_sheet_if_nonempty(wb, "Shapley_Change_Annual", burden$annual_change_shapley)
  write_sheet_if_nonempty(wb, "Shapley_Change_Cumulative", burden$cumulative_change_shapley)


  write_sheet_if_nonempty(wb, "SA_Risk", sensitivity$risk)
  write_sheet_if_nonempty(wb, "SA_Joint_Burden", sensitivity$pooled_joint_burden)
  write_sheet_if_nonempty(wb, "SA_Shapley_Shares", sensitivity$pooled_shapley_shares)
  write_sheet_if_nonempty(wb, "SA_2013_Change", sensitivity$cumulative_2013_change)
  write_sheet_if_nonempty(wb, "SA_Annual_Joint", sensitivity$annual_joint)
  write_sheet_if_nonempty(wb, "SA_Annual_Shapley", sensitivity$annual_shapley)
  write_sheet_if_nonempty(wb, "SA_Annual_Change", sensitivity$annual_change)
  write_sheet_if_nonempty(wb, "SA_Annual_Change_Shapley", sensitivity$annual_change_shapley)
  write_sheet_if_nonempty(wb, "SA_Cumulative_Change", sensitivity$cumulative_change)
  write_sheet_if_nonempty(wb, "SA_Cumulative_Change_Shapley", sensitivity$cumulative_change_shapley)
  write_sheet_if_nonempty(wb, "SA_Bootstrap_Counts", sensitivity$statistic_counts)
  write_sheet_if_nonempty(wb, "SA_Bootstrap_Status", sensitivity$bootstrap_status)

  write_sheet_if_nonempty(wb, "Descriptive_Environment", descriptive$environmental_summary)
  write_sheet_if_nonempty(wb, "Annual_Concentrations", descriptive$annual_pollutant_concentrations)
  write_sheet_if_nonempty(wb, "Annual_Deaths", descriptive$annual_death_counts)
  write_sheet_if_nonempty(wb, "Demographic_Age", descriptive$demographic_age_summary)
  write_sheet_if_nonempty(wb, "Demographic_Categorical", descriptive$demographic_categorical_frequencies)
  write_sheet_if_nonempty(wb, "Demographic_Variable_Map", descriptive$demographic_variable_detection)
  write_sheet_if_nonempty(wb, "Spearman_Correlation", descriptive$spearman_correlation)
  write_sheet_if_nonempty(wb, "Correlation_Metadata", descriptive$spearman_correlation_metadata)

  openxlsx::saveWorkbook(wb, output_path, overwrite = TRUE)

  paper_object <- list(
    risk = risk,
    burden = burden,
    bootstrap_status = bootstrap_status,
    sensitivity = sensitivity,
    descriptive = descriptive,
    shared_reference = shared,
    diagnostic_table_notes = diagnostic_table_notes(),
    reproducibility = list(
      exported_at = Sys.time(),
      config = config,
      session_info = utils::sessionInfo()
    )
  )

  atomic_save_rds(paper_object, rds_path, compress = FALSE)

  cat("Paper-results workbook saved to:\n", output_path, "\n")
  invisible(paper_object)
}


###############################################################################
# Standard call
###############################################################################
# config <- make_main_config()
# export_paper_results(config = config, overwrite = TRUE)
