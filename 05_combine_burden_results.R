###############################################################################
# File: 05_combine_burden_results.R
# Project: Joint air-pollution mortality burden in China
# Purpose:
#   Combine the three mutually exclusive outcome-specific burden results
#   without refitting any statistical model.
#
# Combination rules:
#   1. Attributable numbers are summed across outcomes.
#   2. Combined attributable fractions are calculated as:
#
#        sum_d attributable deaths_d
#        ----------------------------
#        sum_d observed deaths_d
#
#      Cause-specific attributable fractions are never added directly.
#
#   3. Pollutant-specific Shapley attributable numbers are summed across
#      outcomes before calculating combined contribution shares.
#
#   4. Mortality changes relative to 2013 and their Shapley contributions are
#      signed quantities and are summed directly across the three mutually
#      exclusive outcomes.
#
# Formal output:
#   <RESULT_DIR>/combined/combined_burden_result.rds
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


combine_burden_results <- function(
  burden_paths = NULL,
  config = make_main_config(),
  overwrite = FALSE
) {
  assert_required_packages()

  if (is.null(burden_paths)) {
    burden_paths <- setNames(
      lapply(
        names(config$outcomes),
        function(code) {
          file.path(
            config$result_dir,
            code,
            "burden_result.rds"
          )
        }
      ),
      names(config$outcomes)
    )
  }

  missing <- vapply(
    burden_paths,
    function(x) !file.exists(x),
    logical(1)
  )

  if (any(missing)) {
    stop(
      "Missing outcome-specific burden result(s): ",
      paste(
        unlist(burden_paths[missing]),
        collapse = "; "
      )
    )
  }

  combined_dir <- file.path(
    config$result_dir,
    "combined"
  )
  ensure_directory(combined_dir)

  output_path <- file.path(
    combined_dir,
    "combined_burden_result.rds"
  )
  log_file <- file.path(
    combined_dir,
    "combine_burden.log"
  )

  if (file.exists(output_path) && !overwrite) {
    stop(
      "Combined burden result already exists: ",
      output_path,
      ". Set overwrite = TRUE to replace it."
    )
  }

  if (file.exists(log_file)) {
    unlink(log_file)
  }

  analysis_log(
    "START COMBINING OUTCOME-SPECIFIC BURDEN RESULTS",
    log_file
  )

  results <- lapply(
    burden_paths,
    readRDS
  )

  outcome_codes <- vapply(
    results,
    function(x) x$outcome$code,
    character(1)
  )

  if (!setequal(
    outcome_codes,
    names(config$outcomes)
  )) {
    stop(
      "The burden inputs do not correspond exactly to the three prespecified ",
      "mortality outcomes."
    )
  }

  pollutants <- config$model$pollutant_order

  ###########################################################################
  # P5 joint burden
  ###########################################################################

  annual_joint <- data.table::rbindlist(
    lapply(
      results,
      function(x) {
        y <- data.table::copy(
          x$paper_results$P5_joint_burden$annual_joint
        )
        y[, outcome_code := x$outcome$code]
        y
      }
    ),
    use.names = TRUE
  )

  combined_annual_joint <- annual_joint[
    ,
    .(
      deaths = sum(deaths),
      joint_AN = sum(joint_AN)
    ),
    by = year
  ]

  combined_annual_joint[
    ,
    joint_AF := joint_AN / deaths
  ]

  pooled_joint <- data.table::rbindlist(
    lapply(
      results,
      function(x) {
        y <- data.table::copy(
          x$paper_results$P5_joint_burden$pooled_joint
        )
        y[, outcome_code := x$outcome$code]
        y
      }
    ),
    use.names = TRUE
  )

  combined_pooled_joint <- data.table::data.table(
    period = "2013-2019",
    deaths = sum(pooled_joint$deaths),
    joint_AN = sum(pooled_joint$joint_AN)
  )

  combined_pooled_joint[
    ,
    joint_AF := joint_AN / deaths
  ]

  ###########################################################################
  # P5 Shapley decomposition
  ###########################################################################

  annual_shapley <- data.table::rbindlist(
    lapply(
      results,
      function(x) {
        y <- data.table::copy(
          x$paper_results$P5_joint_burden$annual_shapley
        )
        y[, outcome_code := x$outcome$code]
        y
      }
    ),
    use.names = TRUE
  )

  combined_annual_shapley <- annual_shapley[
    ,
    .(
      shapley_AN = sum(shapley_AN)
    ),
    by = .(year, pollutant)
  ]

  combined_annual_shapley <- merge(
    combined_annual_shapley,
    combined_annual_joint[
      ,
      .(year, joint_AN)
    ],
    by = "year",
    all.x = TRUE
  )

  combined_annual_shapley[
    ,
    share := ifelse(
      joint_AN == 0,
      NA_real_,
      100 * shapley_AN / joint_AN
    )
  ]

  pooled_shapley <- data.table::rbindlist(
    lapply(
      results,
      function(x) {
        y <- data.table::copy(
          x$paper_results$P5_joint_burden$pooled_shapley
        )
        y[, outcome_code := x$outcome$code]
        y
      }
    ),
    use.names = TRUE
  )

  combined_pooled_shapley <- pooled_shapley[
    ,
    .(
      shapley_AN = sum(shapley_AN)
    ),
    by = pollutant
  ]

  combined_pooled_shapley[
    ,
    joint_AN := combined_pooled_joint$joint_AN
  ]

  combined_pooled_shapley[
    ,
    share := ifelse(
      joint_AN == 0,
      NA_real_,
      100 * shapley_AN / joint_AN
    )
  ]

  ###########################################################################
  # Mortality changes relative to 2013
  ###########################################################################

  annual_change <- data.table::rbindlist(
    lapply(
      results,
      function(x) {
        y <- data.table::copy(
          x$paper_results$mortality_change_2013$annual_joint
        )
        y[, outcome_code := x$outcome$code]
        y
      }
    ),
    use.names = TRUE
  )

  combined_annual_change <- annual_change[
    ,
    .(
      deaths = sum(deaths),
      joint_mortality_change =
        sum(joint_mortality_change)
    ),
    by = year
  ]

  cumulative_change <- data.table::rbindlist(
    lapply(
      results,
      function(x) {
        y <- data.table::copy(
          x$paper_results$mortality_change_2013$cumulative_joint
        )
        y[, outcome_code := x$outcome$code]
        y
      }
    ),
    use.names = TRUE
  )

  combined_cumulative_change <- data.table::data.table(
    period = "2014-2019",
    deaths = sum(cumulative_change$deaths),
    joint_mortality_change =
      sum(cumulative_change$joint_mortality_change)
  )

  ###########################################################################
  # Shapley decomposition of mortality changes
  ###########################################################################

  annual_change_shapley <- data.table::rbindlist(
    lapply(
      results,
      function(x) {
        y <- data.table::copy(
          x$paper_results$mortality_change_2013$annual_shapley
        )
        y[, outcome_code := x$outcome$code]
        y
      }
    ),
    use.names = TRUE
  )

  combined_annual_change_shapley <- annual_change_shapley[
    ,
    .(
      mortality_change = sum(mortality_change)
    ),
    by = .(year, pollutant)
  ]

  combined_annual_change_shapley <- merge(
    combined_annual_change_shapley,
    combined_annual_change[
      ,
      .(year, joint_mortality_change)
    ],
    by = "year",
    all.x = TRUE
  )

  combined_annual_change_shapley[
    ,
    share := ifelse(
      joint_mortality_change == 0,
      NA_real_,
      100 * mortality_change / joint_mortality_change
    )
  ]

  cumulative_change_shapley <- data.table::rbindlist(
    lapply(
      results,
      function(x) {
        y <- data.table::copy(
          x$paper_results$mortality_change_2013$cumulative_shapley
        )
        y[, outcome_code := x$outcome$code]
        y
      }
    ),
    use.names = TRUE
  )

  combined_cumulative_change_shapley <-
    cumulative_change_shapley[
      ,
      .(
        mortality_change = sum(mortality_change)
      ),
      by = pollutant
    ]

  combined_cumulative_change_shapley[
    ,
    joint_mortality_change :=
      combined_cumulative_change$joint_mortality_change
  ]

  combined_cumulative_change_shapley[
    ,
    share := ifelse(
      joint_mortality_change == 0,
      NA_real_,
      100 * mortality_change / joint_mortality_change
    )
  ]

  result <- list(
    outcome = list(
      code = "COMBINED",
      name = paste(
        "Combined respiratory, cardiovascular,",
        "and cerebrovascular mortality"
      )
    ),

    paper_results = list(
      P5_joint_burden = list(
        annual_joint = combined_annual_joint,
        pooled_joint = combined_pooled_joint,
        annual_shapley = combined_annual_shapley,
        pooled_shapley = combined_pooled_shapley
      ),
      mortality_change_2013 = list(
        annual_joint = combined_annual_change,
        cumulative_joint = combined_cumulative_change,
        annual_shapley = combined_annual_change_shapley,
        cumulative_shapley =
          combined_cumulative_change_shapley
      )
    ),

    uncertainty = list(
      status = "pending_aligned_complete_refit_bootstrap"
    ),

    source_outcomes = outcome_codes,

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
      "COMBINED BURDEN RESULT COMPLETE | Saved: ",
      output_path
    ),
    log_file
  )

  invisible(result)
}


###############################################################################
# Standard call
###############################################################################

# config <- make_main_config()
#
# combined_result <- combine_burden_results(
#   config = config,
#   overwrite = FALSE
# )
