###############################################################################
# File: 03_shared_reference.R
# Project: Joint air-pollution mortality burden in China
# Purpose:
#   Construct the cross-outcome exposure reference object used by the burden
#   analyses.
#
# Methodological role:
#   The three mortality outcomes are fitted separately, but the primary P5/P1
#   reference concentrations and the city-year exposure shifts relative to
#   2013 are defined from the pooled matched-risk-set sampled-day distribution.
#   This file therefore provides the common exposure reference required to keep
#   the three outcome-specific burden analyses on the same counterfactual scale.
#
# Primary definitions:
#   1. P5 and P1:
#      - pooled across the three mutually exclusive mortality outcomes;
#      - all eligible sampled case and referent days are included;
#      - each original matched set contributes equal total weight;
#      - sampled days within each matched set receive equal weight.
#
#   2. City-year exposure summary:
#      - all eligible sampled case and referent days are included;
#      - each matched set contributes equal total weight;
#      - the matched-set-specific sampled-day mean is averaged across all
#        matched sets in the pooled city-year sample.
#
# Formal output:
#   <RESULT_DIR>/shared/shared_reference.rds
#
# Memory management:
#   Outcome datasets are processed sequentially. Temporary pollutant-specific
#   files are used only to obtain exact pooled weighted quantiles and are
#   deleted after successful completion.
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


build_shared_reference <- function(
  config = make_main_config(),
  overwrite = FALSE
) {
  assert_required_packages()

  shared_dir <- file.path(config$result_dir, "shared")
  ensure_directory(shared_dir)

  output_path <- file.path(shared_dir, "shared_reference.rds")
  log_file <- file.path(shared_dir, "shared_reference.log")

  if (file.exists(output_path) && !overwrite) {
    stop(
      "Shared reference already exists: ", output_path,
      ". Set overwrite = TRUE to replace it."
    )
  }

  if (file.exists(log_file)) {
    unlink(log_file)
  }

  analysis_log("START SHARED REFERENCE CONSTRUCTION", log_file)

  pollutants <- config$model$pollutant_order
  outcome_codes <- names(config$outcomes)

  # Temporary files are stored under the result directory so that they remain
  # on the same filesystem as the formal analysis outputs. They are removed
  # automatically at the end of a successful run.
  temp_dir <- file.path(shared_dir, paste0(".tmp_shared_", Sys.getpid()))
  ensure_directory(temp_dir)

  cleanup_temp <- function() {
    if (dir.exists(temp_dir)) {
      unlink(temp_dir, recursive = TRUE, force = TRUE)
    }
  }
  on.exit(cleanup_temp(), add = TRUE)

  city_year_parts <- vector("list", length(outcome_codes))
  names(city_year_parts) <- outcome_codes

  total_matched_sets <- 0

  for (d in seq_along(outcome_codes)) {
    outcome_code <- outcome_codes[d]
    outcome_cfg <- get_outcome_config(config, outcome_code)

    analysis_log(
      paste0(
        "[", outcome_code,
        "] Preparing data for pooled exposure-reference construction."
      ),
      log_file
    )

    prepared <- prepare_outcome_data(
      data_path = outcome_cfg$data_path,
      outcome_code = outcome_code,
      config = config,
      log_file = log_file
    )

    dt <- prepared$data
    total_matched_sets <- total_matched_sets +
      data.table::uniqueN(dt$id)

    # Save one compact value-weight pair per pollutant. This avoids retaining
    # all three outcome datasets in memory while preserving the exact pooled
    # weighted empirical distribution required for P1/P5.
    for (p in pollutants) {
      tmp <- data.table::data.table(
        value = dt[[p]],
        weight = dt$sampled_day_weight
      )

      atomic_save_rds(
        tmp,
        file.path(
          temp_dir,
          paste0(outcome_code, "__", p, ".rds")
        ),
        compress = FALSE
      )

      rm(tmp)
      invisible(gc())
    }

    # Each matched set is summarized once before pooling across outcomes.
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

    city_year_parts[[d]] <- set_mean[
      ,
      c(
        list(
          n_sets = .N
        ),
        lapply(.SD, sum)
      ),
      by = .(city, year),
      .SDcols = pollutants
    ]

    for (p in pollutants) {
      data.table::setnames(
        city_year_parts[[d]],
        p,
        paste0(p, "_sum")
      )
    }

    rm(dt, prepared, set_mean)
    invisible(gc())
  }

  # Exact pooled weighted P1 and P5.
  p1 <- setNames(numeric(length(pollutants)), pollutants)
  p5 <- setNames(numeric(length(pollutants)), pollutants)

  for (p in pollutants) {
    analysis_log(
      paste0(
        "Calculating exact pooled weighted P1/P5 for ", p, "."
      ),
      log_file
    )

    parts <- lapply(
      outcome_codes,
      function(outcome_code) {
        readRDS(
          file.path(
            temp_dir,
            paste0(outcome_code, "__", p, ".rds")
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
      probs = c(0.01, 0.05)
    )

    p1[p] <- q[1L]
    p5[p] <- q[2L]

    rm(parts, pooled, q)
    invisible(gc())
  }

  # Pooled city-year mean exposure. Each matched set contributes one
  # matched-set-specific sampled-day mean to the city-year average. Outcome
  # summaries are stacked and then aggregated, avoiding any simultaneous
  # loading of the three full outcome datasets.
  city_year_long <- data.table::rbindlist(
    lapply(
      seq_along(city_year_parts),
      function(i) {
        x <- data.table::copy(city_year_parts[[i]])
        x[, outcome_code := outcome_codes[i]]
        x
      }
    ),
    use.names = TRUE,
    fill = TRUE
  )

  sum_cols <- paste0(pollutants, "_sum")

  city_year <- city_year_long[
    ,
    c(
      list(
        n_sets = sum(n_sets, na.rm = TRUE)
      ),
      lapply(.SD, sum, na.rm = TRUE)
    ),
    by = .(city, year),
    .SDcols = sum_cols
  ]

  for (p in pollutants) {
    city_year[
      ,
      (p) := get(paste0(p, "_sum")) / n_sets
    ]
  }

  city_year[, (sum_cols) := NULL]
  data.table::setorder(city_year, city, year)

  # Construct the common city-specific contrast relative to 2013.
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

  city_year_contrast <- merge(
    city_year,
    baseline,
    by = "city",
    all.x = TRUE,
    sort = FALSE
  )

  for (p in pollutants) {
    city_year_contrast[
      ,
      (paste0("delta_", p)) :=
        get(paste0(p, "_2013")) - get(p)
    ]
  }

  city_year_contrast[
    ,
    has_2013_reference :=
      stats::complete.cases(.SD),
    .SDcols = paste0(pollutants, "_2013")
  ]

  data.table::setorder(city_year_contrast, city, year)

  # Paper-facing summary table of the common empirical references.
  reference_table <- data.table::data.table(
    pollutant = config$pollutants$pollutant,
    label = config$pollutants$label,
    unit = config$pollutants$unit,
    P1 = as.numeric(p1[config$pollutants$pollutant]),
    P5 = as.numeric(p5[config$pollutants$pollutant])
  )

  result <- list(
    reference = list(
      P1 = p1,
      P5 = p5,
      table = reference_table
    ),

    city_year = list(
      exposure = city_year,
      contrast_2013 = city_year_contrast
    ),

    metadata = list(
      pollutant_order = pollutants,
      pollutant_units = setNames(
        config$pollutants$unit,
        config$pollutants$pollutant
      ),
      pollutant_lags = config$exposure$pollutant_lags,
      weighting = paste(
        "equal total weight per matched set;",
        "equal weight for sampled days within matched set"
      ),
      n_pooled_matched_sets = total_matched_sets,
      outcome_codes = outcome_codes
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
      "SHARED REFERENCE COMPLETE | Saved: ",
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
# shared_reference <- build_shared_reference(
#   config = config,
#   overwrite = FALSE
# )
