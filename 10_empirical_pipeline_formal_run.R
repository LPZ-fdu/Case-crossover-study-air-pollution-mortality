###############################################################################
# File: 10_empirical_pipeline_formal_run.R
# Project: Joint air-pollution mortality burden in China
# Purpose:
#   One-command runner for the FINAL empirical analysis pipeline.
#
# Default behavior:
#   - Starts from Stage 1 and checks/runs the complete empirical workflow.
#   - Reuses valid completed outputs and bootstrap checkpoints, making the
#     workflow restart-safe after interruption.
#   - Rebuilds risk, burden, and sensitivity outputs when the configured
#     pipeline revision changes.
#   - Simulation analysis is maintained as an independent workflow.
#
# Final empirical workflow:
#   1. Generalized AIPW risk analyses and prespecified diagnostics
#   2. Shared pooled P5/P1 and city-year exposure reference
#   3. Outcome-specific P5 burden, Shapley allocation, and 2013 contrasts
#   4. Combined burden across the three mutually exclusive outcomes
#   5. 1,000-replicate matched-set complete-refit bootstrap
#   6. Six prespecified point-estimate sensitivity analyses
#   7. Manuscript/supplement result export and final validation
#
# Restarting:
#   Submit the same command again. Completed current-revision outputs are
#   skipped; existing bootstrap replicate checkpoints are reused; unsuccessful
#   bootstrap replicates are retried once before finalization.
#
# Optional environment variables:
#   START_STAGE=1        first stage to consider (default 1)
#   STOP_AFTER_STAGE=7   last stage to run (default 7)
#   FORCE_MAIN=0         set 1 to refit current-revision risk/burden outputs
#   FORCE_BOOTSTRAP=0    set 1 to overwrite matched-set replicate checkpoints
#   FORCE_SENSITIVITY=0  set 1 to rerun all sensitivity analyses
#   FORCE_EXPORT=1       set 0 to preserve an existing final workbook
###############################################################################


###############################################################################
# 0. Paths and global execution settings
###############################################################################

PROJECT_ROOT <- Sys.getenv(
  "AIR_POLLUTION_PROJECT_ROOT",
  unset = ""
)

if (!nzchar(PROJECT_ROOT)) {
  stop(
    "Environment variable AIR_POLLUTION_PROJECT_ROOT is not set. ",
    "Please set it to the project root directory before running the analysis."
  )
}

CODE_DIR <- file.path(PROJECT_ROOT, "code")

get_env_flag <- function(name, default = FALSE) {
  x <- Sys.getenv(name, unset = if (default) "1" else "0")
  tolower(trimws(x)) %in% c("1", "true", "t", "yes", "y")
}

get_env_integer <- function(name, default) {
  x <- suppressWarnings(as.integer(Sys.getenv(name, unset = as.character(default))))
  if (!is.finite(x)) default else x
}

START_STAGE <- get_env_integer("START_STAGE", 1L)
STOP_AFTER_STAGE <- get_env_integer("STOP_AFTER_STAGE", 7L)

FORCE_MAIN <- get_env_flag("FORCE_MAIN", FALSE)
FORCE_BOOTSTRAP <- get_env_flag("FORCE_BOOTSTRAP", FALSE)
FORCE_SENSITIVITY <- get_env_flag("FORCE_SENSITIVITY", FALSE)
FORCE_EXPORT <- get_env_flag("FORCE_EXPORT", TRUE)

RETRY_FAILED_BOOTSTRAP_ONCE <- TRUE
CORRELATION_SAMPLE_PER_OUTCOME <- 1000000L

if (START_STAGE < 1L || START_STAGE > 7L) {
  stop("START_STAGE must be between 1 and 7.")
}
if (STOP_AFTER_STAGE < START_STAGE || STOP_AFTER_STAGE > 7L) {
  stop("STOP_AFTER_STAGE must be between START_STAGE and 7.")
}

source(file.path(CODE_DIR, "00_config.R"))
source(file.path(CODE_DIR, "01_common_functions.R"))

config <- make_main_config()
outcome_codes <- names(config$outcomes)

if (!identical(normalizePath(config$project_root, mustWork = FALSE),
               normalizePath(PROJECT_ROOT, mustWork = FALSE))) {
  stop("The project root in 00_config.R does not match PROJECT_ROOT in this runner.")
}

ensure_directory(config$result_dir)
PIPELINE_LOG <- file.path(config$result_dir, "formal_empirical_pipeline.log")

formal_log <- function(message) {
  analysis_log(message, PIPELINE_LOG)
}

run_stage <- function(stage_number, stage_name, expr) {
  if (stage_number < START_STAGE || stage_number > STOP_AFTER_STAGE) {
    formal_log(paste0("SKIP STAGE ", stage_number, " BY RANGE | ", stage_name))
    return(invisible(NULL))
  }

  formal_log("============================================================")
  formal_log(paste0("START STAGE ", stage_number, " | ", stage_name))
  t0 <- Sys.time()

  value <- tryCatch(
    eval.parent(substitute(expr)),
    error = function(e) {
      formal_log(paste0(
        "FAILED STAGE ", stage_number, " | ", stage_name,
        " | ", conditionMessage(e)
      ))
      stop(e)
    }
  )

  elapsed <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  formal_log(paste0(
    "COMPLETE STAGE ", stage_number, " | ", stage_name,
    " | elapsed_min=", sprintf("%.2f", elapsed)
  ))
  invisible(value)
}

safe_read <- function(path) {
  if (!file.exists(path)) return(NULL)
  tryCatch(readRDS(path), error = function(e) NULL)
}

is_current_revision <- function(x) {
  !is.null(x) && identical(x$analysis_revision, config$pipeline_revision)
}

risk_result_path <- function(code) {
  file.path(config$result_dir, code, "risk_result.rds")
}

burden_result_path <- function(code) {
  file.path(config$result_dir, code, "burden_result.rds")
}

sensitivity_result_path <- function(scenario, code) {
  file.path(config$result_dir, "sensitivity", scenario, code, "sensitivity_result.rds")
}

bootstrap_summary_path <- function(code) {
  file.path(config$result_dir, "bootstrap", "matched_set", code, "bootstrap_inference.rds")
}

bootstrap_replicate_path <- function(code, id) {
  file.path(
    config$result_dir, "bootstrap", "matched_set", code,
    sprintf("replicate_%04d.rds", as.integer(id))
  )
}

bootstrap_summary_complete <- function(path, expected_B, min_success) {
  x <- safe_read(path)
  if (is.null(x)) return(FALSE)
  identical(x$analysis_revision, config$pipeline_revision) &&
    is.finite(x$attempted) &&
    as.integer(x$attempted) == as.integer(expected_B) &&
    is.finite(x$success_fraction) &&
    x$success_fraction >= min_success
}

find_unsuccessful_bootstrap_ids <- function(code, ids) {
  bad <- integer(0)
  for (b in ids) {
    path <- bootstrap_replicate_path(code, b)
    if (!file.exists(path)) {
      bad <- c(bad, b)
      next
    }
    x <- safe_read(path)
    if (is.null(x) || !isTRUE(x$successful)) {
      bad <- c(bad, b)
    }
  }
  sort(unique(as.integer(bad)))
}

validate_primary_outputs <- function(require_combined = TRUE) {
  missing <- character(0)
  for (code in outcome_codes) {
    if (!file.exists(risk_result_path(code))) {
      missing <- c(missing, risk_result_path(code))
    }
    if (!file.exists(burden_result_path(code))) {
      missing <- c(missing, burden_result_path(code))
    }
  }
  shared <- file.path(config$result_dir, "shared", "shared_reference.rds")
  combined <- file.path(config$result_dir, "combined", "combined_burden_result.rds")
  if (!file.exists(shared)) missing <- c(missing, shared)
  if (isTRUE(require_combined) && !file.exists(combined)) missing <- c(missing, combined)
  if (length(missing) > 0L) {
    stop("Missing primary output(s): ", paste(missing, collapse = "; "))
  }
  invisible(TRUE)
}


###############################################################################
# 1. Outcome-specific risk analyses
###############################################################################

run_stage(1L, "Generalized AIPW risk analyses and model diagnostics", {
  source(file.path(CODE_DIR, "02_risk_analysis.R"))

  for (code in outcome_codes) {
    path <- risk_result_path(code)
    existing <- safe_read(path)
    current <- is_current_revision(existing)

    if (current && !FORCE_MAIN) {
      formal_log(paste0("SKIP CURRENT RISK RESULT | ", code, " | ", path))
    } else {
      if (!is.null(existing) && !current) {
        formal_log(paste0("REFIT RISK RESULT FOR CURRENT REVISION | ", code))
      }
      run_risk_analysis(
        data_path = config$outcomes[[code]]$data_path,
        outcome_code = code,
        outcome_name = config$outcomes[[code]]$name,
        config = config,
        collect_diagnostics = TRUE,
        overwrite = file.exists(path)
      )
    }

    check <- safe_read(path)
    if (!is_current_revision(check)) {
      stop("Risk result failed final-revision validation: ", path)
    }
    invisible(gc())
  }
})


###############################################################################
# 2. Shared P5/P1 and city-year reference
###############################################################################

run_stage(2L, "Shared pooled P5/P1 and city-year exposure reference", {
  source(file.path(CODE_DIR, "03_shared_reference.R"))

  path <- file.path(config$result_dir, "shared", "shared_reference.rds")
  if (file.exists(path) && !FORCE_MAIN) {
    formal_log(paste0("SKIP EXISTING SHARED REFERENCE | ", path))
  } else {
    build_shared_reference(
      config = config,
      overwrite = file.exists(path)
    )
  }

  if (!file.exists(path)) stop("Shared reference was not created: ", path)
})


###############################################################################
# 3. Outcome-specific burden analyses
###############################################################################

run_stage(3L, "Outcome-specific joint P5 burden, Shapley, and 2013 contrasts", {
  source(file.path(CODE_DIR, "04_burden_analysis.R"))

  for (code in outcome_codes) {
    path <- burden_result_path(code)
    existing <- safe_read(path)
    current <- is_current_revision(existing)

    if (current && !FORCE_MAIN) {
      formal_log(paste0("SKIP CURRENT BURDEN RESULT | ", code, " | ", path))
    } else {
      if (!is.null(existing) && !current) {
        formal_log(paste0("REFIT BURDEN RESULT FOR CURRENT REVISION | ", code))
      }
      run_burden_analysis(
        data_path = config$outcomes[[code]]$data_path,
        outcome_code = code,
        outcome_name = config$outcomes[[code]]$name,
        config = config,
        overwrite = file.exists(path)
      )
    }

    check <- safe_read(path)
    if (!is_current_revision(check)) {
      stop("Burden result failed final-revision validation: ", path)
    }
    invisible(gc())
  }
})


###############################################################################
# 4. Combined burden
###############################################################################

run_stage(4L, "Combined burden across mutually exclusive outcomes", {
  source(file.path(CODE_DIR, "05_combine_burden_results.R"))

  validate_primary_outputs(require_combined = FALSE)
  path <- file.path(config$result_dir, "combined", "combined_burden_result.rds")
  burden_paths <- vapply(outcome_codes, burden_result_path, character(1))

  needs_rebuild <- FORCE_MAIN || !file.exists(path)
  if (!needs_rebuild) {
    combined_time <- file.info(path)$mtime
    burden_times <- file.info(burden_paths)$mtime
    needs_rebuild <- any(is.na(burden_times)) || any(burden_times > combined_time)
  }

  if (needs_rebuild) {
    combine_burden_results(
      config = config,
      overwrite = file.exists(path)
    )
  } else {
    formal_log(paste0("SKIP CURRENT COMBINED BURDEN | ", path))
  }

  if (!file.exists(path)) stop("Combined burden result was not created: ", path)
})


###############################################################################
# 5. Primary matched-set complete-refit bootstrap
###############################################################################

run_stage(5L, "Primary 1,000-replicate matched-set complete-refit bootstrap", {
  source(file.path(CODE_DIR, "06_bootstrap_inference.R"))

  B <- as.integer(config$bootstrap$primary_replicates)
  ids <- seq_len(B)
  min_success <- as.numeric(config$bootstrap$minimum_success_fraction)

  combined_boot_path <- file.path(
    config$result_dir, "bootstrap", "matched_set", "combined", "bootstrap_inference.rds"
  )
  outcome_complete <- vapply(
    outcome_codes,
    function(code) bootstrap_summary_complete(bootstrap_summary_path(code), B, min_success),
    logical(1)
  )
  combined_complete <- bootstrap_summary_complete(combined_boot_path, B, min_success)

  if (all(outcome_complete) && combined_complete && !FORCE_BOOTSTRAP) {
    formal_log("SKIP COMPLETE MATCHED-SET BOOTSTRAP | 1,000 replicates already finalized.")
  } else {
    formal_log("BUILD/RESUME BOOTSTRAP SHARED P5 AND CITY-YEAR REFERENCES")
    build_bootstrap_shared_reference(
      replicate_ids = ids,
      bootstrap_type = "matched_set",
      config = config,
      overwrite = FORCE_BOOTSTRAP
    )

    for (code in outcome_codes) {
      formal_log(paste0("RUN/RESUME BOOTSTRAP OUTCOME | ", code))
      run_outcome_bootstrap(
        outcome_code = code,
        replicate_ids = ids,
        bootstrap_type = "matched_set",
        config = config,
        overwrite = FORCE_BOOTSTRAP
      )

      if (isTRUE(RETRY_FAILED_BOOTSTRAP_ONCE)) {
        failed <- find_unsuccessful_bootstrap_ids(code, ids)
        if (length(failed) > 0L) {
          formal_log(paste0(
            "RETRY UNSUCCESSFUL BOOTSTRAP REPLICATES ONCE | ", code,
            " | n=", length(failed)
          ))
          run_outcome_bootstrap(
            outcome_code = code,
            replicate_ids = failed,
            bootstrap_type = "matched_set",
            config = config,
            overwrite = TRUE
          )
        }
      }
      invisible(gc())
    }

    formal_log("FINALIZE OUTCOME-SPECIFIC BOOTSTRAP INFERENCE")
    for (code in outcome_codes) {
      finalize_outcome_bootstrap(
        outcome_code = code,
        bootstrap_type = "matched_set",
        replicate_ids = ids,
        config = config,
        minimum_success_fraction = min_success,
        overwrite = TRUE
      )
    }

    formal_log("FINALIZE COMBINED BOOTSTRAP INFERENCE")
    finalize_combined_bootstrap(
      bootstrap_type = "matched_set",
      replicate_ids = ids,
      config = config,
      minimum_success_fraction = min_success,
      overwrite = TRUE
    )
  }

  for (code in outcome_codes) {
    path <- bootstrap_summary_path(code)
    if (!bootstrap_summary_complete(path, B, min_success)) {
      stop("Outcome bootstrap inference did not meet the formal completion criterion: ", path)
    }
  }
  if (!bootstrap_summary_complete(combined_boot_path, B, min_success)) {
    stop("Combined bootstrap inference did not meet the formal completion criterion: ", combined_boot_path)
  }
})


###############################################################################
# 6. Six prespecified point-estimate sensitivity analyses
###############################################################################

run_stage(6L, "Six prespecified sensitivity analyses", {
  source(file.path(CODE_DIR, "07_sensitivity_analysis.R"))

  scenarios <- c(
    "P1",
    "pollutant_lag03",
    "meteo_lag07",
    "pmcoarse_invalid",
    "xgb_tuning_20pct",
    "flexible_spline"
  )

  # Two scenarios require their own pooled exposure reference.
  for (scenario in c("pollutant_lag03", "pmcoarse_invalid")) {
    cfg_s <- make_sensitivity_config(scenario, config)
    shared_path <- file.path(cfg_s$result_dir, "shared", "shared_reference.rds")
    if (!file.exists(shared_path) || FORCE_SENSITIVITY) {
      build_sensitivity_shared_reference(
        scenario = scenario,
        base_config = config,
        overwrite = file.exists(shared_path)
      )
    } else {
      formal_log(paste0("SKIP SENSITIVITY SHARED REFERENCE | ", scenario))
    }
  }

  for (scenario in scenarios) {
    for (code in outcome_codes) {
      path <- sensitivity_result_path(scenario, code)
      existing <- safe_read(path)
      current <- is_current_revision(existing)

      if (current && !FORCE_SENSITIVITY) {
        formal_log(paste0("SKIP CURRENT SENSITIVITY | ", scenario, " | ", code))
      } else {
        run_sensitivity_analysis(
          outcome_code = code,
          scenario = scenario,
          base_config = config,
          overwrite = FORCE_SENSITIVITY || (!is.null(existing) && !current)
        )
      }

      check <- safe_read(path)
      if (!is_current_revision(check)) {
        stop("Sensitivity result failed final-revision validation: ", path)
      }
      invisible(gc())
    }
  }
})


###############################################################################
# 7. Final manuscript/supplement result export and validation
###############################################################################

run_stage(7L, "Final paper-result export and validation", {
  source(file.path(CODE_DIR, "09_export_paper_results.R"))

  validate_primary_outputs()

  B <- as.integer(config$bootstrap$primary_replicates)
  min_success <- as.numeric(config$bootstrap$minimum_success_fraction)
  for (code in outcome_codes) {
    if (!bootstrap_summary_complete(bootstrap_summary_path(code), B, min_success)) {
      stop("Final export requires completed matched-set bootstrap inference for: ", code)
    }
  }

  export_paper_results(
    config = config,
    overwrite = FORCE_EXPORT,
    correlation_sample_per_outcome = CORRELATION_SAMPLE_PER_OUTCOME
  )

  excel_path <- file.path(config$result_dir, "paper_results", "paper_results.xlsx")
  rds_path <- file.path(config$result_dir, "paper_results", "paper_results.rds")

  if (!file.exists(excel_path) || !file.exists(rds_path)) {
    stop("Final paper-result export is incomplete.")
  }

  success_path <- file.path(config$result_dir, "EMPIRICAL_PIPELINE_SUCCESS.txt")
  writeLines(
    c(
      "FINAL EMPIRICAL PIPELINE COMPLETED SUCCESSFULLY",
      paste0("Pipeline revision: ", config$pipeline_revision),
      paste0("Completed: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
      paste0("R version: ", paste(R.version$major, R.version$minor, sep = ".")),
      paste0("Primary matched-set bootstrap replicates: ", config$bootstrap$primary_replicates),
      paste0("Paper results workbook: ", excel_path),
      "Simulation analysis is maintained as an independent workflow."
    ),
    success_path
  )

  formal_log(paste0("FINAL PAPER RESULTS | ", excel_path))
  formal_log(paste0("SUCCESS MARKER | ", success_path))
})

formal_log("============================================================")
formal_log(paste0(
  "EMPIRICAL PIPELINE COMMAND FINISHED | stages ", START_STAGE,
  " through ", STOP_AFTER_STAGE
))
formal_log("============================================================")
