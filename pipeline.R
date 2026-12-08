#!/usr/bin/env Rscript

box::use(
  locate = . / locate[...],
  extract = . / extract[...],
  regress = . / regress[...],
  quality_filter = . / filter[process_quality_control],
  correct = . / correct[summarise_corrected_data]
)

#' Prepare rate or concentration data for analysis
#'
#' @param data Input data frame.
#' @param data_type Either `"concentration"` or `"rate"`.
#' @param experiment Experiment identifier.
#' @param start_time,end_time Experiment boundaries as
#'   `"YYYY-MM-DD HH:MM:SS"` strings.
#' @param tz Time zone for date-times and boundaries.
#' @param date_format Format of input date-time strings.
#' @param chamber_numbers Optional chamber numbers; `NULL` selects all.
#' @param id_delimiter Separator between species and ID in chamber notes.
#' @returns A list containing located columns, metadata data, experimental
#'   observations, and chamber data frames.
#' @export
prepare_data <- function(data, data_type, experiment, start_time, end_time,
                         tz, date_format, chamber_numbers = NULL,
                         id_delimiter = "-") {
  located <- locate_columns(data, data_type)
  if (!is.null(chamber_numbers)) {
    located <- select_chamber_subset(located, chamber_numbers)
  }

  extracted <- extract_data(data, located)
  metadata <- format_metadata(
    extracted$metadata, located, experiment, id_delimiter
  )
  time_series <- format_time_series(
    extracted$time_series, located, tz, date_format
  )
  experimental <- extract_experimental_data(
    time_series, located, data_type, start_time, end_time, tz
  )
  chambers <- build_chamber_list(
    experimental, metadata, located, data_type
  )

  list(
    located = located,
    metadata = metadata,
    experimental = experimental,
    chambers = chambers
  )
}

#' Export a pipeline stage
#'
#' @param results List returned by the preparation or regression stage.
#' @param stage Character string: `"prepared"` or `"regression"`.
#' @param data_type Character string: `"concentration"` or `"rate"`.
#' @param export_path Character string used as the output file prefix.
#' @returns Invisibly returns `NULL`. Writes CSV files and an RDS checkpoint.
#' @export
export_stage <- function(results, stage, data_type, export_path) {
  if (!is.character(export_path) || length(export_path) != 1L ||
      is.na(export_path) || !nzchar(trimws(export_path))) {
    stop("export_path must be a non-empty character string.", call. = FALSE)
  }
  output_dir <- dirname(export_path)
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    if (!dir.exists(output_dir)) {
      stop("Could not create output directory: ", output_dir, call. = FALSE)
    }
  }

  tables <- if (stage == "prepared") {
    list(metadata = results$metadata, experimental = results$experimental,
         chambers = dplyr::bind_rows(results$chambers))
  } else {
    list(regression_points = results$regression_points,
         measure_stats = results$measure_stats)
  }

  for (name in names(tables)) {
    utils::write.csv(tables[[name]], paste0(export_path, "_", name, ".csv"),
                     row.names = FALSE, na = "")
  }
  saveRDS(
    list(schema_version = 1L, stage = stage, data_type = data_type,
         results = results),
    paste0(export_path, "_", stage, ".rds")
  )
  invisible(NULL)
}

#' Compare unbinned and binned regressions with quality summaries
#'
#' @param prepared Concentration preparation result.
#' @param bin_sizes Positive whole-number bin sizes.
#' @param r2_threshold Minimum passing R2, inclusive.
#' @param extra_r2_thresholds Additional thresholds reported in `summary` as
#'   `n_pass_r2_<threshold>`, `n_low_r2_<threshold>`, `perc_pass_r2_<threshold>`
#'   and `perc_low_r2_<threshold>`. Defaults to 0.85.
#' @returns Comparison with full variants, per-observation comparison and
#'   per-chamber quality summaries.
#' @export
compare_regression_quality <- function(prepared, bin_sizes, r2_threshold = 0.9,
                                       extra_r2_thresholds = 0.85) {
  if (!is.numeric(extra_r2_thresholds) || anyNA(extra_r2_thresholds) ||
      any(extra_r2_thresholds < 0 | extra_r2_thresholds > 1)) {
    stop("extra_r2_thresholds must be numbers between 0 and 1.", call. = FALSE)
  }
  extra_r2_thresholds <- setdiff(unique(extra_r2_thresholds), r2_threshold)
  result <- regress$compare_regressions(
    prepared$chambers, prepared$metadata, bin_sizes
  )
  result$quality <- lapply(result$variants, function(variant) {
    quality_filter$process_quality_control(
      variant$chamber_list, prepared$metadata, r2_threshold
    )
  })
  result$summary <- dplyr::bind_rows(lapply(names(result$quality), function(name) {
    quality <- result$quality[[name]]
    summary <- cbind(variant = name, quality$summary)
    for (threshold in extra_r2_thresholds) {
      suffix <- format(threshold)
      r2 <- lapply(summary$chamber, function(chamber) {
        quality$chamber_list[[paste0("CH", chamber)]]$r2
      })
      n_pass <- vapply(r2, function(x) sum(x >= threshold, na.rm = TRUE), numeric(1))
      n_low <- vapply(r2, function(x) sum(x < threshold, na.rm = TRUE), numeric(1))
      summary[[paste0("n_pass_r2_", suffix)]] <- n_pass
      summary[[paste0("n_low_r2_", suffix)]] <- n_low
      summary[[paste0("perc_pass_r2_", suffix)]] <-
        ifelse(summary$n_raw == 0, NA_real_, round(100 * n_pass / summary$n_raw, 2))
      summary[[paste0("perc_low_r2_", suffix)]] <-
        ifelse(summary$n_raw == 0, NA_real_, round(100 * n_low / summary$n_raw, 2))
    }
    summary
  }))
  result
}

#' Save an interactive workflow stage
#'
#' Writes stage-specific CSV tables and an RDS containing the complete result.
#' Use separate prefixes for separate stages to avoid overwriting files.
#' @param results Quality, regression comparison, control analysis, corrected
#'   chamber list, or final clean data.
#' @param stage One of "quality", "comparison", "control", "corrected", "clean".
#' @param export_path Output file prefix.
#' @param r2_threshold R2 threshold for the corrected-stage summary.
#' @returns Invisibly returns NULL.
#' @export
export_workflow_stage <- function(results, stage, export_path,
                                  r2_threshold = 0.9) {
  stage <- match.arg(stage, c("quality", "comparison", "control", "corrected",
                              "clean"))
  if (!is.character(export_path) || length(export_path) != 1L ||
      is.na(export_path) || !nzchar(trimws(export_path))) {
    stop("export_path must be a non-empty character string.", call. = FALSE)
  }
  tables <- switch(stage,
    quality = list(flagged = dplyr::bind_rows(results$chamber_list),
                   summary = results$summary),
    comparison = {
      points <- dplyr::bind_rows(lapply(names(results$variants), function(name) {
        cbind(variant = name, results$variants[[name]]$regression_points)
      }))
      rates <- dplyr::bind_rows(lapply(names(results$variants), function(name) {
        cbind(variant = name, dplyr::bind_rows(results$variants[[name]]$chamber_list))
      }))
      list(points = points, rates = rates, comparison = results$comparison,
           summary = results$summary)
    },
    control = list(data = dplyr::bind_rows(results$data), summary = results$summary),
    corrected = list(data = dplyr::bind_rows(results),
                     summary = correct$summarise_corrected_data(
                       results, r2_threshold
                     )),
    clean = list(data = results)
  )
  if (any(!vapply(tables, is.data.frame, logical(1)))) {
    stop("Results do not match the requested stage.", call. = FALSE)
  }
  output_dir <- dirname(export_path)
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    if (!dir.exists(output_dir)) {
      stop("Could not create output directory: ", output_dir, call. = FALSE)
    }
  }
  for (name in names(tables)) {
    utils::write.csv(tables[[name]], paste0(export_path, "_", stage, "_",
                                           name, ".csv"), row.names = FALSE, na = "")
  }
  saveRDS(list(schema_version = 1L, stage = stage, results = results),
          paste0(export_path, "_", stage, ".rds"))
  invisible(NULL)
}

#' Run regressions from a preparation checkpoint
#'
#' @param checkpoint_path Character string naming a preparation RDS checkpoint.
#' @param bin_size Numeric positive whole number of observations per bin, or
#'   `NULL` for unbinned regression.
#' @param export_path Optional character string used as the output file prefix.
#' @returns The result of `regress$process_regressions()`. Errors if the
#'   checkpoint is invalid or contains rate data.
#' @export
resume_regressions <- function(checkpoint_path, bin_size = NULL,
                               export_path = NULL) {
  if (!is.character(checkpoint_path) || length(checkpoint_path) != 1L ||
      is.na(checkpoint_path) || !nzchar(checkpoint_path) ||
      !file.exists(checkpoint_path)) {
    stop("Preparation checkpoint file not found.", call. = FALSE)
  }
  checkpoint <- readRDS(checkpoint_path)
  if (!is.list(checkpoint) || !identical(checkpoint$schema_version, 1L) ||
      !identical(checkpoint$stage, "prepared") ||
      !(identical(checkpoint$data_type, "concentration") ||
        identical(checkpoint$data_type, "rate")) ||
      !is.list(checkpoint$results) ||
      !is.data.frame(checkpoint$results$metadata) ||
      !is.list(checkpoint$results$chambers)) {
    stop("Invalid or unsupported preparation checkpoint.", call. = FALSE)
  }
  if (checkpoint$data_type != "concentration") {
    stop("Regression requires a concentration checkpoint.", call. = FALSE)
  }
  result <- process_regressions(
    checkpoint$results$chambers, checkpoint$results$metadata, bin_size
  )
  if (!is.null(export_path)) {
    export_stage(result, "regression", "concentration", export_path)
  }
  result
}

#' Prepare data and optionally run concentration regressions
#'
#' Rate data are prepared without regression because they already contain
#' respiration rates. Preparation can be exported even if regression later
#' fails, and its checkpoint can be used with [resume_regressions()].
#'
#' @param data Input data frame.
#' @param data_type Character string: `"concentration"` or `"rate"`.
#' @param experiment Experiment identifier.
#' @param start_time,end_time Experiment boundaries as
#'   `"YYYY-MM-DD HH:MM:SS"` strings.
#' @param tz Character string naming the time zone for date-times.
#' @param date_format Character string giving the input date-time format.
#' @param chamber_numbers Optional numeric or character vector of chambers;
#'   `NULL` selects all.
#' @param id_delimiter Character string separating species and ID.
#' @param bin_size Numeric positive whole number of observations per bin, or
#'   `NULL` for unbinned regression. Only applicable to concentration data.
#' @param run_regression Logical: whether to run concentration regressions.
#' @param export_path Optional character string used as the output file prefix.
#'   When supplied, writes CSV files and RDS checkpoints for stages that run.
#' @returns The list from [prepare_data()] with `regression` added. For
#'   concentration data when enabled, `regression` is the result of
#'   `regress$process_regressions()`; otherwise it is `NULL`.
#' @export
run_pipeline <- function(data, data_type, experiment, start_time, end_time,
                         tz, date_format, chamber_numbers = NULL,
                         id_delimiter = "-", bin_size = NULL,
                         run_regression = TRUE, export_path = NULL) {
  data_type <- match.arg(data_type, c("concentration", "rate"))
  if (!is.logical(run_regression) || length(run_regression) != 1L ||
      is.na(run_regression)) {
    stop("run_regression must be TRUE or FALSE.", call. = FALSE)
  }
  if (data_type == "rate" && !is.null(bin_size)) {
    stop("bin_size is only applicable to concentration data.", call. = FALSE)
  }
  if (!run_regression && !is.null(bin_size)) {
    stop("bin_size requires regression to run.", call. = FALSE)
  }

  prepared <- prepare_data(
    data, data_type, experiment, start_time, end_time, tz, date_format,
    chamber_numbers, id_delimiter
  )
  if (!is.null(export_path)) {
    export_stage(prepared, "prepared", data_type, export_path)
  }
  regression <- if (data_type == "concentration" && run_regression) {
    process_regressions(prepared$chambers, prepared$metadata, bin_size)
  } else {
    NULL
  }
  if (!is.null(export_path) && !is.null(regression)) {
    export_stage(regression, "regression", data_type, export_path)
  }

  c(prepared, list(regression = regression))
}
