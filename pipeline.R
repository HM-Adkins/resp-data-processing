#!/usr/bin/env Rscript

box::use(
  locate = . / locate[...],
  extract = . / extract[...],
  regress = . / regress[...]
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

#' Prepare data and run concentration regressions
#'
#' Rate data are prepared without regression because they already contain
#' respiration rates.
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
#' @returns The list from [prepare_data()] with `regression` added. For
#'   concentration data, `regression` is the result of
#'   `regress$process_regressions()`; for rate data it is `NULL`.
#' @export
run_pipeline <- function(data, data_type, experiment, start_time, end_time,
                         tz, date_format, chamber_numbers = NULL,
                         id_delimiter = "-", bin_size = NULL) {
  data_type <- match.arg(data_type, c("concentration", "rate"))
  if (data_type == "rate" && !is.null(bin_size)) {
    stop("bin_size is only applicable to concentration data.", call. = FALSE)
  }

  prepared <- prepare_data(
    data, data_type, experiment, start_time, end_time, tz, date_format,
    chamber_numbers, id_delimiter
  )
  regression <- if (data_type == "concentration") {
    process_regressions(prepared$chambers, prepared$metadata, bin_size)
  } else {
    NULL
  }

  c(prepared, list(regression = regression))
}
