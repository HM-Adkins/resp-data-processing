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
