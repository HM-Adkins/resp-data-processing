#!/usr/bin/env Rscript

box::use(
  ./locate[...],
  ./extract[...]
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
#' @returns A list containing located columns, descriptive data, experimental
#'   observations, and chamber data frames.
#' @export
prepare_data <- function(data, data_type, experiment, start_time, end_time,
                         tz, date_format, chamber_numbers = NULL,
                         id_delimiter = "-") {
  located <- locate_columns(data, data_type)
  if (!is.null(chamber_numbers)) {
    located <- select_chamber_subset(located, chamber_numbers)
  }

  extracted <- extract_descriptive_data(data, located)
  descriptive <- format_descriptive_data(
    extracted$descriptive, located, experiment, id_delimiter
  )
  formatted <- format_time_series(
    extracted$time_series, located, tz, date_format
  )
  experimental <- extract_experimental_data(
    formatted, located, data_type, start_time, end_time, tz
  )
  chambers <- build_chamber_list(
    experimental, descriptive, located, data_type
  )

  list(
    located = located,
    descriptive = descriptive,
    experimental = experimental,
    chambers = chambers
  )
}
