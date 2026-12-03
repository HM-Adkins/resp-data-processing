#!/usr/bin/env Rscript

box::use(
  . / locate[...],
  . / extract[...],
  . / regress[...]
)

data_type <- "concentration"
chamber_numbers <- c(1:8)
experiment <- "18"
start_time <- "2023-07-26 09:00:00"
end_time <- "2023-07-26 16:30:00"
tz <- "America/Chicago"

located <- locate_columns(data, data_type)
located

located <- select_chamber_subset(located, chamber_numbers)
located

extracted <- extract_data(data, located)
str(extracted)

metadata <- format_metadata(
  extracted$metadata, located, experiment,
  id_delimiter = "-"
)
str(metadata)

time_series <- format_time_series(
  extracted$time_series, located, tz,
  date_format = "%m/%d/%Y/%I:%M:%S %p"
)
str(time_series)

experimental <- extract_experimental_data(
  time_series, located, data_type, start_time, end_time, tz
)

chambers <- build_chamber_list(
  experimental, metadata, located, data_type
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
