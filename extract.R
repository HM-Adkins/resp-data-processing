#' Extract metadata and time-series data
#'
#' Separates metadata columns from the remaining input columns.
#'
#' @param data Original input data frame used by [locate_columns()].
#' @param located List returned by [locate_columns()] or
#'   [select_chamber_subset()].
#' @returns A list with `metadata` and `time_series` data frames.
#' @export
extract_data <- function(data, located) {
  fields <- c(
    "chamber", "chamber_notes", "www_g", "tww_g",
    "resp_vol_ml", "ch_vol_ml"
  )
  columns <- unlist(located$names[fields], use.names = FALSE)

  list(
    metadata = data[, columns, drop = FALSE],
    time_series = data[, !names(data) %in% columns, drop = FALSE]
  )
}

#' Parse species and IDs from chamber notes
#'
#' @param notes Character vector of chamber notes containing species and ID.
#' @param id_delimiter Character string separating species and ID.
#' @returns A list of `species` and `id` character vectors.
parse_chamber_notes <- function(notes, id_delimiter) {
  parsed <- strsplit(as.character(notes), id_delimiter, fixed = TRUE)
  valid <- vapply(parsed, function(x) {
    length(x) >= 2L &&
      nzchar(trimws(x[1])) &&
      nzchar(trimws(paste(x[-1], collapse = id_delimiter)))
  }, logical(1))
  if (any(!valid)) {
    stop("Chamber notes must contain species and ID.", call. = FALSE)
  }

  list(
    species = vapply(parsed, function(x) trimws(x[1]), character(1)),
    id = vapply(parsed, function(x) {
      trimws(paste(x[-1], collapse = id_delimiter))
    }, character(1))
  )
}

#' Format metadata chamber data
#'
#' Parses chamber numbers, species and IDs; converts measurements to numeric
#' while preserving missing values; calculates weights in kilograms; and
#' orders rows by measurement columns. Non-missing, non-numeric measurements
#' produce an error.
#'
#' @param data Descriptive data frame from [extract_data()].
#' @param located List returned by [locate_columns()] or
#'   [select_chamber_subset()].
#' @param experiment Single character or numeric experiment identifier.
#' @param id_delimiter Character string separating species and ID in chamber
#'   notes.
#' @returns A formatted data frame with one row per selected chamber.
#' @export
format_metadata <- function(data, located, experiment,
                            id_delimiter = "-") {
  fields <- c(
    "chamber", "chamber_notes", "www_g", "tww_g",
    "resp_vol_ml", "ch_vol_ml"
  )
  names(data) <- fields
  notes <- as.character(data$chamber_notes)
  data <- data[!is.na(notes) & nzchar(trimws(notes)), , drop = FALSE]
  if (nrow(data) == 0) {
    stop("No chamber metadata rows found.", call. = FALSE)
  }

  chamber_text <- as.character(data$chamber)
  matches <- regexpr("[0-9]+", chamber_text)

  if (anyNA(chamber_text) || any(matches == -1L)) {
    stop("Each metadata row must identify a chamber.", call. = FALSE)
  }

  chamber <- suppressWarnings(as.integer(regmatches(chamber_text, matches)))
  if (anyNA(chamber) || anyDuplicated(chamber)) {
    stop("Metadata must identify each chamber exactly once.", call. = FALSE)
  }

  notes <- parse_chamber_notes(data$chamber_notes, id_delimiter)

  numeric_fields <- c("www_g", "tww_g", "resp_vol_ml", "ch_vol_ml")
  for (field in numeric_fields) {
    values <- as.character(data[[field]])
    values[!is.na(values) & !nzchar(trimws(values))] <- NA_character_
    converted <- suppressWarnings(as.numeric(values))
    if (any(!is.na(values) & !is.finite(converted))) {
      stop("Invalid values in ", field, ".", call. = FALSE)
    }
    data[[field]] <- converted
  }

  result <- data.frame(
    experiment = experiment,
    chamber = chamber,
    species = notes$species,
    id = notes$id,
    www_g = data$www_g,
    tww_g = data$tww_g,
    resp_vol_ml = data$resp_vol_ml,
    ch_vol_ml = data$ch_vol_ml,
    www_kg = data$www_g / 1000,
    tww_kg = data$tww_g / 1000
  )

  chamber_numbers <- as.integer(names(located$chambers))
  positions <- match(chamber_numbers, result$chamber)
  if (anyNA(positions)) {
    stop(
      "Missing metadata for chamber(s): ",
      paste(chamber_numbers[is.na(positions)], collapse = ", "),
      call. = FALSE
    )
  }

  result[positions, , drop = FALSE]
}

#' Format the input time series
#'
#' Parses the located date-time column in the specified time zone.
#'
#' @param data Time-series data frame, such as `time_series` from
#'   [extract_data()].
#' @param located List returned by [locate_columns()] or
#'   [select_chamber_subset()].
#' @param tz Character string naming an Olson time-zone, such as `"UTC"`.
#' @param date_format Character format string for input date-times, passed to
#'   `as.POSIXct()`.
#' @returns The input data frame with its date-time column parsed as POSIXct.
#' @export
format_time_series <- function(data, located, tz, date_format) {
  column <- located$names$datetime
  parsed <- suppressWarnings(as.POSIXct(
    as.character(data[[column]]),
    format = date_format,
    tz = tz
  ))

  if (anyNA(parsed)) {
    stop(
      "Could not parse date-time in row(s): ",
      paste(which(is.na(parsed)), collapse = ", "),
      call. = FALSE
    )
  }

  data[[column]] <- parsed
  data
}

#' Keep observations within the requested time window
#'
#' @param data Time-series data frame.
#' @param datetime_column Character string naming the parsed date-time column.
#' @param start_time,end_time Character string for the time boundaries in
#'   `"YYYY-MM-DD HH:MM:SS"` format.
#' @param tz Character string naming the time zone for the boundaries.
#' @returns Rows within the inclusive time window.
filter_time <- function(data, datetime_column, start_time, end_time,
                        tz) {
  start <- as.POSIXct(start_time, format = "%Y-%m-%d %H:%M:%S", tz = tz)
  end <- as.POSIXct(end_time, format = "%Y-%m-%d %H:%M:%S", tz = tz)
  if (start >= end) {
    stop("Experiment start time must be before end time.", call. = FALSE)
  }

  datetime <- data[[datetime_column]]
  experimental <- data[datetime >= start & datetime <= end, , drop = FALSE]
  if (nrow(experimental) == 0L) {
    stop("No observations found in the experiment window.", call. = FALSE)
  }
  experimental
}

#' Keep complete concentration phase loops
#'
#' @param data Concentration data frame within the experimental window.
#' @param phase_column Character string naming the phase column.
#' @param datetime_column Character string naming the parsed date-time column.
#' @returns A list with filtered `data` and the first F1 date-time as `origin`.
filter_phase <- function(data, phase_column,
                         datetime_column) {
  phases <- toupper(trimws(as.character(data[[phase_column]])))
  f1_rows <- which(!is.na(phases) & phases == "F1")
  if (length(f1_rows) == 0) {
    stop("No F1 phase found in the experiment window.", call. = FALSE)
  }

  origin <- data[[datetime_column]][f1_rows[1]]
  data <- data[seq.int(f1_rows[1], nrow(data)), , drop = FALSE]
  phases <- toupper(trimws(as.character(data[[phase_column]])))

  loop_rows <- grepl("^[FWM][0-9]+$", phases)
  phase_numbers <- suppressWarnings(as.integer(sub("^[FWM]", "", phases)))
  loops <- unique(phase_numbers[loop_rows])
  m_counts <- vapply(loops, function(loop_number) {
    sum(phases == paste0("M", loop_number), na.rm = TRUE)
  }, integer(1))

  incomplete_loops <- loops[m_counts < 300L]
  keep <- !(loop_rows & phase_numbers %in% incomplete_loops)
  data <- data[keep, , drop = FALSE]
  phases <- toupper(trimws(as.character(data[[phase_column]])))

  m_rows <- grepl("^M[0-9]+$", phases)
  if (!any(m_rows)) {
    stop("No M phases with at least 300 observations remain.", call. = FALSE)
  }

  last_complete_m <- max(as.integer(sub("^M", "", phases[m_rows])))
  fw_rows <- grepl("^[FW][0-9]+$", phases)
  fw_numbers <- suppressWarnings(
    as.integer(sub("^[FW]", "", phases[fw_rows]))
  )
  keep <- rep(TRUE, nrow(data))
  keep[fw_rows] <- fw_numbers <= last_complete_m

  list(data = data[keep, , drop = FALSE], origin = origin)
}

#' Extract the experimental time window
#'
#' Selects observations from start through end, inclusive. For concentration
#' data, excludes rows before the first F1 and F/W/M loops with fewer than
#' 300 M-phase observations in the window. F/W phases after the last complete
#' M phase are also excluded. Rate data retain all rows in the window.
#'
#' @param data Data frame returned by [format_time_series()].
#' @param located List returned by [locate_columns()] or
#'   [select_chamber_subset()].
#' @param data_type Character string: `"concentration"` or `"rate"`.
#' @param start_time,end_time Character string for the time boundaries in
#'   `"YYYY-MM-DD HH:MM:SS"` format.
#' @param tz Character string naming the time zone for the boundaries.
#' @returns Selected rows with `time_sec` and `time_hour` elapsed-time columns.
#'   Rate loop values are converted to numeric whole numbers; blank or missing
#'   values remain `NA`. Other invalid loop values produce an error.
#' @export
extract_experimental_data <- function(data, located, data_type, start_time,
                                      end_time, tz) {
  data_type <- match.arg(data_type, c("concentration", "rate"))
  datetime_column <- located$names$datetime
  experimental <- filter_time(
    data, datetime_column, start_time, end_time, tz
  )

  if (data_type == "concentration") {
    phase_col <- located$names$phase
    phase_data <- filter_phase(
      experimental, phase_col, datetime_column
    )
    experimental <- phase_data$data
    seconds <- as.numeric(difftime(
      experimental[[datetime_column]], phase_data$origin,
      units = "secs"
    ))
  } else {
    seconds <- suppressWarnings(as.numeric(as.character(
      experimental[[located$names$time_sec]]
    )))
    if (any(!is.finite(seconds))) {
      stop("Rate input contains invalid time-in-seconds values.", call. = FALSE)
    }
    seconds <- seconds - seconds[1]
    loop_column <- located$names$loop
    loop_text <- as.character(experimental[[loop_column]])
    loop_text[!is.na(loop_text) & !nzchar(trimws(loop_text))] <- NA_character_
    loop <- suppressWarnings(as.numeric(loop_text))
    if (any(!is.na(loop_text) & (!is.finite(loop) | loop != floor(loop)))) {
      stop("Rate input contains invalid loop values.", call. = FALSE)
    }
    experimental[[loop_column]] <- loop
  }

  experimental$time_sec <- seconds
  experimental$time_hour <- seconds / 3600
  experimental
}

#' Calculate mean ambient temperature for each row
#'
#' @param data Time-series data frame.
#' @param temperature_columns Character vector of ambient temperature column
#'   names, or `NULL` if none are available.
#' @returns A numeric vector of row-wise mean temperatures.
average_ambient_temperature <- function(data, temperature_columns) {
  if (is.null(temperature_columns) || length(temperature_columns) == 0L) {
    return(rep(NA_real_, nrow(data)))
  }
  if (!all(vapply(data[temperature_columns], is.numeric, logical(1)))) {
    stop("Ambient temperature columns must be numeric.", call. = FALSE)
  }

  avg_temp <- rowMeans(
    data[, temperature_columns, drop = FALSE],
    na.rm = TRUE
  )
  avg_temp[is.nan(avg_temp)] <- NA_real_
  avg_temp
}

#' Build one chamber data frame
#'
#' @param data Experimental time-series data frame.
#' @param metadata_row One-row data frame of formatted chamber metadata.
#' @param located List returned by [locate_columns()] or
#'  [select_chamber_subset()].
#' @param chamber  Named list of measurement-column positions for one chamber.
#' @param avg_temp Numeric vector of mean temperatures, one per data row.
#' @param data_type Character string: `"concentration"` or `"rate"`.
#' @returns A data frame containing the chamber's metadata and measurements.
#'   Rate data include the input loop number as a numeric column.
build_chamber_data_frame <- function(data, metadata_row, located, chamber,
                                     avg_temp, data_type) {
  fields <- if (data_type == "concentration") "o2" else c("mo2", "slope", "r2")
  measurements <- stats::setNames(lapply(fields, function(field) {
    position <- match(chamber[[field]], located$idx[[field]])
    column <- located$names[[field]][position]
    data[[column]]
  }), fields)

  result <- data.frame(
    experiment = metadata_row$experiment,
    chamber = metadata_row$chamber,
    species = metadata_row$species,
    id = metadata_row$id,
    datetime = data[[located$names$datetime]],
    time_sec = data$time_sec,
    time_hour = data$time_hour,
    time = data$time_hour,
    avg_temp = avg_temp
  )

  if (data_type == "concentration") {
    result$phase <- data[[located$names$phase]]
    result$o2 <- measurements$o2
    return(result)
  }

  result$loop <- data[[located$names$loop]]
  result$rate_source <- "rate"
  result$r2 <- measurements$r2
  result$slope <- measurements$slope
  mo2 <- measurements$mo2
  if (!is.numeric(mo2)) {
    stop("MO2 columns must be numeric.", call. = FALSE)
  }

  if (metadata_row$id == "Control") {
    result$raw_mo2_kg_www <- NA_real_
    result$raw_mo2_ch <- mo2
  } else {
    result$raw_mo2_kg_www <- mo2
    result$raw_mo2_ch <- mo2 * metadata_row$www_kg
  }
  result
}

#' Build a chamber list
#'
#' Combines each chamber's metadata and matched measurements with experimental
#' timing and mean ambient temperature.
#'
#' @param data Data frame returned by [extract_experimental_data()].
#' @param metadata Data frame returned by [format_metadata()]
#'   with the same `located` value.
#' @param located List returned by [locate_columns()] or
#'   [select_chamber_subset()].
#' @param data_type Character string: `"concentration"` or `"rate"`, matching
#'   the value used by [locate_columns()].
#' @returns A named list of chamber data frames in measurement-column order.
#' @export
build_chamber_list <- function(data, metadata, located, data_type) {
  data_type <- match.arg(data_type, c("concentration", "rate"))
  fields <- if (data_type == "concentration") {
    "o2"
  } else {
    c("mo2", "slope", "r2")
  }

  if (is.null(located$chambers) ||
    any(!vapply(
      located$chambers, function(chamber) {
        all(fields %in% names(chamber))
      }, logical(1)
    ))) {
    stop("Located columns do not match data_type.", call. = FALSE)
  }

  avg_temp <- average_ambient_temperature(
    data, located$names$temp
  )

  chambers <- lapply(seq_along(located$chambers), function(i) {
    build_chamber_data_frame(
      data,
      metadata[i, , drop = FALSE],
      located,
      located$chambers[[i]],
      avg_temp,
      data_type
    )
  })

  names(chambers) <- paste0("CH", as.integer(names(located$chambers)))
  chambers
}
