#' Extract descriptive and time-series data frames
#'
#' Separates descriptive columns from the remaining input columns.
#'
#' @param data Original input data frame.
#' @param located Result of [locate_columns()] or [select_chamber_subset()].
#' @returns A list with `descriptive` and `time_series` data frames. The
#'   descriptive columns are removed from `time_series`.
#' @export
extract_data <- function(data, located) {
  fields <- c(
    "chamber", "chamber_notes", "www_g", "tww_g",
    "resp_vol_ml", "ch_vol_ml"
  )
  col_info <- if (is.null(located$col_info)) located else located$col_info
  columns <- unlist(col_info$names[fields], use.names = FALSE)

  list(
    descriptive = data[, columns, drop = FALSE],
    time_series = data[, !names(data) %in% columns, drop = FALSE]
  )
}

#' Parse species and IDs from chamber notes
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

#' Convert descriptive measurement fields to numeric
convert_descriptive_numeric_fields <- function(data) {
  fields <- c("www_g", "tww_g", "resp_vol_ml", "ch_vol_ml")
  for (field in fields) {
    values <- as.character(data[[field]])
    values[!is.na(values) & !nzchar(trimws(values))] <- NA_character_
    converted <- suppressWarnings(as.numeric(values))
    if (any(!is.na(values) & !is.finite(converted))) {
      stop("Invalid values in ", field, ".", call. = FALSE)
    }
    data[[field]] <- converted
  }
  data
}

#' Format descriptive chamber data
#'
#' Formats chamber metadata. If chambers were selected, returns rows in the
#' selected measurement-column order; otherwise retains metadata row order.
#'
#' @param data Descriptive data frame from [extract_data()].
#' @param located Result of [locate_columns()] or [select_chamber_subset()].
#' @param experiment Experiment identifier.
#' @param id_delimiter Separator between species and ID in chamber notes.
#' @returns A formatted data frame with one row per retained chamber.
#' @export
format_descriptive_data <- function(data, located, experiment,
                                    id_delimiter = "-") {
  fields <- c(
    "chamber", "chamber_notes", "www_g", "tww_g",
    "resp_vol_ml", "ch_vol_ml"
  )
  names(data) <- fields
  notes <- as.character(data$chamber_notes)
  data <- data[!is.na(notes) & nzchar(trimws(notes)), , drop = FALSE]
  if (nrow(data) == 0L) {
    stop("No chamber metadata rows found.", call. = FALSE)
  }

  chamber_text <- as.character(data$chamber)
  chamber <- suppressWarnings(as.integer(
    regmatches(chamber_text, regexpr("[0-9]+", chamber_text))
  ))
  if (anyNA(chamber) || anyDuplicated(chamber)) {
    stop("Metadata must identify each chamber exactly once.", call. = FALSE)
  }

  notes <- parse_chamber_notes(data$chamber_notes, id_delimiter)
  data <- convert_descriptive_numeric_fields(data)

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

  if (is.null(located$col_info)) {
    return(result)
  }

  positions <- match(located$chamber_numbers, result$chamber)
  if (anyNA(positions)) {
    stop(
      "Missing metadata for chamber(s): ",
      paste(located$chamber_numbers[is.na(positions)], collapse = ", "),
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
#' @param located Result of [locate_columns()] or [select_chamber_subset()].
#' @param tz An Olson time-zone name, such as `"UTC"`.
#' @param date_format Format of the input date-time strings, passed to
#'   `as.POSIXct()`.
#' @returns The input data frame with its date-time column parsed as POSIXct.
#' @export
format_time_series <- function(data, located, tz, date_format) {
  col_info <- if (is.null(located$col_info)) located else located$col_info
  column <- col_info$names$datetime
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
filter_time_window <- function(data, datetime_column, start_time, end_time,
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
filter_complete_concentration_phases <- function(data, phase_column,
                                                 datetime_column) {
  phases <- toupper(trimws(as.character(data[[phase_column]])))
  f1_rows <- which(!is.na(phases) & phases == "F1")
  if (length(f1_rows) == 0L) {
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

#' Calculate elapsed seconds from rate input
rate_elapsed_seconds <- function(data, time_column) {
  seconds <- suppressWarnings(as.numeric(as.character(data[[time_column]])))
  if (any(!is.finite(seconds))) {
    stop("Rate input contains invalid time-in-seconds values.", call. = FALSE)
  }
  seconds - seconds[1]
}


#' Extract the experimental time window
#'
#' Selects observations from start through end, inclusive. For concentration
#' data, excludes rows before the first F1 and F/W/M loops with fewer than
#' 300 M-phase observations in the window. F/W phases after the last complete
#' M phase are also excluded. Rate data retain all rows in the window.
#'
#' @param data Data returned by [format_time_series()].
#' @param located Result of [locate_columns()] or [select_chamber_subset()].
#' @param data_type Either `"concentration"` or `"rate"`.
#' @param start_time,end_time Boundaries as `"YYYY-MM-DD HH:MM:SS"` strings.
#' @param tz Olson time-zone name used to interpret the boundaries.
#' @returns Selected rows with `time_sec` and `time_hour` elapsed-time columns.
#' @export
extract_experimental_data <- function(data, located, data_type, start_time,
                                      end_time, tz) {
  data_type <- match.arg(data_type, c("concentration", "rate"))
  col_info <- if (is.null(located$col_info)) located else located$col_info
  datetime_column <- col_info$names$datetime
  experimental <- filter_time_window(
    data, datetime_column, start_time, end_time, tz
  )

  if (data_type == "concentration") {
    phase_col <- col_info$names$phase
    phase_data <- filter_complete_concentration_phases(
      experimental, phase_col, datetime_column
    )
    experimental <- phase_data$data
    seconds <- as.numeric(difftime(
      experimental[[datetime_column]], phase_data$origin, units = "secs"
    ))
  } else {
    seconds <- rate_elapsed_seconds(
      experimental, col_info$names$time_sec
    )
  }

  experimental$time_sec <- seconds
  experimental$time_hour <- seconds / 3600
  experimental
}

#' Match all measurement columns by chamber number
match_all_chamber_columns <- function(col_info, data_type) {
  fields <- if (data_type == "concentration") "o2" else c("mo2", "slope", "r2")
  matched <- lapply(fields, function(field) {
    columns <- col_info$names[[field]]
    if (is.null(columns) || length(columns) == 0L) {
      stop("Missing ", field, " measurement columns.", call. = FALSE)
    }

    matches <- regexec("ch[.\\s]*(\\d+)", columns, ignore.case = TRUE, perl = TRUE)
    numbers <- vapply(regmatches(columns, matches), function(match) {
      if (length(match) < 2L) return(NA_integer_)
      suppressWarnings(as.integer(match[2]))
    }, integer(1))
    if (anyNA(numbers) || anyDuplicated(numbers)) {
      stop("Invalid or duplicate chamber numbers in ", field, " columns.",
           call. = FALSE)
    }
    list(numbers = numbers, columns = columns)
  })

  chamber_numbers <- matched[[1]]$numbers
  columns <- lapply(seq_along(fields), function(i) {
    positions <- match(chamber_numbers, matched[[i]]$numbers)
    if (anyNA(positions) || length(matched[[i]]$numbers) != length(chamber_numbers)) {
      stop("Measurement columns have inconsistent chambers for ", fields[i], ".",
           call. = FALSE)
    }
    matched[[i]]$columns[positions]
  })
  list(
    col_info = col_info,
    chamber_numbers = chamber_numbers,
    columns = setNames(columns, fields)
  )
}

#' Calculate mean ambient temperature for each row
average_ambient_temperature <- function(data, temperature_columns) {
  if (is.null(temperature_columns) || length(temperature_columns) == 0L) {
    return(rep(NA_real_, nrow(data)))
  }
  if (!all(vapply(data[temperature_columns], is.numeric, logical(1)))) {
    stop("Ambient temperature columns must be numeric.", call. = FALSE)
  }

  avg_temp <- rowMeans(
    data[, temperature_columns, drop = FALSE], na.rm = TRUE
  )
  avg_temp[is.nan(avg_temp)] <- NA_real_
  avg_temp
}

#' Build one chamber data frame
build_one_chamber <- function(data, descriptive_row, located, index,
                              avg_temp, data_type) {
  result <- data.frame(
    experiment = descriptive_row$experiment,
    chamber = descriptive_row$chamber,
    species = descriptive_row$species,
    id = descriptive_row$id,
    datetime = data[[located$col_info$names$datetime]],
    time_sec = data$time_sec,
    time_hour = data$time_hour,
    time = data$time_hour,
    avg_temp = avg_temp
  )

  if (data_type == "concentration") {
    result$phase <- data[[located$col_info$names$phase]]
    result$o2 <- data[[located$columns$o2[index]]]
    return(result)
  }

  result$r2 <- data[[located$columns$r2[index]]]
  result$slope <- data[[located$columns$slope[index]]]
  mo2 <- data[[located$columns$mo2[index]]]
  if (!is.numeric(mo2)) {
    stop("MO2 columns must be numeric.", call. = FALSE)
  }

  if (descriptive_row$id == "Control") {
    result$raw_mo2_kg_www <- NA_real_
    result$raw_mo2_ch <- mo2
  } else {
    result$raw_mo2_kg_www <- mo2
    result$raw_mo2_ch <- mo2 * descriptive_row$www_kg
  }
  result
}

#' Build a chamber list
#'
#' Combines each chamber's metadata and matched measurements with experimental
#' timing and mean ambient temperature. Control MO2 is retained per chamber.
#'
#' @param data Data returned by [extract_experimental_data()].
#' @param descriptive_data Data returned by [format_descriptive_data()].
#' @param located Result of [locate_columns()] or [select_chamber_subset()].
#' @param data_type Either `"concentration"` or `"rate"`.
#' @returns A named list of chamber data frames in measurement-column order.
#' @export
build_chamber_list <- function(data, descriptive_data, located, data_type) {
  data_type <- match.arg(data_type, c("concentration", "rate"))
  if (is.null(located$col_info)) {
    located <- match_all_chamber_columns(located, data_type)
  }
  fields <- if (data_type == "concentration") {
    "o2"
  } else {
    c("mo2", "slope", "r2")
  }
  if (!all(fields %in% names(located$columns))) {
    stop("Located columns do not match data_type.", call. = FALSE)
  }

  positions <- match(located$chamber_numbers, descriptive_data$chamber)
  if (anyNA(positions) || anyDuplicated(descriptive_data$chamber)) {
    stop("Descriptive data must contain exactly one row for each chamber.",
         call. = FALSE)
  }

  avg_temp <- average_ambient_temperature(
    data, located$col_info$names$temp
  )

  chambers <- lapply(seq_along(located$chamber_numbers), function(i) {
    build_one_chamber(
      data,
      descriptive_data[positions[i], , drop = FALSE],
      located,
      i,
      avg_temp,
      data_type
    )
  })

  names(chambers) <- paste0("CH", located$chamber_numbers)
  chambers
}