#' Locate data columns
#'
#' Identifies input columns for the metadata, timing, phase, temperature, and
#' chamber-specific measurement fields recognized by the pipeline. Rate
#' measurement columns must identify the same chambers in the same order.
#'
#' @param data A data frame whose column names will be searched.
#' @param data_type Either `"concentration"` or `"rate"`. `"concentration"`
#'   for oxygen concentration observations or `"rate"` for respiration rate
#'   data. Determines which columns are required.
#' @returns A list with `idx` and `names` for each located field, and
#'   `chambers`, a list keyed by chamber number. Each chamber contains the
#'   positions of its measurement columns in the original `data`. Chambers
#'   retain the order of the O2 or MO2 columns.
#' @export
locate_columns <- function(data, data_type = c("concentration", "rate")) {
  data_type <- match.arg(data_type)
  patterns <- list(
    chamber = "^chamber$|^parameter.*chamber|^parameter.*channel",
    chamber_notes = "note",
    www_g = "^(?!.*tissue)(?:(?=.*wet)(?=.*weight)|.*www)",
    tww_g = "wet.*tissue|tww|wtw",
    resp_vol_ml = "resp.*vol",
    ch_vol_ml = "chamber.*vol",
    datetime = "date.*time",
    time_sec = "time.*sec",
    phase = "^phase$",
    temp = "^amb[.\\s]+temp[.\\s]+n[^a-z0-9]*[12][.\\s]+(?:avg[.\\s]+temp[.\\s]+)?[^a-z0-9]*c[^a-z0-9]*$",
    o2 = "ch[.\\s]*\\d+[.\\s]+o2.*mgo2",
    mo2 = "ch.*mo2",
    slope = "ch.*slope",
    r2 = "ch.*r.*2"
  )

  result <- list(idx = list(), names = list())

  for (nm in names(patterns)) {
    matches <- grep(
      patterns[[nm]], names(data),
      ignore.case = TRUE, perl = TRUE
    )

  if (nm %in% names(patterns)[1:9] && length(matches) > 1) {
      stop(
        "Multiple columns matched ", nm, ": ",
        paste(names(data)[matches], collapse = ", "),
        call. = FALSE
      )
    }

    if (length(matches) == 0) next
    result$idx[[nm]] <- matches
    result$names[[nm]] <- names(data)[matches]
  }

  validate_required_columns(result, data_type)
  fields <- if (data_type == "concentration") "o2" else c("mo2", "slope", "r2")
  extracted_chambers <- setNames(lapply(fields, function(field) {
    extract_chamber_numbers(result$names[[field]])
  }), fields)
  for (field in fields) {
    numbers <- extracted_chambers[[field]]
    if (anyNA(numbers) || anyDuplicated(numbers)) {
      stop("Invalid or duplicate chamber numbers in ", field, " columns.",
           call. = FALSE)
    }
  }
  if (data_type == "rate") {
    validate_column_order(extracted_chambers)
  }

  result$chambers <- setNames(lapply(seq_along(extracted_chambers[[1]]), function(i) {
    setNames(lapply(fields, function(field) result$idx[[field]][i]), fields)
  }), as.character(extracted_chambers[[1]]))
  result
}

#' Extract chamber numbers from measurement column names
extract_chamber_numbers <- function(column_names) {
  suppressWarnings(as.integer(stringr::str_match(
    column_names,
    stringr::regex("ch[.\\s]*(\\d+)", ignore_case = TRUE)
  )[, 2]))
}

#' Validate required columns are present
#'
#' Checks for required fields. Oxygen concentration input requires `chamber`,
#' `chamber_notes`, `www_g`, `tww_g`, `resp_vol_ml`, `ch_vol_ml`, `datetime`,
#' `phase`, and `o2`. Rate input requires `chamber`, `chamber_notes`, `www_g`,
#' `tww_g`, `resp_vol_ml`, `ch_vol_ml`, `datetime`, `time_sec`, `mo2`,
#' `slope`, and `r2`.
#'
#' @param col_info A list returned by [locate_columns()].
#' @param data_type Either `"concentration"` or `"rate"`. `"concentration"`
#'   for oxygen concentration observations or `"rate"` for respiration rate
#'   data. Determines which columns are required.
#' @returns Invisibly returns `NULL` when validation succeeds. Otherwise,
#'   gives an error.
validate_required_columns <- function(col_info, data_type) {
  common <- c(
    "chamber", "chamber_notes", "www_g", "tww_g",
    "resp_vol_ml", "ch_vol_ml", "datetime"
  )

  required <- c(
    common,
    switch(
      data_type,
      concentration = c("phase", "o2"),
      rate = c("time_sec", "mo2", "slope", "r2")
    )
  )

  missing <- setdiff(required, names(col_info$idx))
  if (length(missing) > 0) {
    stop("Missing required columns: ", paste(missing, collapse = ", "),
         call. = FALSE)
  }

  invisible(NULL)
}

#' Validate rate measurement chamber order
#'
#' @param extracted_chambers Named list of chamber-number vectors, one per field.
#' @returns Invisibly returns `NULL` when validation succeeds; otherwise errors.
validate_column_order <- function(extracted_chambers) {
  if (any(!vapply(extracted_chambers, function(numbers) {
    identical(numbers, extracted_chambers[[1]])
  }, logical(1)))) {
    stop("Measurement columns have inconsistent chamber order.", call. = FALSE)
  }
  invisible(NULL)
}

#' Select a subset of chambers
#'
#' Use only when analyzing fewer than all available chambers. Selected
#' measurement columns retain their original order.
#'
#' @param col_info A list returned by [locate_columns()].
#' @param data_type Either `"concentration"` or `"rate"`. `"concentration"`
#'   for oxygen concentration observations or `"rate"` for respiration rate
#'   data. Determines which columns are required.
#' @param chamber_numbers Chamber numbers to include.
#' @returns A list containing `col_info`, selected `chamber_numbers`, and
#'   selected measurement `columns`.
#' @export
select_chamber_subset <- function(col_info, data_type, chamber_numbers) {
  data_type <- match.arg(data_type, c("concentration", "rate"))
  fields <- switch(
    data_type,
    concentration = "o2",
    rate = c("mo2", "slope", "r2")
  )

  chambers <- col_info$chambers
  if (is.null(chambers) || any(!vapply(chambers, function(chamber) {
    all(fields %in% names(chamber))
  }, logical(1)))) {
    stop("Located columns do not match data_type.", call. = FALSE)
  }
  missing <- setdiff(as.character(chamber_numbers), names(chambers))
  if (length(missing) > 0L) {
    stop("Missing measurement columns for chambers: ",
         paste(missing, collapse = ", "), call. = FALSE)
  }
  chambers <- chambers[names(chambers) %in% as.character(chamber_numbers)]
  columns <- lapply(fields, function(field) {
    positions <- vapply(chambers, `[[`, integer(1), field)
    col_info$names[[field]][match(positions, col_info$idx[[field]])]
  })

  list(
    col_info = col_info,
    chamber_numbers = as.integer(names(chambers)),
    columns = setNames(columns, fields)
  )
}