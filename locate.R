#' Locate data columns
#'
#' Identifies input columns for the metadata, timing, phase, temperature, and
#' chamber-specific measurement fields recognized by the pipeline. Oxygen
#' concentration data requires `chamber`, `chamber_notes`, `www_g`, `tww_g`,
#' `resp_vol_ml`, `ch_vol_ml`, `datetime`, `phase`, and `o2`. Respiration rate
#' data requires `chamber`, `chamber_notes`, `www_g`, `tww_g`, `resp_vol_ml`,
#' `ch_vol_ml`, `datetime`, `time_sec`, `loop`, `mo2`, `slope`, and `r2`.
#'
#' @param data A data frame whose column names will be searched.
#' @param data_type Character string: `"concentration"` for oxygen
#'   concentration data or `"rate"` for respiration rate data. Determines
#'   which columns are required.
#' @returns A list with three named components. `idx` maps each located field to
#'   its column position or positions in `data`; `names` maps each field to
#'   the corresponding column name or names. Returns an error if duplicate
#'   metadata columns are located or if duplicates are detected within each
#'   chamber-specific measurement field. Also returns an error if required
#'   columns are missing.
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
    loop = "^loop$",
    temp = "(?x)^amb[.\\s]+temp[.\\s]+n[^a-z0-9]*[12][.\\s]+
      (?:avg[.\\s]+temp[.\\s]+)?[^a-z0-9]*c[^a-z0-9]*$",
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

    if (nm %in% c("chamber", "chamber_notes", "www_g", "tww_g",
                  "resp_vol_ml", "ch_vol_ml", "datetime", "time_sec",
                  "phase", "loop") && length(matches) > 1) {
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

  fields <- if (data_type == "concentration") "o2" else c("mo2", "slope", "r2")
  extracted_chambers <- stats::setNames(lapply(fields, function(field) {
    extract_chamber_numbers(result$names[[field]])
  }), fields)

  validate_required_columns(result, data_type)

  for (field in fields) {
    numbers <- extracted_chambers[[field]]
    if (anyNA(numbers) || anyDuplicated(numbers)) {
      stop("Invalid or duplicate chamber numbers in ", field, " columns.",
        call. = FALSE
      )
    }
  }

  if (data_type == "rate") {
    validate_column_order(extracted_chambers)
  }

  result$chambers <- stats::setNames(lapply(seq_along(
    extracted_chambers[[1]]
  ), function(i) {
    stats::setNames(lapply(
      fields, function(field) result$idx[[field]][i]
    ), fields)
  }), as.character(extracted_chambers[[1]]))
  result
}

#' Extract chamber numbers from measurement column names
#'
#' @param column_names Character vector of measurement column names.
#' @returns An integer vector of chamber numbers in input order. Names without
#'   a valid chamber number produce `NA`.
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
#' `tww_g`, `resp_vol_ml`, `ch_vol_ml`, `datetime`, `time_sec`, `loop`, `mo2`,
#' `slope`, and `r2`.
#'
#' @param col_info List of located column positions and names.
#' @param data_type Character string: `"concentration"` or `"rate"`.
#'   Determines which columns are required.
#' @returns Invisibly returns `NULL` when validation succeeds. Otherwise,
#'   returns an error.
validate_required_columns <- function(col_info, data_type) {
  common <- c(
    "chamber", "chamber_notes", "www_g", "tww_g",
    "resp_vol_ml", "ch_vol_ml", "datetime"
  )

  required <- c(
    common,
    switch(data_type,
      concentration = c("phase", "o2"),
      rate = c("time_sec", "loop", "mo2", "slope", "r2")
    )
  )

  missing <- setdiff(required, names(col_info$idx))
  if (length(missing) > 0) {
    stop("Missing required columns: ", paste(missing, collapse = ", "),
      call. = FALSE
    )
  }

  invisible(NULL)
}

#' Validate that the order of chambers is the same across measurement fields
#' for respiration rate data
#'
#' @param col_info A list returned by [locate_columns()].
#' @param extracted_chambers Named list of integer chamber number vectors for
#'   each field.
#' @returns Invisibly returns `NULL` when validation succeeds; otherwise errors.
validate_column_order <- function(extracted_chambers) {
  for (field in names(extracted_chambers)) {
    numbers <- extracted_chambers[[field]]
    if (anyNA(numbers) || anyDuplicated(numbers)) {
      stop("Invalid or duplicate chamber numbers in ", field, " columns.",
        call. = FALSE
      )
    }
  }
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
#' @param chamber_numbers Numeric or character vector of chamber numbers to
#'   include.
#' @returns The input list with `chambers` restricted to the selected
#'   chambers. `idx` and `names` still describe the original input data.
#' @export
select_chamber_subset <- function(col_info, chamber_numbers) {
  chambers <- col_info$chambers
  missing <- setdiff(as.character(chamber_numbers), names(chambers))
  if (length(missing) > 0) {
    stop(
      "Missing columns for chambers: ",
      paste(missing, collapse = ", "),
      call. = FALSE
    )
  }

  col_info$chambers <- chambers[
    names(chambers) %in% as.character(chamber_numbers)
  ]
  col_info
}
