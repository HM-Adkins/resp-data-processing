#' Filter measurement phases
#'
#' Collects M-phase oxygen measurements from the chamber list. Phase labels
#' are normalized; invalid observations are retained for loss reporting.
#'
#' @param chambers A list of concentration data frames from
#'   `extract$build_chamber_list()`.
#' @returns A data frame of measurement-phase observations. Returns an error
#'   if O2 or time columns are not numeric, or if no measurement phases exist.
#' @export
filter_measure_phases <- function(chambers) {
  points <- dplyr::bind_rows(lapply(chambers, function(chamber_data) {
    if (!all(vapply(
      chamber_data[c("o2", "time_sec", "time_hour")],
      is.numeric, logical(1)
    ))) {
      stop("O2 and time columns must be numeric.", call. = FALSE)
    }

    dplyr::transmute(
      chamber_data,
      chamber = .data$chamber,
      phase = toupper(trimws(as.character(.data$phase))),
      time_sec = .data$time_sec,
      time_hour = .data$time_hour,
      o2 = .data$o2
    )
  }))

  points <- dplyr::filter(points, grepl("^M[0-9]+$", .data$phase))
  if (nrow(points) == 0) {
    stop("No measurement phases found.", call. = FALSE)
  }
  points
}

#' Report observations excluded from regression
#'
#' @param points A data frame returned by [filter_measure_phases()].
#' @param bin_size Numeric (positive whole number), or `NULL` for unbinned data.
#' @returns Invisibly returns `NULL`; warns when observations are excluded.
warn_regression_losses <- function(points, bin_size) {
  losses <- points |>
    dplyr::group_by(.data$chamber, .data$phase) |>
    dplyr::summarise(
      excluded = sum(
        !is.finite(.data$o2) |
          !is.finite(.data$time_sec) |
          !is.finite(.data$time_hour)
      ),
      valid = dplyr::n() - .data$excluded,
      .groups = "drop"
    ) |>
    dplyr::mutate(
      discarded = if (is.null(bin_size)) 0 else .data$valid %% bin_size
    ) |>
    dplyr::filter(.data$excluded > 0 | .data$discarded > 0)

  if (nrow(losses) > 0) {
    details <- paste0(
      "chamber ", losses$chamber, " phase ", losses$phase, ": ",
      losses$excluded, " invalid observation(s), ",
      losses$discarded, " observation(s) in incomplete bins"
    )
    warning(
      if (is.null(bin_size)) "Unbinned regression: " else
        paste0("Bin size ", bin_size, ": "),
      paste(details, collapse = "; "), call. = FALSE
    )
  }

  invisible(NULL)
}

#' Filter valid regression observations
#'
#' @param points A data frame returned by [filter_measure_phases()].
#' @returns A data frame of finite observations ordered by chamber, phase, and
#'   time.
filter_valid_regression_points <- function(points) {
  points |>
    dplyr::filter(
      is.finite(.data$o2),
      is.finite(.data$time_sec),
      is.finite(.data$time_hour)
    ) |>
    dplyr::arrange(.data$chamber, .data$phase, .data$time_sec)
}

#' Validate a regression bin size
#'
#' @param bin_size Numeric (positive whole number), or `NULL` for unbinned data.
#' @returns Invisibly returns `NULL` or errors if `bin_size` is invalid.
validate_bin_size <- function(bin_size) {
  if (!is.null(bin_size) &&
      (length(bin_size) != 1 || !is.numeric(bin_size) ||
       is.na(bin_size) || !is.finite(bin_size) ||
       bin_size < 1 || bin_size != floor(bin_size))) {
    stop("bin_size must be NULL or a positive whole number.", call. = FALSE)
  }
  invisible(NULL)
}

#' Average complete bins of regression points
#'
#' Excludes invalid observations, orders points by time, and averages complete
#' bins within each chamber and phase. Excluded observations are reported.
#'
#' @param points A data frame returned by [filter_measure_phases()].
#' @param bin_size Numeric (positive whole number) of observations per bin.
#' @returns A data frame of averaged points for complete bins. Returns an error
#'   if `bin_size` is invalid or `NULL`.
#' @export
bin_regression_points <- function(points, bin_size) {
  validate_bin_size(bin_size)
  if (is.null(bin_size)) {
    stop("bin_size must be a positive whole number.", call. = FALSE)
  }
  warn_regression_losses(points, bin_size)
  points <- filter_valid_regression_points(points)
  points |>
    dplyr::group_by(.data$chamber, .data$phase) |>
    dplyr::mutate(bin = (dplyr::row_number() - 1) %/% bin_size + 1) |>
    dplyr::group_by(.data$chamber, .data$phase, .data$bin) |>
    dplyr::filter(dplyr::n() == bin_size) |>
    dplyr::summarise(
      time_sec = mean(.data$time_sec),
      time_hour = mean(.data$time_hour),
      o2 = mean(.data$o2),
      .groups = "drop"
    )
}


#' Mean of finite values
#'
#' @param x Numeric vector.
#' @returns Numeric scalar; `NA_real_` when no value is finite.
finite_mean <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0) NA_real_ else mean(x)
}

#' Fit oxygen against time
#'
#' @param o2 Numeric vector of oxygen values.
#' @param time_hour Numeric vector of times in hours.
#' @returns A list with `r2` and `slope_per_hr`; both are `NA_real_` unless
#'   there are at least three points and two distinct times.
fit_regression <- function(o2, time_hour) {
  if (length(o2) < 3 || dplyr::n_distinct(time_hour) < 2) {
    return(list(r2 = NA_real_, slope_per_hr = NA_real_))
  }
  fit <- stats::lm(o2 ~ time_hour)
  list(
    r2 = summary(fit)$r.squared,
    slope_per_hr = stats::coef(fit)[[2]]
  )
}

#' Summarise regression points
#'
#' Calculates regression statistics for each chamber and M phase. Phases
#' without usable points are retained with `n_points = 0` and missing
#' statistics.
#'
#' @param points A data frame of valid, ordered regression points, optionally
#'   averaged by [bin_regression_points()].
#' @param chambers A list of concentration data frames used to prepare `points`.
#' @returns A data frame of chamber-phase regression statistics.
#' @export
summarise_regression_points <- function(points, chambers) {
  phase_means <- dplyr::bind_rows(chambers) |>
    dplyr::mutate(phase = toupper(trimws(as.character(.data$phase)))) |>
    dplyr::filter(grepl("^M[0-9]+$", .data$phase)) |>
    dplyr::group_by(.data$chamber, .data$phase) |>
    dplyr::summarise(
      time = finite_mean(.data$time_hour),
      avg_temp = finite_mean(.data$avg_temp),
      .groups = "drop"
    )

  stats <- points |>
    dplyr::group_by(.data$chamber, .data$phase) |>
    dplyr::summarise(
      n_points = dplyr::n(),
      start_time_sec = dplyr::first(.data$time_sec),
      end_time_sec = dplyr::last(.data$time_sec),
      start_time_hr = dplyr::first(.data$time_hour),
      end_time_hr = dplyr::last(.data$time_hour),
      fit = list(fit_regression(.data$o2, .data$time_hour)),
      mean_o2 = mean(.data$o2),
      first_o2 = dplyr::first(.data$o2),
      last_o2 = dplyr::last(.data$o2),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      r2 = vapply(.data$fit, `[[`, numeric(1), "r2"),
      slope_per_hr = vapply(.data$fit, `[[`, numeric(1), "slope_per_hr"),
      fit = NULL
    )

  phase_means |>
    dplyr::left_join(stats, by = c("chamber", "phase")) |>
    dplyr::mutate(
      n_points = dplyr::coalesce(.data$n_points, 0L),
      loop = as.integer(sub("^M", "", .data$phase))
    ) |>
    dplyr::arrange(.data$loop, .data$chamber) |>
    dplyr::select(-"loop")
}


#' Add oxygen consumption rates
#'
#' Uses regression slopes and chamber metadata to calculate oxygen consumption.
#' Experimental chambers use respiration volume and whole wet weight; controls
#' use chamber volume and retain a per-chamber rate. The measurements needed
#' for each chamber must be present and positive.
#'
#' @param measure_stats A data frame returned by
#'   [summarise_regression_points()].
#' @param metadata A data frame returned by `extract$format_metadata()` for the
#'   same chambers.
#' @returns Regression statistics with `phase`, `loop`, and MO2 columns.
#'   Returns an error if a chamber has missing or invalid weight or volume
#'   metadata, or if metadata is missing for a chamber or has duplicate
#'   chambers.
#' @export
add_mo2 <- function(measure_stats, metadata) {
  if (anyDuplicated(metadata$chamber)) {
    stop("Metadata contains duplicate chambers.", call. = FALSE)
  }

  missing <- setdiff(unique(measure_stats$chamber), metadata$chamber)
  if (length(missing) > 0) {
    stop(
      "Missing metadata for chamber(s): ", paste(missing, collapse = ", "),
      call. = FALSE
    )
  }

  metadata <- dplyr::select(
    metadata,
    .data$chamber, .data$id, .data$www_kg,
    .data$resp_vol_ml, .data$ch_vol_ml
  )

  result <- dplyr::left_join(measure_stats, metadata, by = "chamber")
  control <- result$id == "Control"

  if (anyNA(control) ||
      any(!control & (!is.finite(result$www_kg) | result$www_kg <= 0)) ||
      any(!control & (!is.finite(result$resp_vol_ml) | result$resp_vol_ml <= 0)) ||
      any(control & (!is.finite(result$ch_vol_ml) | result$ch_vol_ml <= 0))) {
    stop("Missing or invalid weight or volume in chamber metadata.",
         call. = FALSE)
  }

  result |>
    dplyr::mutate(
      loop = as.integer(sub("^M", "", .data$phase)),
      phase = "M",
      raw_mo2_kg_www = ifelse(
        control, NA_real_,
        -.data$slope_per_hr * (.data$resp_vol_ml / 1000) / .data$www_kg
      ),
      raw_mo2_ch = ifelse(
        control,
        abs(.data$slope_per_hr * .data$ch_vol_ml / 1000),
        .data$raw_mo2_kg_www * .data$www_kg
      )
    ) |>
    dplyr::relocate(.data$phase, .data$loop)
}


#' Build a regression chamber list
#'
#' Organizes regression results into one data frame per chamber for subsequent
#' correction and filtering steps.
#'
#' @param measure_stats A data frame returned by [add_mo2()].
#' @param metadata A data frame returned by `extract$format_metadata()` for the
#'   same chambers.
#' @returns A named list of chamber regression data frames.
#' @export
build_regression_chamber_list <- function(measure_stats, metadata) {
  chambers <- lapply(seq_len(nrow(metadata)), function(i) {
    meta <- metadata[i, , drop = FALSE]

    measure_stats |>
      dplyr::filter(.data$chamber == meta$chamber) |>
      dplyr::transmute(
        experiment = meta$experiment,
        chamber = .data$chamber,
        species = meta$species,
        id = meta$id,
        time = .data$time,
        avg_temp = .data$avg_temp,
        r2 = .data$r2,
        slope = .data$slope_per_hr,
        raw_mo2_kg_www = .data$raw_mo2_kg_www,
        raw_mo2_ch = .data$raw_mo2_ch
      )
  })

  names(chambers) <- paste0("CH", metadata$chamber)
  chambers
}


#' Process concentration regressions
#'
#' Prepares points, calculates regression statistics and MO2, and builds the
#' chamber list used by subsequent pipeline steps.
#'
#' @param chambers A list of concentration data frames from
#'   `extract$build_chamber_list()`.
#' @param metadata A data frame returned by `extract$format_metadata()` for the
#'   same chambers.
#' @param bin_size Numeric (positive whole number) of observations per bin, or
#'   `NULL` for unbinned data.
#' @returns A list containing `regression_points`, `measure_stats`,
#'   `chamber_list`, and `bin_size`. Returns an error under the same conditions
#'   as [filter_measure_phases()], [bin_regression_points()], and [add_mo2()].
#'   Invalid observations and observations in incomplete bins are excluded
#'   with a warning.
#' @export
process_regressions <- function(chambers, metadata, bin_size = NULL) {
  validate_bin_size(bin_size)
  points <- filter_measure_phases(chambers)
  if (is.null(bin_size)) {
    warn_regression_losses(points, NULL)
    points <- filter_valid_regression_points(points)
  } else {
    points <- bin_regression_points(points, bin_size)
  }
  stats <- summarise_regression_points(points, chambers)
  stats <- add_mo2(stats, metadata)

  list(
    regression_points = points,
    measure_stats = stats,
    chamber_list = build_regression_chamber_list(stats, metadata),
    bin_size = bin_size
  )
}


#' Compare regression bin sizes
#'
#' Runs unbinned regressions and regressions for each requested bin size.
#'
#' @param chambers A list of concentration data frames from
#'   `extract$build_chamber_list()`.
#' @param metadata A data frame returned by `extract$format_metadata()` for the
#'   same chambers.
#' @param bin_sizes Numeric vector (unique positive whole numbers) of bin sizes.
#' @returns A list containing full `variants` and a `comparison` data frame.
#'   Returns an error if `bin_sizes` is invalid.
#' @export
compare_regressions <- function(chambers, metadata, bin_sizes) {
  if (!is.numeric(bin_sizes) || length(bin_sizes) == 0 ||
      anyNA(bin_sizes) || any(!is.finite(bin_sizes)) ||
      any(bin_sizes < 1 | bin_sizes != floor(bin_sizes)) ||
      anyDuplicated(bin_sizes)) {
    stop("bin_sizes must contain unique positive whole numbers.",
         call. = FALSE)
  }

  sizes <- c(list(NULL), as.list(bin_sizes))
  labels <- c("unbinned", paste0("bin_", bin_sizes))

  variants <- stats::setNames(lapply(sizes, function(size) {
    process_regressions(chambers, metadata, bin_size = size)
  }), labels)

  comparison <- dplyr::bind_rows(lapply(seq_along(variants), function(i) {
    stats <- variants[[i]]$measure_stats

    dplyr::transmute(
      stats,
      variant = labels[i],
      bin_size = if (is.null(sizes[[i]])) NA_integer_ else sizes[[i]],
      chamber = .data$chamber,
      phase = paste0(.data$phase, .data$loop),
      n_points = .data$n_points,
      slope_per_hr = .data$slope_per_hr,
      r2 = .data$r2
    )
  }))

  list(variants = variants, comparison = comparison)
}