#' Validate quality-control inputs
#'
#' @param chambers Named list of chamber data frames from preparation or
#'   regression.
#' @param metadata Data frame returned by `extract$format_metadata()`.
#' @param r2_threshold Numeric threshold between 0 and 1, inclusive.
#' @returns Invisibly returns `NULL` when validation succeeds; otherwise errors.
validate_quality_inputs <- function(chambers, metadata, r2_threshold) {
  if (!is.numeric(r2_threshold) || length(r2_threshold) != 1L ||
      is.na(r2_threshold) || !is.finite(r2_threshold) ||
      r2_threshold < 0 || r2_threshold > 1) {
    stop("r2_threshold must be a single finite number between 0 and 1.",
         call. = FALSE)
  }
  required <- c("experiment", "chamber", "species", "id")
  if (!is.data.frame(metadata) || !all(required %in% names(metadata)) ||
      nrow(metadata) == 0L || anyNA(metadata$chamber) ||
      anyNA(metadata$id) || anyDuplicated(metadata$chamber)) {
    stop("Metadata must identify each chamber exactly once.", call. = FALSE)
  }
  expected <- paste0("CH", metadata$chamber)
  if (!is.list(chambers) || length(chambers) != nrow(metadata) ||
      is.null(names(chambers)) || anyDuplicated(names(chambers)) ||
      !setequal(names(chambers), expected)) {
    stop("Chamber list must match metadata chambers.", call. = FALSE)
  }
  for (i in seq_len(nrow(metadata))) {
    chamber <- chambers[[expected[i]]]
    if (!is.data.frame(chamber) ||
        !all(c("chamber", "id", "r2", "raw_mo2_ch") %in% names(chamber)) ||
        !is.numeric(chamber$r2) || !is.numeric(chamber$raw_mo2_ch)) {
      stop("Chamber ", expected[i],
           " must contain chamber, id, and numeric r2 and raw_mo2_ch columns.",
           call. = FALSE)
    }
    if (anyNA(chamber$chamber) || anyNA(chamber$id) ||
        any(chamber$chamber != metadata$chamber[i]) ||
        any(as.character(chamber$id) != as.character(metadata$id[i]))) {
      stop("Chamber ", expected[i], " does not match metadata.", call. = FALSE)
    }
    if (any(!is.finite(chamber$r2) & !is.na(chamber$r2))) {
      stop("Chamber ", expected[i], " contains non-finite R2 values.",
           call. = FALSE)
    }
    if (any(!is.finite(chamber$raw_mo2_ch) & !is.na(chamber$raw_mo2_ch))) {
      stop("Chamber ", expected[i], " contains non-finite MO2 values.",
           call. = FALSE)
    }
  }
  invisible(NULL)
}

#' Flag R2 quality
#'
#' Labels each observation as `"pass"`, `"low_r2"`, or `"missing_r2"`.
#' A value equal to the threshold passes.
#'
#' @param chambers Named list of validated chamber data frames.
#' @param r2_threshold Numeric threshold between 0 and 1, inclusive.
#' @returns A named list of chamber data frames with an `r2_quality` column.
flag_r2_quality <- function(chambers, r2_threshold) {
  lapply(chambers, function(chamber) {
    chamber$r2_quality <- ifelse(
      is.na(chamber$r2), "missing_r2",
      ifelse(chamber$r2 < r2_threshold, "low_r2", "pass")
    )
    chamber$negative_mo2 <- ifelse(is.na(chamber$raw_mo2_ch), NA,
                                   chamber$raw_mo2_ch < 0)
    chamber
  })
}

#' Summarise R2 quality
#'
#' @param chambers Named list of chamber data frames from [flag_r2_quality()].
#' @param metadata Data frame returned by `extract$format_metadata()`.
#' @returns A data frame of pass/low/missing R2 counts, negative/missing MO2
#'   counts and percentages by chamber. Empty chambers have `NA` percentages.
summarise_r2_quality <- function(chambers, metadata) {
  summaries <- lapply(seq_len(nrow(metadata)), function(i) {
    chamber <- chambers[[paste0("CH", metadata$chamber[i])]]
    n_raw <- nrow(chamber)
    n_low <- sum(chamber$r2_quality == "low_r2")
    data.frame(
      experiment = metadata$experiment[i],
      chamber = metadata$chamber[i],
      species = metadata$species[i],
      id = metadata$id[i],
      n_raw = n_raw,
      n_pass_r2 = sum(chamber$r2_quality == "pass"),
      n_low_r2 = n_low,
      n_missing_r2 = sum(chamber$r2_quality == "missing_r2"),
      n_negative_mo2 = sum(chamber$negative_mo2, na.rm = TRUE),
      n_missing_mo2 = sum(is.na(chamber$negative_mo2)),
      perc_pass_r2 = if (n_raw == 0L) NA_real_ else
        round(100 * sum(chamber$r2_quality == "pass") / n_raw, 2),
      perc_low_r2 = if (n_raw == 0L) NA_real_ else round(100 * n_low / n_raw, 2)
    )
  })
  dplyr::bind_rows(summaries)
}

#' Filter passing R2 observations
#'
#' @param chambers Named list of chamber data frames from [flag_r2_quality()].
#' @returns A named list containing only observations that pass the R2 threshold.
filter_r2_quality <- function(chambers) {
  lapply(chambers, function(chamber) {
    chamber[chamber$r2_quality == "pass", , drop = FALSE]
  })
}

#' Process R2 quality control
#'
#' Checks both experimental and control chambers. Retains all observations with
#' quality flags and returns the passing observations separately. This does not
#' filter negative MO2 or perform background correction.
#'
#' @param chambers Named list of rate chambers from `pipeline$prepare_data()`
#'   or `chamber_list` from `regress$process_regressions()`.
#' @param metadata Data frame from `pipeline$prepare_data()` for the same
#'   chambers.
#' @param r2_threshold Numeric threshold between 0 and 1, inclusive; defaults
#'   to 0.9.
#' @returns A list containing flagged `chamber_list`, passing
#'   `filtered_chambers`, per-chamber `summary`, and `r2_threshold`. Errors
#'   for invalid thresholds, mismatched chambers, or invalid R2 values.
#' @export
process_quality_control <- function(chambers, metadata, r2_threshold = 0.9) {
  validate_quality_inputs(chambers, metadata, r2_threshold)
  flagged <- flag_r2_quality(chambers, r2_threshold)
  list(
    chamber_list = flagged,
    filtered_chambers = filter_r2_quality(flagged),
    summary = summarise_r2_quality(flagged, metadata),
    r2_threshold = r2_threshold
  )
}
