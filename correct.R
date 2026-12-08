#' Select rate sources chamber by chamber
#'
#' Replace selected prepared rate chambers with regression chamber data. The
#' replacement must describe the same experiment, chamber, species and ID.
#' @param chambers Named list of prepared rate chambers.
#' @param replacements Named list of replacement regression chamber data frames.
#' @param metadata Metadata for the experiment.
#' @returns A chamber list with the selected replacements.
#' @export
select_rate_sources <- function(chambers, replacements, metadata) {
  if (!is.data.frame(metadata) ||
      !all(c("experiment", "chamber", "species", "id") %in% names(metadata)) ||
      nrow(metadata) == 0L || anyNA(metadata$chamber) ||
      anyDuplicated(metadata$chamber)) {
    stop("Chambers must match uniquely identified metadata.", call. = FALSE)
  }
  expected <- paste0("CH", metadata$chamber)
  if (!is.list(chambers) || is.null(names(chambers)) ||
      anyDuplicated(names(chambers)) || !setequal(names(chambers), expected)) {
    stop("Chambers must match uniquely identified metadata.", call. = FALSE)
  }
  if (!is.list(replacements) ||
      (length(replacements) > 0L && (is.null(names(replacements)) ||
       anyDuplicated(names(replacements)) ||
       !all(names(replacements) %in% expected)))) {
    stop("Replacements must be named by existing chamber.", call. = FALSE)
  }
  for (name in names(replacements)) {
    data <- replacements[[name]]
    meta <- metadata[match(name, expected), , drop = FALSE]
    fields <- c("experiment", "chamber", "species", "id", "loop", "time",
                "r2", "slope", "raw_mo2_ch", "raw_mo2_kg_www")
    if (!is.data.frame(data) || nrow(data) == 0L ||
        !all(fields %in% names(data))) {
      stop("Invalid replacement for ", name, ".", call. = FALSE)
    }
    if (!is.numeric(data$loop) || any(!is.finite(data$loop)) ||
        any(data$loop != floor(data$loop)) || anyDuplicated(data$loop)) {
      stop("Replacement ", name, " must have unique integer loops.",
           call. = FALSE)
    }
    if (!"rate_source" %in% names(data) ||
        any(data$rate_source != "regression", na.rm = TRUE)) {
      stop("Replacement ", name, " must be regression-derived.", call. = FALSE)
    }
    for (field in c("experiment", "chamber", "species", "id")) {
      if (anyNA(data[[field]]) || is.na(meta[[field]]) ||
          any(as.character(data[[field]]) != as.character(meta[[field]]))) {
        stop("Replacement ", name, " does not match metadata: ", field,
             ".", call. = FALSE)
      }
    }
    chambers[[name]] <- data
  }
  chambers
}

#' Analyze control chamber slopes using the legacy procedure
#'
#' This optional, explicit step is intended for regression-derived controls.
#' Low-quality slopes are set to zero for the legacy mean. With fewer than
#' `min_good` qualifying slopes the background is zero. Otherwise a linear
#' slope-versus-time fit is used when its R2 reaches `model_r2`; predictions
#' outside the qualifying time range are zero.
#' @param chambers Named list of selected control chamber data frames.
#' @param metadata Experiment metadata including chamber volume.
#' @param r2_threshold Minimum qualifying R2 (strictly greater).
#' @param min_good Minimum qualifying slopes for the model.
#' @param model_r2 Minimum R2 for using the time regression.
#' @returns A list with control `data` and per-control `summary`.
#' @export
analyze_control_chambers <- function(chambers, metadata, r2_threshold = 0.85,
                                     min_good = 3, model_r2 = 0.6) {
  if (!is.numeric(r2_threshold) || length(r2_threshold) != 1L ||
      !is.finite(r2_threshold) || r2_threshold < 0 || r2_threshold > 1 ||
      !is.numeric(model_r2) || length(model_r2) != 1L ||
      !is.finite(model_r2) || model_r2 < 0 || model_r2 > 1 ||
      !is.numeric(min_good) || length(min_good) != 1L ||
      !is.finite(min_good) || min_good < 3 || min_good != floor(min_good)) {
    stop("Invalid control analysis thresholds.", call. = FALSE)
  }
  if (!is.data.frame(metadata) ||
      !all(c("experiment", "chamber", "id", "ch_vol_ml") %in% names(metadata)) ||
      anyNA(metadata$chamber) || anyDuplicated(metadata$chamber) ||
      !is.list(chambers) || length(chambers) == 0L || is.null(names(chambers)) ||
      anyDuplicated(names(chambers))) {
    stop("Control chambers and metadata must be uniquely identified.", call. = FALSE)
  }
  data <- vector("list", length(chambers))
  summaries <- vector("list", length(chambers))
  for (i in seq_along(chambers)) {
    name <- names(chambers)[i]
    x <- chambers[[i]]
    idx <- match(name, paste0("CH", metadata$chamber))
    if (is.na(idx) || is.na(metadata$id[idx]) || metadata$id[idx] != "Control" ||
        !is.numeric(metadata$ch_vol_ml) ||
        !is.finite(metadata$ch_vol_ml[idx]) || metadata$ch_vol_ml[idx] <= 0 ||
        !is.data.frame(x) || nrow(x) == 0L ||
        !all(c("experiment", "chamber", "id", "loop", "time", "r2", "slope",
               "raw_mo2_ch") %in% names(x))) {
      stop("Invalid control chamber or volume for ", name, ".", call. = FALSE)
    }
    if ("rate_source" %in% names(x) &&
        any(x$rate_source != "regression", na.rm = TRUE)) {
      stop("Control analysis is only for regression-derived data: ", name, ".",
           call. = FALSE)
    }
    if (anyNA(x$experiment) ||
        any(as.character(x$experiment) != as.character(metadata$experiment[idx])) ||
        anyNA(x$chamber) || any(x$chamber != metadata$chamber[idx]) ||
        anyNA(x$id) || any(x$id != "Control") ||
        !is.numeric(x$loop) || any(!is.finite(x$loop)) ||
        any(x$loop != floor(x$loop)) || anyDuplicated(x$loop) ||
        !is.numeric(x$time) || any(!is.finite(x$time)) ||
        !is.numeric(x$r2) || !is.numeric(x$slope) ||
        any(!is.finite(x$r2) & !is.na(x$r2)) ||
        any(!is.finite(x$slope) & !is.na(x$slope))) {
      stop("Invalid control observations for ", name, ".", call. = FALSE)
    }
    good <- !is.na(x$r2) & x$r2 > r2_threshold & !is.na(x$slope)
    n_good <- sum(good)
    filtered <- ifelse(good, x$slope, 0)
    method <- "negligible"
    fit_r2 <- intercept <- trend <- p_value <- NA_real_
    adjusted <- rep(0, nrow(x))
    if (n_good >= min_good) {
      if (length(unique(x$time[good])) < 2L) {
        stop("Control ", name, " has fewer than two distinct qualifying times.",
             call. = FALSE)
      }
      fit <- stats::lm(slope ~ time, data = x[good, , drop = FALSE])
      fit_summary <- summary(fit)
      fit_r2 <- fit_summary$r.squared
      intercept <- unname(stats::coef(fit)[1])
      trend <- unname(stats::coef(fit)[2])
      p_value <- fit_summary$coefficients[2, 4]
      if (!is.finite(fit_r2)) {
        stop("Control ", name, " has an undefined regression R2.", call. = FALSE)
      }
      if (fit_r2 < model_r2) {
        method <- "mean"
        adjusted <- rep(mean(filtered), nrow(x))
      } else {
        method <- "regression"
        adjusted <- as.numeric(stats::predict(fit, newdata = x))
        limits <- range(x$time[good])
        adjusted[x$time < limits[1] | x$time > limits[2]] <- 0
      }
    }
    x$slope_filtered <- filtered
    x$slope_corrected <- adjusted
    x$corrected_mo2_ch <- abs(adjusted * metadata$ch_vol_ml[idx] / 1000)
    data[[i]] <- x
    summaries[[i]] <- data.frame(
      experiment = metadata$experiment[idx], chamber = metadata$chamber[idx],
      method = method, n_good = n_good, intercept = intercept, slope = trend,
      r2 = fit_r2, p_value = p_value
    )
  }
  names(data) <- names(chambers)
  list(data = data, summary = dplyr::bind_rows(summaries),
       r2_threshold = r2_threshold, min_good = min_good, model_r2 = model_r2)
}

#' Correct experimental rates using matched control loops
#'
#' Original control rates are used directly unless an explicit control analysis
#' supplies replacements. With trough correction, chambers 1-4 and 5-8 form
#' separate troughs, each with exactly one control. Otherwise all controls are
#' averaged per loop. No rows are removed.
#' @param chambers Named list of selected rate chambers.
#' @param metadata Experiment metadata including whole wet weight.
#' @param control_analysis Optional result of [analyze_control_chambers()].
#' @param by_trough Whether to use one control in each trough.
#' @returns A named list of corrected experimental chamber data frames.
#' @export
correct_background <- function(chambers, metadata, control_analysis = NULL,
                               by_trough = FALSE) {
  if (!is.logical(by_trough) || length(by_trough) != 1L || is.na(by_trough)) {
    stop("by_trough must be TRUE or FALSE.", call. = FALSE)
  }
  chambers <- select_rate_sources(chambers, list(), metadata)
  if (!all(c("www_kg") %in% names(metadata)) || anyNA(metadata$id) ||
      anyNA(metadata$experiment) || length(unique(metadata$experiment)) != 1L) {
    stop("Metadata must contain one experiment, IDs and weights.", call. = FALSE)
  }
  controls <- metadata[metadata$id == "Control", , drop = FALSE]
  experimental <- metadata[metadata$id != "Control", , drop = FALSE]
  if (nrow(controls) == 0L || nrow(experimental) == 0L) {
    stop("Correction requires control and experimental chambers.", call. = FALSE)
  }
  if (by_trough && (any(!metadata$chamber %in% 1:8))) {
    stop("Trough correction supports chambers 1-8 only.", call. = FALSE)
  }
  analysis_data <- if (is.null(control_analysis)) list() else control_analysis$data
  control_names <- paste0("CH", controls$chamber)
  if (!is.list(analysis_data) ||
      (length(analysis_data) > 0L && (is.null(names(analysis_data)) ||
       anyDuplicated(names(analysis_data)) ||
       !all(names(analysis_data) %in% control_names)))) {
    stop("Control analysis must identify selected control chambers.", call. = FALSE)
  }
  validate_rows <- function(x, meta, name, value) {
    if (!is.data.frame(x) ||
        !all(c("experiment", "chamber", "id", "loop", value) %in% names(x)) ||
        anyNA(x$experiment) ||
        any(as.character(x$experiment) != as.character(meta$experiment)) ||
        anyNA(x$chamber) || any(x$chamber != meta$chamber) ||
        anyNA(x$id) || any(as.character(x$id) != as.character(meta$id)) ||
        !is.numeric(x$loop) || any(!is.finite(x$loop)) ||
        any(x$loop != floor(x$loop)) || anyDuplicated(x$loop) ||
        !is.numeric(x[[value]]) ||
        any(!is.finite(x[[value]]) & !is.na(x[[value]]))) {
      stop("Invalid chamber, loop or MO2 values for ", name, ".", call. = FALSE)
    }
  }
  for (i in seq_len(nrow(controls))) {
    name <- control_names[i]
    validate_rows(chambers[[name]], controls[i, ], name, "raw_mo2_ch")
    if ("rate_source" %in% names(chambers[[name]]) &&
        any(chambers[[name]]$rate_source == "regression", na.rm = TRUE) &&
        !(name %in% names(analysis_data))) {
      stop("Analyze regression-derived control ", name, " before correction.",
           call. = FALSE)
    }
    if (name %in% names(analysis_data)) {
      validate_rows(analysis_data[[name]], controls[i, ], name, "corrected_mo2_ch")
      if (!setequal(analysis_data[[name]]$loop, chambers[[name]]$loop)) {
        stop("Control analysis loops do not match selected ", name, ".", call. = FALSE)
      }
      positions <- match(chambers[[name]]$loop, analysis_data[[name]]$loop)
      for (field in c("r2", "slope", "raw_mo2_ch")) {
        if (!field %in% names(analysis_data[[name]]) ||
            !isTRUE(all.equal(chambers[[name]][[field]],
                              analysis_data[[name]][[field]][positions],
                              check.attributes = FALSE))) {
          stop("Control analysis does not match selected ", name, ".",
               call. = FALSE)
        }
      }
    }
  }
  result <- lapply(seq_len(nrow(experimental)), function(i) {
    meta <- experimental[i, ]
    name <- paste0("CH", meta$chamber)
    x <- chambers[[name]]
    validate_rows(x, meta, name, "raw_mo2_ch")
    if (!is.numeric(metadata$www_kg) || !is.finite(meta$www_kg) ||
        meta$www_kg <= 0) {
      stop("Invalid whole wet weight for ", name, ".", call. = FALSE)
    }
    selected <- if (by_trough) {
      control_names[(controls$chamber <= 4) == (meta$chamber <= 4)]
    } else control_names
    if (length(selected) == 0L || (by_trough && length(selected) != 1L)) {
      stop("Each corrected trough must have exactly one control.", call. = FALSE)
    }
    values <- lapply(selected, function(control_name) {
      analyzed <- control_name %in% names(analysis_data)
      ctrl <- if (analyzed) analysis_data[[control_name]] else chambers[[control_name]]
      value <- if (analyzed) "corrected_mo2_ch" else "raw_mo2_ch"
      positions <- match(x$loop, ctrl$loop)
      if (anyNA(positions)) {
        stop("Missing control loops for ", name, " in ", control_name, ".",
             call. = FALSE)
      }
      ctrl[[value]][positions]
    })
    x$background_mo2_ch <- rowMeans(do.call(cbind, values))
    if (anyNA(x$background_mo2_ch)) {
      stop("Missing control MO2 for one or more loops in ", name, ".",
           call. = FALSE)
    }
    x$corrected_mo2_ch <- x$raw_mo2_ch - x$background_mo2_ch
    x$corrected_mo2_kg_www <- x$corrected_mo2_ch / meta$www_kg
    x$negative_corrected_mo2 <- x$corrected_mo2_ch < 0
    x$control_chambers <- paste(selected, collapse = ",")
    x
  })
  names(result) <- paste0("CH", experimental$chamber)
  result
}

#' Keep only corrected observations passing quality criteria
#' @param chambers Corrected experimental chambers.
#' @param r2_threshold Minimum R2, inclusive.
#' @returns A data frame of rows with finite passing R2 and nonnegative,
#'   finite corrected MO2. Original negative MO2 does not cause exclusion.
#' @export
clean_corrected_data <- function(chambers, r2_threshold = 0.9) {
  if (!is.numeric(r2_threshold) || length(r2_threshold) != 1L ||
      !is.finite(r2_threshold) || r2_threshold < 0 || r2_threshold > 1 ||
      !is.list(chambers) || length(chambers) == 0L) {
    stop("Invalid chambers or r2_threshold.", call. = FALSE)
  }
  for (x in chambers) {
    if (!is.data.frame(x) ||
        !all(c("r2", "corrected_mo2_ch", "corrected_mo2_kg_www") %in% names(x)) ||
        !is.numeric(x$r2) || !is.numeric(x$corrected_mo2_ch) ||
        !is.numeric(x$corrected_mo2_kg_www)) {
      stop("Chambers must contain numeric R2 and corrected MO2.", call. = FALSE)
    }
  }
  data <- dplyr::bind_rows(chambers)
  data[is.finite(data$r2) & data$r2 >= r2_threshold &
         is.finite(data$corrected_mo2_ch) & data$corrected_mo2_ch >= 0 &
         is.finite(data$corrected_mo2_kg_www), , drop = FALSE]
}

#' Summarise corrected experimental rates without removing observations
#' @param chambers Result of [correct_background()].
#' @param r2_threshold Minimum passing R2, inclusive.
#' @returns Per-chamber counts and percentages for R2 and negative corrected MO2.
#' @export
summarise_corrected_data <- function(chambers, r2_threshold = 0.9) {
  if (!is.numeric(r2_threshold) || length(r2_threshold) != 1L ||
      !is.finite(r2_threshold) || r2_threshold < 0 || r2_threshold > 1 ||
      !is.list(chambers) || length(chambers) == 0L || is.null(names(chambers))) {
    stop("Invalid chambers or r2_threshold.", call. = FALSE)
  }
  summaries <- lapply(names(chambers), function(name) {
    x <- chambers[[name]]
    required <- c("experiment", "chamber", "species", "id", "r2",
                  "corrected_mo2_ch")
    if (!is.data.frame(x) || !all(required %in% names(x)) ||
        !is.numeric(x$r2) || !is.numeric(x$corrected_mo2_ch)) {
      stop("Invalid corrected data for ", name, ".", call. = FALSE)
    }
    data.frame(
      experiment = x$experiment[1], chamber = x$chamber[1],
      species = x$species[1], id = x$id[1], n = nrow(x),
      n_pass_r2 = sum(is.finite(x$r2) & x$r2 >= r2_threshold),
      n_low_r2 = sum(is.finite(x$r2) & x$r2 < r2_threshold),
      n_missing_r2 = sum(!is.finite(x$r2)),
      n_negative_mo2 = sum(is.finite(x$corrected_mo2_ch) &
                             x$corrected_mo2_ch < 0),
      n_missing_mo2 = sum(!is.finite(x$corrected_mo2_ch)),
      n_clean = sum(is.finite(x$r2) & x$r2 >= r2_threshold &
                      is.finite(x$corrected_mo2_ch) &
                      x$corrected_mo2_ch >= 0)
    )
  })
  dplyr::bind_rows(summaries)
}