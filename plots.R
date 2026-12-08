#' Draw a plot and optionally save it to PDF
#'
#' @param draw Function that draws a plot.
#' @param output_file Optional character string naming a PDF file.
#' @param width,height Numeric dimensions in inches for the PDF.
#' @returns Invisibly returns `NULL`.
plot_device <- function(draw, output_file = NULL, width = 10, height = 8) {
  if (!is.null(output_file)) {
    if (!is.character(output_file) || length(output_file) != 1L ||
        is.na(output_file) || !nzchar(trimws(output_file))) {
      stop("output_file must be a non-empty character string.", call. = FALSE)
    }
    output_dir <- dirname(output_file)
    if (!dir.exists(output_dir)) {
      dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
      if (!dir.exists(output_dir)) {
        stop("Could not create output directory: ", output_dir, call. = FALSE)
      }
    }
  }
  draw()
  if (!is.null(output_file)) {
    grDevices::pdf(output_file, width = width, height = height)
    device <- grDevices::dev.cur()
    on.exit(grDevices::dev.off(device), add = TRUE)
    draw()
  }
  invisible(NULL)
}

#' Select chambers for plotting
#'
#' @param chambers Named list of chamber data frames.
#' @param metadata Data frame returned by `pipeline$prepare_data()`.
#' @param controls Logical: select control rather than experimental chambers.
#' @returns A named list of selected chamber data frames; errors on mismatches.
select_plot_chambers <- function(chambers, metadata, controls) {
  if (!is.data.frame(metadata) ||
      !all(c("chamber", "id", "species") %in% names(metadata)) ||
      anyNA(metadata$chamber) || anyNA(metadata$id) ||
      anyDuplicated(metadata$chamber)) {
    stop("Metadata must identify each chamber exactly once.", call. = FALSE)
  }
  expected <- paste0("CH", metadata$chamber)
  if (!is.list(chambers) || is.null(names(chambers)) ||
      anyDuplicated(names(chambers)) || length(chambers) != length(expected) ||
      !setequal(names(chambers), expected)) {
    stop("Chamber list must match metadata chambers.", call. = FALSE)
  }
  for (i in seq_along(expected)) {
    chamber <- chambers[[expected[i]]]
    if (!is.data.frame(chamber) || !all(c("chamber", "id") %in% names(chamber)) ||
        anyNA(chamber$chamber) || anyNA(chamber$id) ||
        any(chamber$chamber != metadata$chamber[i]) ||
        any(as.character(chamber$id) != as.character(metadata$id[i]))) {
      stop("Chamber ", expected[i], " does not match metadata.", call. = FALSE)
    }
  }
  selected <- expected[(metadata$id == "Control") == controls]
  if (length(selected) == 0L) {
    stop(if (controls) "No control chambers to plot." else
      "No experimental chambers to plot.", call. = FALSE)
  }
  chambers[selected]
}

#' Plot chamber observations against time
#'
#' @param chambers Named list of chamber data frames.
#' @param value Character string naming the numeric measurement column.
#' @param y_label Character string for the y-axis.
#' @param title_prefix Optional character string for the overall title.
#' @param output_file Optional character string naming a PDF file.
#' @param include_zero Logical: include zero in the common y-axis range.
#' @param labels Character vector of panel titles in chamber order.
#' @returns Invisibly returns `NULL`. Errors when no finite pairs are available.
plot_chamber_values <- function(chambers, value, y_label, title_prefix,
                                output_file, include_zero = FALSE,
                                labels = names(chambers)) {
  values <- lapply(names(chambers), function(name) {
    chamber <- chambers[[name]]
    if (!is.data.frame(chamber) || !all(c("time", value) %in% names(chamber)) ||
        !is.numeric(chamber$time) || !is.numeric(chamber[[value]])) {
      stop("Chamber ", name, " must contain numeric time and ", value,
           " columns.", call. = FALSE)
    }
    keep <- is.finite(chamber$time) & is.finite(chamber[[value]])
    list(time = chamber$time[keep], value = chamber[[value]][keep],
         col = if ("point_col" %in% names(chamber)) chamber$point_col[keep] else
           rep("black", sum(keep)))
  })
  all_values <- unlist(lapply(values, `[[`, "value"), use.names = FALSE)
  if (length(all_values) == 0L) {
    stop("No finite time and measurement pairs to plot.", call. = FALSE)
  }
  limits <- range(c(all_values, if (include_zero) 0))
  if (diff(limits) == 0) {
    limits <- limits + c(-1, 1) * max(abs(limits[1]) * 0.05, 1)
  }

  draw <- function() {
    old_par <- graphics::par(no.readonly = TRUE)
    on.exit(graphics::par(old_par), add = TRUE)
    n <- length(values)
    nr <- ceiling(sqrt(n))
    nc <- ceiling(n / nr)
    graphics::par(mfrow = c(nr, nc), mar = c(4, 4, 3, 1), oma = c(1, 1, 3, 0))
    for (i in seq_along(values)) {
      x <- values[[i]]$time
      y <- values[[i]]$value
      if (length(x) == 0L) {
        graphics::plot.new()
        graphics::title(main = labels[i])
        graphics::text(0.5, 0.5, "No finite observations")
      } else {
        graphics::plot(x, y, main = labels[i],
                       xlab = if (i > (nr - 1) * nc) "Time (hrs)" else "",
                       ylab = y_label, ylim = limits, type = "n")
        graphics::points(x, y, pch = 16, cex = 0.7, col = values[[i]]$col)
        if (include_zero) {
          if (min(x) < 0) {
            usr <- graphics::par("usr")
            graphics::polygon(c(min(x), 0, 0, min(x)),
                              c(usr[3], usr[3], usr[4], usr[4]),
                              col = grDevices::rgb(0.4, 0.4, 0.4, 0.2),
                              border = NA)
          }
          graphics::abline(v = 0, col = "blue", lty = 2)
          graphics::abline(h = 0, col = "red", lty = 2)
        }
      }
    }
    if (!is.null(title_prefix)) {
      graphics::mtext(title_prefix, outer = TRUE, font = 2, cex = 1.2)
    }
  }
  plot_device(draw, output_file, 12, 8)
}

#' Plot oxygen concentration by chamber
#'
#' @param chambers Named list of concentration chambers from
#'   `pipeline$prepare_data()`.
#' @param title_prefix Optional character string for the overall title.
#' @param output_file Optional character string naming a PDF file.
#' @returns Invisibly returns `NULL`; draws on the current device and optionally
#'   saves a PDF. Errors if there are no finite time and O2 pairs.
#' @export
plot_raw_instrument_data <- function(chambers, title_prefix = NULL,
                                     output_file = NULL) {
  if (!is.list(chambers) || length(chambers) == 0L ||
      is.null(names(chambers)) || anyDuplicated(names(chambers))) {
    stop("chambers must be a non-empty named chamber list.", call. = FALSE)
  }
  plot_chamber_values(chambers, "o2", "O2 (mg O2/L)", title_prefix, output_file)
}

#' Plot raw experimental oxygen consumption
#'
#' @param chambers Named list of rate chambers from `pipeline$prepare_data()`
#'   or `chamber_list` from `regress$process_regressions()`.
#' @param metadata Data frame from `pipeline$prepare_data()`.
#' @param title_prefix Optional character string for the overall title.
#' @param output_file Optional character string naming a PDF file.
#' @returns Invisibly returns `NULL`; draws on the current device and optionally
#'   saves a PDF. Errors if no experimental chamber has finite pairs.
#' @export
plot_raw_data <- function(chambers, metadata, title_prefix = NULL,
                          output_file = NULL) {
  selected <- select_plot_chambers(chambers, metadata, FALSE)
  rows <- match(names(selected), paste0("CH", metadata$chamber))
  labels <- paste(metadata$species[rows], metadata$id[rows], sep = " - ")
  plot_chamber_values(selected, "raw_mo2_kg_www", "MO2 (mg O2/kg WWW/hr)",
                      title_prefix, output_file, include_zero = TRUE,
                      labels = labels)
}

#' Plot raw control oxygen consumption
#'
#' @param chambers Named list of rate chambers from `pipeline$prepare_data()`
#'   or `chamber_list` from `regress$process_regressions()`.
#' @param metadata Data frame from `pipeline$prepare_data()`.
#' @param title_prefix Optional character string for the overall title.
#' @param output_file Optional character string naming a PDF file.
#' @returns Invisibly returns `NULL`; draws on the current device and optionally
#'   saves a PDF. Errors if no control chamber has finite pairs.
#' @export
plot_raw_control_data <- function(chambers, metadata, title_prefix = NULL,
                                  output_file = NULL) {
  selected <- select_plot_chambers(chambers, metadata, TRUE)
  plot_chamber_values(selected, "raw_mo2_ch", "MO2 (mg O2/chamber/hr)",
                      title_prefix, output_file, include_zero = TRUE)
}

#' Plot R2 quality diagnostics
#'
#' Displays R2 against time and uncorrected chamber MO2, an R2 histogram, and
#' per-chamber quality counts. The scatterplots include controls and use open
#' points colored by chamber.
#'
#' @param quality List returned by `filter$process_quality_control()`.
#' @param output_file Optional character string naming a PDF file.
#' @returns Invisibly returns `NULL`; draws on the current device and optionally
#'   saves a PDF.
#' @export
plot_quality_diagnostics <- function(quality, output_file = NULL) {
  if (!is.list(quality) || !is.list(quality$chamber_list) ||
      !is.data.frame(quality$summary) ||
      !all(c("chamber", "n_pass_r2", "n_low_r2", "n_missing_r2") %in%
           names(quality$summary)) ||
      !is.numeric(quality$r2_threshold) || length(quality$r2_threshold) != 1L ||
      !is.finite(quality$r2_threshold) ||
      any(!vapply(quality$chamber_list, function(chamber) {
        is.data.frame(chamber) &&
          all(c("r2", "time", "raw_mo2_ch") %in% names(chamber)) &&
          is.numeric(chamber$r2) && is.numeric(chamber$time) &&
          is.numeric(chamber$raw_mo2_ch)
      }, logical(1)))) {
    stop("quality must contain numeric time, raw_mo2_ch, and r2 for each chamber.",
         call. = FALSE)
  }
  r2 <- unlist(lapply(quality$chamber_list, `[[`, "r2"), use.names = FALSE)
  r2 <- r2[is.finite(r2)]
  counts <- t(as.matrix(quality$summary[
    , c("n_pass_r2", "n_low_r2", "n_missing_r2"), drop = FALSE
  ]))
  chamber_names <- names(quality$chamber_list)
  colors <- grDevices::hcl.colors(length(chamber_names), "Dark 3")

  scatter <- function(x_column, x_label, title) {
    pairs <- lapply(quality$chamber_list, function(chamber) {
      keep <- is.finite(chamber[[x_column]]) & is.finite(chamber$r2)
      list(x = chamber[[x_column]][keep], y = chamber$r2[keep])
    })
    x <- unlist(lapply(pairs, `[[`, "x"), use.names = FALSE)
    y <- unlist(lapply(pairs, `[[`, "y"), use.names = FALSE)
    if (length(x) == 0L) {
      graphics::plot.new()
      graphics::title(main = title, xlab = x_label, ylab = "R²")
      graphics::text(0.5, 0.5, "No finite observations")
      return(invisible(NULL))
    }
    graphics::plot(x, y, type = "n", xlab = x_label, ylab = "R²",
                   main = title, ylim = range(c(y, quality$r2_threshold)))
    graphics::abline(h = quality$r2_threshold, col = "red", lwd = 2, lty = 2)
    for (i in seq_along(pairs)) {
      graphics::points(pairs[[i]]$x, pairs[[i]]$y, pch = 1, col = colors[i])
    }
    graphics::legend("bottomright", legend = chamber_names, col = colors,
                     pch = 1, cex = 0.7, ncol = ceiling(length(colors) / 8))
  }

  draw <- function() {
    old_par <- graphics::par(no.readonly = TRUE)
    on.exit(graphics::par(old_par), add = TRUE)
    graphics::par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))
    scatter("time", "Time (hrs)", "R² vs Time")
    scatter("raw_mo2_ch", "Uncorrected MO2 (mg O2/chamber/hr)",
            "R² vs Uncorrected MO2")
    if (length(r2) == 0L) {
      graphics::plot.new()
      graphics::title(main = "R² Distribution")
      graphics::text(0.5, 0.5, "No finite R2 values")
    } else {
      graphics::hist(r2, main = "R² Distribution", xlab = "R²",
                     col = "lightgray", breaks = 20)
      graphics::abline(v = quality$r2_threshold, col = "red", lwd = 2, lty = 2)
    }
    graphics::barplot(
      counts, names.arg = paste0("CH", quality$summary$chamber),
      col = c("seagreen3", "coral", "gray70"), main = "R² quality by chamber",
      ylab = "Observations", ylim = c(0, max(1, colSums(counts))),
      legend.text = c("At/above threshold", "Below threshold", "Missing R²"),
      args.legend = list(cex = 0.7)
    )
  }
  plot_device(draw, output_file, 12, 8)
}

#' Plot regression points, including binned oxygen concentrations
#' Points in measure periods with R2 below `r2_threshold` are drawn in red.
#' @param regression Result of `regress$process_regressions()`.
#' @param output_file Optional PDF path.
#' @param r2_threshold Number between 0 and 1; periods with R2 below it are red.
#' @export
plot_regression_points <- function(regression, output_file = NULL,
                                   r2_threshold = 0.9) {
  points <- regression$regression_points
  stats <- regression$measure_stats
  if (!is.numeric(r2_threshold) || length(r2_threshold) != 1L ||
      !is.finite(r2_threshold) || r2_threshold < 0 || r2_threshold > 1) {
    stop("r2_threshold must be a single finite number between 0 and 1.",
         call. = FALSE)
  }
  if (!is.data.frame(points) ||
      !all(c("chamber", "phase", "time_hour", "o2") %in% names(points)) ||
      nrow(points) == 0L ||
      !is.data.frame(stats) || !all(c("chamber", "phase", "r2") %in% names(stats))) {
    stop("No regression points to plot.", call. = FALSE)
  }
  points$time <- points$time_hour
  period_r2 <- stats$r2[match(paste(points$chamber, points$phase),
                              paste(stats$chamber, stats$phase))]
  points$point_col <- ifelse(!is.na(period_r2) & period_r2 < r2_threshold,
                             "red", "black")
  chambers <- split(points, paste0("CH", points$chamber))
  plot_chamber_values(chambers, "o2", "O2 (mg O2/L)",
                      "Regression points", output_file)
}

#' Plot a control analysis
#' @param analysis Result of `correct$analyze_control_chambers()`.
#' @param output_file Optional PDF path.
#' @export
plot_control_analysis <- function(analysis, output_file = NULL) {
  if (!is.list(analysis$data) || length(analysis$data) == 0L ||
      any(!vapply(analysis$data, function(x) {
        is.data.frame(x) &&
          all(c("time", "slope", "slope_corrected") %in% names(x))
      }, logical(1)))) {
    stop("Invalid control analysis.", call. = FALSE)
  }
  draw <- function() {
    old_par <- graphics::par(no.readonly = TRUE)
    on.exit(graphics::par(old_par), add = TRUE)
    graphics::par(mfrow = c(length(analysis$data), 1), mar = c(4, 4, 3, 1))
    for (name in names(analysis$data)) {
      x <- analysis$data[[name]]
      keep <- is.finite(x$time) & is.finite(x$slope)
      fitted <- is.finite(x$time) & is.finite(x$slope_corrected)
      if (!any(keep) && !any(fitted)) {
        graphics::plot.new()
        graphics::title(main = name)
        graphics::text(0.5, 0.5, "No finite observations")
        next
      }
      graphics::plot(x$time[keep], x$slope[keep], type = "p", pch = 16,
                     xlim = range(x$time[c(keep | fitted)]),
                     ylim = range(c(x$slope[keep], x$slope_corrected[fitted])),
                     xlab = "Time (hrs)", ylab = "Slope", main = name)
      ord <- order(x$time[fitted])
      graphics::lines(x$time[fitted][ord], x$slope_corrected[fitted][ord],
                      col = "blue", lwd = 2)
    }
  }
  plot_device(draw, output_file, 10, 8)
}

#' Plot background-corrected experimental MO2
#' @param chambers Result of `correct$correct_background()`.
#' @param output_file Optional PDF path.
#' @export
plot_corrected_data <- function(chambers, output_file = NULL) {
  if (!is.list(chambers) || length(chambers) == 0L || is.null(names(chambers))) {
    stop("Expected corrected experimental chambers.", call. = FALSE)
  }
  plot_chamber_values(chambers, "corrected_mo2_kg_www",
                      "Corrected MO2 (mg O2/kg WWW/hr)",
                      "Background-corrected MO2", output_file, include_zero = TRUE)
}
