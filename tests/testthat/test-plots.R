box::use(
  ../../pipeline[prepare_data],
  ../../regress[process_regressions],
  ../../filter[process_quality_control],
  ../../plots[plot_raw_instrument_data, plot_raw_data, plot_raw_control_data,
              plot_quality_diagnostics, plot_regression_points]
)

testthat::test_that("plots accept preparation, regression and quality outputs", {
  start <- as.POSIXct("2023-07-26 09:00:00", tz = "UTC")
  elapsed <- 0:301
  concentration <- data.frame(
    Chamber = c("CH1", "CH2", rep(NA, 300)),
    `Chamber notes` = c("Fish-A", "Control-Control", rep(NA, 300)),
    www = c(100, NA, rep(NA, 300)), tww = c(80, NA, rep(NA, 300)),
    `Resp vol` = c(250, NA, rep(NA, 300)),
    `Chamber vol` = c(500, 1000, rep(NA, 300)),
    DateTime = format(start + elapsed, "%Y-%m-%d %H:%M:%S", tz = "UTC"),
    Phase = c("F1", rep("M1", 300), "F2"),
    `CH2 O2 mgO2` = 7 - elapsed / 500 + sin(elapsed) / 1000,
    `CH1 O2 mgO2` = 10 - elapsed / 100 + sin(elapsed) / 1000,
    check.names = FALSE
  )
  prepared <- prepare_data(concentration, "concentration", 18,
                           "2023-07-26 09:00:00", "2023-07-26 09:05:01",
                           "UTC", "%Y-%m-%d %H:%M:%S")
  regression <- process_regressions(prepared$chambers, prepared$metadata, 2)
  quality <- process_quality_control(regression$chamber_list, prepared$metadata)
  output <- tempfile()
  dir.create(output)
  current_device <- file.path(output, "current.pdf")
  grDevices::pdf(current_device)
  on.exit(grDevices::dev.off(), add = TRUE)

  plot_raw_instrument_data(prepared$chambers, output_file = file.path(output, "o2.pdf"))
  plot_raw_data(regression$chamber_list, prepared$metadata,
                output_file = file.path(output, "raw.pdf"))
  plot_raw_control_data(regression$chamber_list, prepared$metadata,
                        output_file = file.path(output, "control.pdf"))
  plot_quality_diagnostics(quality, output_file = file.path(output, "quality.pdf"))
  files <- file.path(output, c("o2.pdf", "raw.pdf", "control.pdf", "quality.pdf"))
  testthat::expect_true(all(file.exists(files)))
  testthat::expect_true(all(file.info(files)$size > 0))

  rate <- data.frame(
    Chamber = c("CH1", "CH2", NA, NA),
    `Chamber notes` = c("Fish-A", "Control-Control", NA, NA),
    www = c(100, NA, NA, NA), tww = c(80, NA, NA, NA),
    `Resp vol` = c(250, NA, NA, NA), `Chamber vol` = c(500, 1000, NA, NA),
    DateTime = format(start + 0:3, "%Y-%m-%d %H:%M:%S", tz = "UTC"),
    `Time sec` = 0:3, Loop = 1:4,
    `CH2 MO2` = c(1, 2, 3, 4), `CH1 MO2` = c(2, 3, 4, 5),
    `CH2 slope` = rep(-1, 4), `CH1 slope` = rep(-2, 4),
    `CH2 R2` = c(.8, .9, NA, .6), `CH1 R2` = c(.89, .9, NA, .95),
    check.names = FALSE
  )
  prepared_rate <- prepare_data(rate, "rate", 18, "2023-07-26 09:00:00",
                                "2023-07-26 09:00:03", "UTC",
                                "%Y-%m-%d %H:%M:%S")
  testthat::expect_silent(plot_raw_data(prepared_rate$chambers, prepared_rate$metadata))
  testthat::expect_silent(plot_raw_control_data(prepared_rate$chambers,
                                               prepared_rate$metadata))
  rate_quality <- process_quality_control(prepared_rate$chambers, prepared_rate$metadata)
  testthat::expect_silent(plot_quality_diagnostics(rate_quality))
})

testthat::test_that("plots report missing data and handle empty chambers", {
  metadata <- data.frame(chamber = c(1L, 2L), species = c("Fish", "Control"),
                         id = c("A", "Control"))
  chamber <- function(id, number, value) {
    data.frame(chamber = number, id = id, time = 0:1, o2 = value,
               raw_mo2_kg_www = value, raw_mo2_ch = value, r2 = c(NA_real_, NA_real_))
  }
  chambers <- list(CH1 = chamber("A", 1, c(3, 3)),
                   CH2 = chamber("Control", 2, c(NA_real_, NA_real_)))
  output <- tempfile(fileext = ".pdf")
  grDevices::pdf(output)
  on.exit(grDevices::dev.off(), add = TRUE)
  testthat::expect_silent(plot_raw_instrument_data(chambers))
  testthat::expect_error(plot_raw_control_data(chambers, metadata), "No finite")
  testthat::expect_error(plot_raw_data(chambers[1], metadata), "must match")
  chambers$CH2$id[1] <- "wrong"
  testthat::expect_error(plot_raw_data(chambers, metadata), "does not match")
  chambers$CH2$id[1] <- "Control"
  testthat::expect_error(plot_raw_control_data(chambers[1], metadata[1, ]),
                         "No control chambers")
  quality_metadata <- transform(metadata, experiment = 1)
  quality <- process_quality_control(chambers, quality_metadata)
  testthat::expect_silent(plot_quality_diagnostics(quality))

  chambers$CH1$o2 <- NA_real_
  testthat::expect_error(plot_raw_instrument_data(chambers), "No finite")
})

testthat::test_that("experimental plots support more than six chambers", {
  metadata <- data.frame(chamber = 1:8, species = "Fish",
                         id = paste0("A", 1:8))
  chambers <- lapply(1:8, function(i) {
    data.frame(chamber = i, id = metadata$id[i], time = 0:1,
               raw_mo2_kg_www = c(i, i + 1))
  })
  names(chambers) <- paste0("CH", 1:8)
  grDevices::pdf(tempfile(fileext = ".pdf"))
  on.exit(grDevices::dev.off(), add = TRUE)
  testthat::expect_silent(plot_raw_data(chambers, metadata))
})

testthat::test_that("quality diagnostics plot unfiltered chamber data and threshold", {
  quality <- list(
    chamber_list = list(
      CH1 = data.frame(time = c(1, 2, 3, 4), raw_mo2_ch = c(-1, NA, 3, 4),
                       r2 = c(.2, .4, .9, NA_real_)),
      CH2 = data.frame(time = c(5, NA), raw_mo2_ch = c(5, 6),
                       r2 = c(.5, .8))
    ),
    summary = data.frame(chamber = 1:2, n_pass_r2 = c(1, 1),
                         n_low_r2 = c(2, 1), n_missing_r2 = c(1, 0)),
    r2_threshold = .75
  )
  calls <- new.env(parent = emptyenv())
  calls$points <- list()
  calls$lines <- list()
  original_points <- graphics::points
  original_abline <- graphics::abline
  original_hist <- graphics::hist
  original_barplot <- graphics::barplot
  testthat::local_mocked_bindings(
    points = function(x, y, ...) {
      calls$points[[length(calls$points) + 1L]] <- list(x = x, y = y, ...)
      original_points(x, y, ...)
    },
    abline = function(...) {
      calls$lines[[length(calls$lines) + 1L]] <- list(...)
      original_abline(...)
    },
    hist = function(x, ...) {
      calls$hist <- list(x = x, ...)
      original_hist(x, ...)
    },
    barplot = function(height, ...) {
      calls$barplot <- list(height = height, ...)
      original_barplot(height, ...)
    },
    .package = "graphics"
  )
  grDevices::pdf(tempfile(fileext = ".pdf"))
  on.exit(grDevices::dev.off(), add = TRUE)
  plot_quality_diagnostics(quality)
  points <- Filter(function(x) length(x$pch) == 1L, calls$points)
  testthat::expect_length(points, 4)
  testthat::expect_equal(points[[1]]$x, c(1, 2, 3))
  testthat::expect_equal(points[[2]]$x, 5)
  testthat::expect_equal(points[[3]]$x, c(-1, 3))
  testthat::expect_equal(points[[4]]$x, c(5, 6))
  testthat::expect_true(all(vapply(points, function(x) x$pch == 1, logical(1))))
  testthat::expect_equal(points[[1]]$col, points[[3]]$col)
  testthat::expect_false(points[[1]]$col == points[[2]]$col)
  testthat::expect_equal(calls$lines[[1]]$h, .75)
  testthat::expect_equal(calls$lines[[2]]$h, .75)
  testthat::expect_equal(calls$lines[[3]]$v, .75)
  testthat::expect_equal(calls$hist$x, c(.2, .4, .9, .5, .8))
  testthat::expect_equal(calls$hist$col, "lightgray")
  testthat::expect_equal(calls$barplot$height, matrix(c(1, 2, 1, 1, 1, 0), nrow = 3,
                                                     dimnames = list(c("n_pass_r2", "n_low_r2", "n_missing_r2"), NULL)))
})

testthat::test_that("regression points are red only in low-R2 measure periods", {
  regression <- list(
    regression_points = data.frame(
      chamber = 1L, phase = rep(c("M1", "M2", "M3"), each = 2),
      time_hour = 1:6, o2 = 6:1, time_sec = 1:6
    ),
    measure_stats = data.frame(chamber = 1L, phase = c("M1", "M2", "M3"),
                               r2 = c(.95, .5, NA))
  )
  seen <- NULL
  testthat::local_mocked_bindings(
    plot.default = function(x, y, ..., col = NULL) {
      if (!is.null(col)) seen <<- col
      invisible(NULL)
    },
    .package = "graphics"
  )
  grDevices::pdf(tempfile(fileext = ".pdf"))
  on.exit(grDevices::dev.off(), add = TRUE)
  plot_regression_points(regression)
  testthat::expect_equal(seen, c("black", "black", "red", "red", "black", "black"))
  plot_regression_points(regression, r2_threshold = .4)
  testthat::expect_true(all(seen == "black"))
})
