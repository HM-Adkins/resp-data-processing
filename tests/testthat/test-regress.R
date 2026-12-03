box::use(
  ../../pipeline[prepare_data],
  ../../regress[filter_measure_phases, bin_measures, process_regressions,
                compare_regressions]
)

make_regression_input <- function() {
  start <- as.POSIXct("2023-07-26 09:00:00", tz = "UTC")
  n <- 302L
  data <- data.frame(
    Chamber = c("CH1", "CH2", rep(NA, n - 2L)),
    `Chamber notes` = c("Fish-A", "Control-Control", rep(NA, n - 2L)),
    www = c(100, NA, rep(NA, n - 2L)),
    tww = c(80, NA, rep(NA, n - 2L)),
    `Resp vol` = c(250, NA, rep(NA, n - 2L)),
    `Chamber vol` = c(500, 1000, rep(NA, n - 2L)),
    DateTime = format(start + 0:(n - 1L), "%Y-%m-%d %H:%M:%S", tz = "UTC"),
    Phase = c("F1", rep("M1", 300), "F2"),
    `CH2 O2 mgO2` = 7 - (0:(n - 1L)) / 500 + sin(0:(n - 1L)) / 1000,
    `CH1 O2 mgO2` = 10 - (0:(n - 1L)) / 100 + sin(0:(n - 1L)) / 1000,
    check.names = FALSE
  )
  prepare_data(
    data, "concentration", "18", "2023-07-26 09:00:00",
    "2023-07-26 09:05:01", "UTC", "%Y-%m-%d %H:%M:%S"
  )
}

testthat::test_that("regression uses extracted chambers and metadata", {
  input <- make_regression_input()
  result <- process_regressions(input$chambers, input$metadata)
  fish <- input$chambers$CH1[-1, ]
  slope <- unname(stats::coef(stats::lm(o2 ~ time_hour, data = fish))[2])

  testthat::expect_identical(names(result$chamber_list), c("CH2", "CH1"))
  testthat::expect_identical(result$chamber_list$CH1$loop, 1L)
  testthat::expect_equal(result$chamber_list$CH1$slope, slope)
  testthat::expect_equal(result$chamber_list$CH1$raw_mo2_kg_www,
                         -slope * 0.25 / 0.1)
  testthat::expect_equal(result$chamber_list$CH1$raw_mo2_ch, -slope * 0.25)
  testthat::expect_true(is.na(result$chamber_list$CH2$raw_mo2_kg_www))
  testthat::expect_equal(result$chamber_list$CH2$raw_mo2_ch,
                         abs(result$chamber_list$CH2$slope))

  input$metadata$www_kg[input$metadata$chamber == 1] <- NA_real_
  testthat::expect_error(process_regressions(input$chambers, input$metadata),
                         "Missing or invalid weight or volume")
})

testthat::test_that("regression chambers retain measurement loop numbers", {
  input <- make_regression_input()
  input$chambers <- lapply(input$chambers, function(chamber) {
    second <- chamber[chamber$phase == "M1", ]
    second$phase <- "M2"
    second$time_sec <- second$time_sec + 300
    second$time_hour <- second$time_sec / 3600
    rbind(chamber, second)
  })
  result <- process_regressions(input$chambers, input$metadata)
  testthat::expect_identical(result$chamber_list$CH1$loop, c(1L, 2L))
  testthat::expect_identical(result$chamber_list$CH2$loop, c(1L, 2L))
})

testthat::test_that("binning reports losses and retains empty phases", {
  input <- make_regression_input()
  input$chambers$CH1$o2[2] <- NA_real_
  input$chambers$CH2$o2[-1] <- NA_real_

  testthat::expect_warning(
    result <- process_regressions(input$chambers, input$metadata, 7),
    "Bin size 7:.*chamber 1 phase M1: 1 invalid observation\\(s\\), 5"
  )
  testthat::expect_equal(result$measure_stats$n_points[
    result$measure_stats$chamber == 1
  ], 42L)
  testthat::expect_equal(result$measure_stats$n_points[
    result$measure_stats$chamber == 2
  ], 0L)
  testthat::expect_true(is.na(result$chamber_list$CH2$slope))

  testthat::expect_error(process_regressions(input$chambers, input$metadata, 1.5),
                         "bin_size")
  testthat::expect_error(compare_regressions(input$chambers, input$metadata,
                                            c(2, 2)), "bin_sizes")
})

testthat::test_that("unbinned regression reports and filters invalid measures", {
  input <- make_regression_input()
  input$chambers$CH1$o2[2] <- NA_real_
  input$chambers$CH1$time_sec[3] <- Inf
  input$chambers$CH1$time_hour[4] <- NaN

  testthat::expect_warning(
    result <- process_regressions(input$chambers, input$metadata),
    "Unbinned regression: chamber 1 phase M1: 3 invalid observation\\(s\\), 0"
  )
  fish_points <- result$regression_points[
    result$regression_points$chamber == 1, ]
  testthat::expect_equal(nrow(fish_points), 297L)
  testthat::expect_true(all(is.finite(fish_points$o2)))
  testthat::expect_true(all(is.finite(fish_points$time_sec)))
  testthat::expect_true(all(is.finite(fish_points$time_hour)))
})

testthat::test_that("measurement filtering and binning are separate steps", {
  input <- make_regression_input()
  input$chambers$CH1$phase[2] <- " m1 "
  input$chambers$CH1$o2[2] <- NA_real_
  points <- filter_measure_phases(input$chambers)

  testthat::expect_equal(nrow(points), 600L)
  testthat::expect_true(all(points$phase == "M1"))
  testthat::expect_equal(sum(is.na(points$o2)), 1L)

  valid <- data.frame(
    chamber = c(1, 1, 1, 1, 2, 2),
    phase = rep("M1", 6),
    time_sec = c(3, 1, 2, 4, 2, 1),
    time_hour = c(3, 1, 2, 4, 2, 1) / 3600,
    o2 = c(4, 8, 6, NA, 8, 10)
  )
  testthat::expect_warning(binned <- bin_measures(valid, 2),
                           "1 invalid observation\\(s\\), 1 observation")
  testthat::expect_equal(binned$o2, c(7, 9))
  testthat::expect_equal(binned$time_sec, c(1.5, 1.5))
  testthat::expect_equal(binned$chamber, c(1, 2))
  testthat::expect_error(bin_measures(valid, NULL), "bin_size")
  testthat::expect_error(bin_measures(valid, 1.5), "bin_size")
})

testthat::test_that("comparison runs unbinned and binned regressions", {
  input <- make_regression_input()
  comparison <- compare_regressions(input$chambers, input$metadata, c(2, 3))

  testthat::expect_identical(names(comparison$variants),
                             c("unbinned", "bin_2", "bin_3"))
  testthat::expect_equal(comparison$comparison$n_points[
    comparison$comparison$chamber == 1
  ], c(300L, 150L, 100L))
})
