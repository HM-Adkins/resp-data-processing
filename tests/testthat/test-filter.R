box::use(
  ../../pipeline[prepare_data],
  ../../regress[process_regressions],
  ../../filter[process_quality_control]
)

make_rate_input <- function() {
  data <- data.frame(
    Chamber = c("CH1", "CH2", NA, NA),
    `Chamber notes` = c("Fish-A", "Control-Control", NA, NA),
    www = c(100, NA, NA, NA), tww = c(80, NA, NA, NA),
    `Resp vol` = c(250, NA, NA, NA),
    `Chamber vol` = c(500, 500, NA, NA),
    DateTime = paste0("2023-07-26 09:00:0", 0:3),
    `Time sec` = 0:3, Loop = 1:4,
    `CH2 MO2` = c(1, 1, 1, 1), `CH1 MO2` = c(1, -2, 3, 4),
    `CH2 slope` = c(-1, -1, -1, -1), `CH1 slope` = c(-1, -1, -1, -1),
    `CH2 R2` = c(.8, .9, NA, .6), `CH1 R2` = c(.89, .9, NA, .95),
    check.names = FALSE
  )
  prepare_data(data, "rate", 18, "2023-07-26 09:00:00",
               "2023-07-26 09:00:03", "UTC", "%Y-%m-%d %H:%M:%S")
}

testthat::test_that("rate quality retains flags and filters at the threshold", {
  prepared <- make_rate_input()
  original <- prepared$chambers
  result <- process_quality_control(prepared$chambers, prepared$metadata, .9)

  testthat::expect_identical(prepared$chambers, original)
  testthat::expect_identical(names(result$chamber_list), c("CH2", "CH1"))
  testthat::expect_identical(result$chamber_list$CH1$r2_quality,
                             c("low_r2", "pass", "missing_r2", "pass"))
  testthat::expect_identical(result$chamber_list$CH2$r2_quality,
                             c("low_r2", "pass", "missing_r2", "low_r2"))
  testthat::expect_equal(result$filtered_chambers$CH1$raw_mo2_kg_www, c(-2, 4))
  testthat::expect_equal(result$filtered_chambers$CH1$loop, c(2, 4))
  testthat::expect_equal(result$filtered_chambers$CH2$r2, .9)
  testthat::expect_equal(result$summary$n_raw, c(4, 4))
  testthat::expect_equal(result$summary$n_pass_r2, c(1, 2))
  testthat::expect_equal(result$summary$n_low_r2, c(2, 1))
  testthat::expect_equal(result$summary$n_missing_r2, c(1, 1))
  testthat::expect_equal(result$summary$perc_low_r2, c(50, 25))
})

testthat::test_that("regression chamber output can be quality filtered", {
  start <- as.POSIXct("2023-07-26 09:00:00", tz = "UTC")
  elapsed <- 0:301
  data <- data.frame(
    Chamber = c("CH1", "CH2", rep(NA, 300)),
    `Chamber notes` = c("Fish-A", "Control-Control", rep(NA, 300)),
    www = c(100, NA, rep(NA, 300)), tww = c(80, NA, rep(NA, 300)),
    `Resp vol` = c(250, NA, rep(NA, 300)),
    `Chamber vol` = c(500, 500, rep(NA, 300)),
    DateTime = format(start + elapsed, "%Y-%m-%d %H:%M:%S", tz = "UTC"),
    Phase = c("F1", rep("M1", 300), "F2"),
    `CH1 O2 mgO2` = 10 - elapsed / 100 + sin(elapsed) / 1000,
    `CH2 O2 mgO2` = rep(NA_real_, 302),
    check.names = FALSE
  )
  prepared <- prepare_data(data, "concentration", 18, "2023-07-26 09:00:00",
                           "2023-07-26 09:05:01", "UTC",
                           "%Y-%m-%d %H:%M:%S")
  testthat::expect_warning(
    regression <- process_regressions(prepared$chambers, prepared$metadata),
    "300 invalid observation"
  )
  result <- process_quality_control(regression$chamber_list, prepared$metadata)
  testthat::expect_identical(result$chamber_list$CH1$r2_quality, "pass")
  testthat::expect_equal(result$chamber_list$CH1$loop, 1L)
  testthat::expect_identical(result$chamber_list$CH2$r2_quality, "missing_r2")
  testthat::expect_equal(nrow(result$filtered_chambers$CH2), 0L)
  testthat::expect_equal(result$summary$n_missing_r2, c(0, 1))
})

testthat::test_that("quality input validation and empty chambers are explicit", {
  prepared <- make_rate_input()
  chambers <- prepared$chambers
  metadata <- prepared$metadata
  chambers$CH1 <- chambers$CH1[FALSE, ]
  result <- process_quality_control(chambers, metadata)
  testthat::expect_equal(result$summary$n_raw, c(4L, 0L))
  testthat::expect_true(is.na(result$summary$perc_low_r2[2]))
  testthat::expect_error(process_quality_control(chambers, metadata, NA_real_),
                         "r2_threshold")
  testthat::expect_error(process_quality_control(chambers, metadata, 1.1),
                         "r2_threshold")
  chambers$CH2$r2[1] <- Inf
  testthat::expect_error(process_quality_control(chambers, metadata),
                         "non-finite R2")
  chambers$CH2$r2[1] <- .8
  chambers$CH2$id[1] <- "wrong"
  testthat::expect_error(process_quality_control(chambers, metadata),
                         "does not match metadata")
  metadata$chamber[2] <- metadata$chamber[1]
  testthat::expect_error(process_quality_control(chambers, metadata),
                         "identify each chamber exactly once")
})
