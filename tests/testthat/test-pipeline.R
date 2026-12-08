box::use(../../pipeline[prepare_data, run_pipeline, resume_regressions,
                        compare_regression_quality, export_stage,
                        export_workflow_stage])

testthat::test_that("pipeline prepares concentration data in measurement order", {
  start <- as.POSIXct("2023-07-26 09:00:00", tz = "UTC")
  data <- data.frame(
    Chamber = c("CH1", "CH2", rep(NA, 300)),
    `Chamber notes` = c("Fish-A", "Fish-B", rep(NA, 300)),
    www = c(100, 200, rep(NA, 300)),
    tww = c(80, 160, rep(NA, 300)),
    `Resp vol` = c(250, 250, rep(NA, 300)),
    `Chamber vol` = c(500, 500, rep(NA, 300)),
    DateTime = format(start + 0:301, "%Y-%m-%d %H:%M:%S", tz = "UTC"),
    Phase = c("F1", rep("M1", 300), "F2"),
    `CH2 O2 mgO2` = 2, `CH1 O2 mgO2` = 1,
    check.names = FALSE
  )
  result <- prepare_data(
    data, "concentration", 1, "2023-07-26 09:00:00",
    "2023-07-26 09:05:01", "UTC", "%Y-%m-%d %H:%M:%S"
  )

  testthat::expect_identical(names(result$chambers), c("CH2", "CH1"))
  testthat::expect_identical(result$metadata$chamber, c(2L, 1L))
  testthat::expect_equal(nrow(result$experimental), 301L)
  testthat::expect_equal(tail(result$chambers$CH1$time_sec, 1), 300)
  testthat::expect_equal(result$chambers$CH2$o2, rep(2, 301))
  prepared_prefix <- file.path(tempfile(), "concentration")
  export_stage(result, "prepared", "concentration", prepared_prefix)
  testthat::expect_equal(
    readRDS(paste0(prepared_prefix, "_prepared.rds"))$results, result
  )
  testthat::expect_equal(
    nrow(utils::read.csv(paste0(prepared_prefix, "_chambers.csv"))),
    sum(vapply(result$chambers, nrow, integer(1)))
  )
  comparison <- compare_regression_quality(result, 2, .9)
  testthat::expect_identical(names(comparison$variants),
                             c("unbinned", "bin_2"))
  testthat::expect_true(all(c("n_negative_mo2", "perc_pass_r2") %in%
                              names(comparison$summary)))
  testthat::expect_true(all(c("n_pass_r2_0.85", "n_low_r2_0.85",
                              "perc_pass_r2_0.85", "perc_low_r2_0.85") %in%
                              names(comparison$summary)))
  testthat::expect_true(all(comparison$summary$n_pass_r2_0.85 >=
                              comparison$summary$n_pass_r2))
  comparison_prefix <- tempfile()
  export_workflow_stage(comparison, "comparison", comparison_prefix)
  testthat::expect_true(file.exists(
    paste0(comparison_prefix, "_comparison_summary.csv")
  ))
  testthat::expect_equal(
    readRDS(paste0(comparison_prefix, "_comparison.rds"))$results,
    comparison
  )

  elapsed <- 0:301
  data$`CH1 O2 mgO2` <- 10 - elapsed / 100 + sin(elapsed) / 1000
  result <- run_pipeline(
    data, "concentration", 1, "2023-07-26 09:00:00",
    "2023-07-26 09:05:01", "UTC", "%Y-%m-%d %H:%M:%S",
    chamber_numbers = 1, bin_size = 2
  )
  points <- result$regression$regression_points
  slope <- unname(stats::coef(stats::lm(o2 ~ time_hour, data = points))[2])
  testthat::expect_identical(names(result$regression$chamber_list), "CH1")
  testthat::expect_equal(nrow(points), 150L)
  testthat::expect_equal(result$regression$bin_size, 2)
  testthat::expect_equal(result$regression$measure_stats$slope_per_hr, slope)
  testthat::expect_equal(result$regression$chamber_list$CH1$raw_mo2_kg_www,
                         -slope * 0.25 / 0.1)

  unbinned <- run_pipeline(
    data, "concentration", 1, "2023-07-26 09:00:00",
    "2023-07-26 09:05:01", "UTC", "%Y-%m-%d %H:%M:%S",
    chamber_numbers = 1
  )
  testthat::expect_null(unbinned$regression$bin_size)
  testthat::expect_equal(nrow(unbinned$regression$regression_points), 300L)

  prefix <- file.path(tempfile(), "experiment")
  prepared_only <- run_pipeline(
    data, "concentration", 1, "2023-07-26 09:00:00",
    "2023-07-26 09:05:01", "UTC", "%Y-%m-%d %H:%M:%S",
    chamber_numbers = 1, run_regression = FALSE, export_path = prefix
  )
  testthat::expect_null(prepared_only$regression)
  testthat::expect_true(file.exists(paste0(prefix, "_prepared.rds")))
  testthat::expect_false(file.exists(paste0(prefix, "_regression.rds")))
  testthat::expect_equal(
    utils::read.csv(paste0(prefix, "_metadata.csv"))$chamber,
    prepared_only$metadata$chamber
  )
  testthat::expect_equal(
    nrow(utils::read.csv(paste0(prefix, "_experimental.csv"))),
    nrow(prepared_only$experimental)
  )
  resumed <- resume_regressions(paste0(prefix, "_prepared.rds"), 2, prefix)
  testthat::expect_equal(resumed, result$regression)
  testthat::expect_equal(
    utils::read.csv(paste0(prefix, "_regression_points.csv"))$o2,
    resumed$regression_points$o2
  )
  testthat::expect_equal(
    utils::read.csv(paste0(prefix, "_measure_stats.csv"))$slope_per_hr,
    resumed$measure_stats$slope_per_hr
  )
  testthat::expect_equal(
    readRDS(paste0(prefix, "_regression.rds"))$results, resumed
  )
  both_prefix <- file.path(tempfile(), "both")
  both <- run_pipeline(
    data, "concentration", 1, "2023-07-26 09:00:00",
    "2023-07-26 09:05:01", "UTC", "%Y-%m-%d %H:%M:%S",
    chamber_numbers = 1, bin_size = 2, export_path = both_prefix
  )
  testthat::expect_equal(
    readRDS(paste0(both_prefix, "_regression.rds"))$results, both$regression
  )
  testthat::expect_true(file.exists(paste0(both_prefix, "_prepared.rds")))
  testthat::expect_error(
    resume_regressions(paste0(prefix, "_regression.rds")),
    "Invalid or unsupported preparation checkpoint"
  )
  testthat::expect_error(resume_regressions(paste0(prefix, "_missing.rds")),
                         "checkpoint file not found")
  malformed <- paste0(prefix, "_malformed.rds")
  saveRDS(list(schema_version = 1L, stage = "prepared"), malformed)
  testthat::expect_error(resume_regressions(malformed),
                         "Invalid or unsupported preparation checkpoint")
  testthat::expect_error(
    run_pipeline(data, "concentration", 1, "2023-07-26 09:00:00",
                 "2023-07-26 09:05:01", "UTC", "%Y-%m-%d %H:%M:%S",
                 run_regression = FALSE, bin_size = 2),
    "bin_size requires regression"
  )
  testthat::expect_error(
    run_pipeline(data, "concentration", 1, "2023-07-26 09:00:00",
                 "2023-07-26 09:05:01", "UTC", "%Y-%m-%d %H:%M:%S",
                 run_regression = NA),
    "run_regression must be TRUE or FALSE"
  )

  testthat::expect_warning(
    incomplete <- run_pipeline(
      data, "concentration", 1, "2023-07-26 09:00:00",
      "2023-07-26 09:05:01", "UTC", "%Y-%m-%d %H:%M:%S",
      chamber_numbers = 1, bin_size = 7
    ),
    "Bin size 7:.*6 observation\\(s\\) in incomplete bins"
  )
  testthat::expect_equal(nrow(incomplete$regression$regression_points), 42L)
  data$www[1] <- NA_real_
  testthat::expect_error(
    run_pipeline(
      data, "concentration", 1, "2023-07-26 09:00:00",
      "2023-07-26 09:05:01", "UTC", "%Y-%m-%d %H:%M:%S",
      chamber_numbers = 1
    ),
    "Missing or invalid weight or volume"
  )
  failed_prefix <- file.path(tempfile(), "failed")
  testthat::expect_error(
    run_pipeline(
      data, "concentration", 1, "2023-07-26 09:00:00",
      "2023-07-26 09:05:01", "UTC", "%Y-%m-%d %H:%M:%S",
      chamber_numbers = 1, export_path = failed_prefix
    ),
    "Missing or invalid weight or volume"
  )
  testthat::expect_true(file.exists(paste0(failed_prefix, "_prepared.rds")))
  testthat::expect_false(file.exists(paste0(failed_prefix, "_regression.rds")))
})

testthat::test_that("pipeline prepares selected rate chambers", {
  data <- data.frame(
    Chamber = c("CH1", "CH2"),
    `Chamber notes` = c("Fish-A", "Control-Control"),
    www = c(100, NA), tww = c(80, NA),
    `Resp vol` = c(250, NA), `Chamber vol` = c(500, 500),
    DateTime = c("2023-07-26 09:00:00", "2023-07-26 09:00:01"),
    `Time sec` = c(100, 101), Loop = c(1, 2),
    `CH2 MO2` = c(2, 3), `CH1 MO2` = c(10, 11),
    `CH2 slope` = c(-3, -4), `CH1 slope` = c(-1, -2),
    `CH2 R2` = c(.7, .6), `CH1 R2` = c(.9, .8),
    check.names = FALSE
  )
  result <- prepare_data(
    data, "rate", 1, "2023-07-26 09:00:00",
    "2023-07-26 09:00:01", "UTC", "%Y-%m-%d %H:%M:%S",
    chamber_numbers = 1
  )

  testthat::expect_identical(names(result$located$chambers), "1")
  testthat::expect_identical(names(result$chambers), "CH1")
  testthat::expect_identical(result$metadata$id, "A")
  testthat::expect_equal(result$chambers$CH1$time_sec, c(0, 1))
  testthat::expect_equal(result$chambers$CH1$loop, c(1, 2))
  testthat::expect_equal(result$chambers$CH1$raw_mo2_ch, c(1, 1.1))

  pipeline_result <- run_pipeline(
    data, "rate", 1, "2023-07-26 09:00:00",
    "2023-07-26 09:00:01", "UTC", "%Y-%m-%d %H:%M:%S",
    chamber_numbers = 1
  )
  testthat::expect_null(pipeline_result$regression)
  testthat::expect_equal(pipeline_result$chambers, result$chambers)
  testthat::expect_error(
    run_pipeline(data, "rate", 1, "2023-07-26 09:00:00",
                 "2023-07-26 09:00:01", "UTC", "%Y-%m-%d %H:%M:%S",
                 bin_size = 2),
    "bin_size is only applicable"
  )
  prefix <- file.path(tempfile(), "rate")
  run_pipeline(
    data, "rate", 1, "2023-07-26 09:00:00",
    "2023-07-26 09:00:01", "UTC", "%Y-%m-%d %H:%M:%S",
    export_path = prefix
  )
  testthat::expect_true(file.exists(paste0(prefix, "_prepared.rds")))
  testthat::expect_equal(readRDS(paste0(prefix, "_prepared.rds"))$results$
                           chambers$CH1$loop, c(1, 2))
  testthat::expect_equal(utils::read.csv(paste0(prefix, "_experimental.csv"))$Loop,
                         c(1, 2))
  testthat::expect_false(file.exists(paste0(prefix, "_regression.rds")))
  testthat::expect_error(resume_regressions(paste0(prefix, "_prepared.rds")),
                         "Regression requires a concentration checkpoint")
})
