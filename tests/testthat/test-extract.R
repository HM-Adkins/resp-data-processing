extract_candidates <- c(
  "extract.R", file.path("..", "extract.R"),
  file.path("..", "..", "extract.R")
)
extract_path <- extract_candidates[file.exists(extract_candidates)][1]
if (is.na(extract_path)) stop("Could not locate extract.R.")
source(extract_path, local = TRUE)
source(file.path(dirname(extract_path), "locate.R"), local = TRUE)

testthat::test_that("extraction accepts all chambers or a subset in input order", {
  data <- data.frame(
    Chamber = c("CH1", "CH2", "CH3"),
    `Chamber notes` = c("Fish-A", "Fish-B", "Control-Control"),
    www = c(100, 200, NA), tww = c(80, 160, NA),
    `Resp vol` = c(250, 250, NA), `Chamber vol` = c(500, 500, 500),
    DateTime = c("2023-07-26 09:00:00", "2023-07-26 09:00:01",
                 "2023-07-26 09:00:02"),
    Phase = c("F1", "M1", "M1"),
    `CH3 O2 mgO2` = c(3, 4, 5), `CH1 O2 mgO2` = c(1, 2, 3),
    `CH2 O2 mgO2` = c(2, 3, 4), check.names = FALSE
  )
  col_info <- locate_columns(data, "concentration")
  subset <- select_chamber_subset(col_info, c(1, 3))

  testthat::expect_identical(names(subset$chambers), c("3", "1"))
  for (located in list(col_info, subset)) {
    parts <- extract_data(data, located)
    testthat::expect_identical(parts$metadata$`Chamber notes`,
                               data$`Chamber notes`)
    desc <- format_metadata(parts$metadata, located, experiment = 1)
    series <- format_time_series(parts$time_series, located, "UTC",
                                 "%Y-%m-%d %H:%M:%S")
    series$time_sec <- 0:2
    series$time_hour <- series$time_sec / 3600
    chambers <- build_chamber_list(series, desc, located, "concentration")
    expected <- if (identical(located, subset)) c("CH3", "CH1") else {
      c("CH3", "CH1", "CH2")
    }
    testthat::expect_identical(names(chambers), expected)
    testthat::expect_equal(chambers$CH3$o2, data$`CH3 O2 mgO2`)
    testthat::expect_equal(chambers$CH1$o2, data$`CH1 O2 mgO2`)
    testthat::expect_identical(chambers$CH1$id, rep("A", 3))
    if (identical(located, subset)) {
      testthat::expect_identical(desc$chamber, c(3L, 1L))
    } else {
      testthat::expect_identical(desc$chamber, c(3L, 1L, 2L))
    }
  }
})

testthat::test_that("rate measurements use the located chamber mapping", {
  data <- data.frame(
    Chamber = c("CH1", "CH2"),
    `Chamber notes` = c("Fish-A", "Control-Control"),
    www = c(100, NA), tww = c(80, NA),
    `Resp vol` = c(250, NA), `Chamber vol` = c(500, 500),
    DateTime = as.POSIXct(c("2023-07-26 09:00:00", "2023-07-26 09:00:01"),
                          tz = "UTC"),
    `Time sec` = c(100, 101), Loop = c(" 1 ", "2"),
    `CH2 MO2` = c(2, 3), `CH1 MO2` = c(10, 11),
    `CH2 slope` = c(-3, -4), `CH1 slope` = c(-1, -2),
    `CH2 R2` = c(.7, .6), `CH1 R2` = c(.9, .8), check.names = FALSE
  )
  col_info <- locate_columns(data, "rate")
  parts <- extract_data(data, col_info)
  desc <- format_metadata(parts$metadata, col_info, experiment = 1)
  experimental <- extract_experimental_data(
    parts$time_series, col_info, "rate", "2023-07-26 09:00:00",
    "2023-07-26 09:00:01", "UTC"
  )
  chambers <- build_chamber_list(experimental, desc, col_info, "rate")

  testthat::expect_identical(names(chambers), c("CH2", "CH1"))
  testthat::expect_equal(chambers$CH2$raw_mo2_ch, c(2, 3))
  testthat::expect_equal(chambers$CH2$slope, c(-3, -4))
  testthat::expect_equal(chambers$CH1$r2, c(.9, .8))
  testthat::expect_equal(chambers$CH1$raw_mo2_ch, c(1, 1.1))
  testthat::expect_equal(chambers$CH1$time_sec, c(0, 1))
  testthat::expect_equal(experimental$Loop, c(1, 2))
  testthat::expect_equal(chambers$CH1$loop, c(1, 2))
  testthat::expect_equal(chambers$CH2$loop, c(1, 2))

  invalid <- parts$time_series
  invalid$Loop <- c("1", "M2")
  testthat::expect_error(
    extract_experimental_data(invalid, col_info, "rate",
                              "2023-07-26 09:00:00",
                              "2023-07-26 09:00:01", "UTC"),
    "invalid loop values"
  )
  invalid$Loop <- c("", "1.5")
  testthat::expect_error(
    extract_experimental_data(invalid, col_info, "rate",
                              "2023-07-26 09:00:00",
                              "2023-07-26 09:00:01", "UTC"),
    "invalid loop values"
  )
  invalid$Loop <- c("", NA)
  missing_loops <- extract_experimental_data(
    invalid, col_info, "rate", "2023-07-26 09:00:00",
    "2023-07-26 09:00:01", "UTC"
  )
  testthat::expect_equal(missing_loops$Loop, c(NA_real_, NA_real_))

  selected <- select_chamber_subset(col_info, c(1, 2))
  selected_chambers <- build_chamber_list(
    experimental, desc, selected, "rate"
  )
  testthat::expect_identical(names(selected_chambers), c("CH2", "CH1"))
  testthat::expect_equal(selected_chambers$CH2$slope, c(-3, -4))
  testthat::expect_equal(selected_chambers$CH1$r2, c(.9, .8))

  selected <- select_chamber_subset(col_info, 1)
  selected_desc <- format_metadata(
    parts$metadata, selected, experiment = 1
  )
  one <- build_chamber_list(experimental, selected_desc, selected, "rate")
  testthat::expect_identical(names(one), "CH1")
  testthat::expect_equal(one$CH1$raw_mo2_ch, c(1, 1.1))

  testthat::expect_error(
    build_chamber_list(experimental, desc, col_info, "concentration"),
    "do not match data_type"
  )
})

testthat::test_that("metadata numeric conversion handles blanks and rejects invalid values", {
  data <- data.frame(
    Chamber = c("CH1", "CH2"),
    `Chamber notes` = c("Fish-A-1", "Control-Control"),
    www = c("100", " "), tww = c("80", NA),
    `Resp vol` = c("250", ""), `Chamber vol` = c("500", "500"),
    DateTime = c("2023-07-26 09:00:00", "2023-07-26 09:00:01"),
    Phase = c("F1", "M1"),
    `CH2 O2 mgO2` = c(2, 3), `CH1 O2 mgO2` = c(1, 2),
    check.names = FALSE
  )
  located <- locate_columns(data, "concentration")
  metadata <- extract_data(data, located)$metadata
  testthat::expect_no_warning(
    formatted <- format_metadata(metadata, located, experiment = 1)
  )
  testthat::expect_identical(formatted$species, c("Control", "Fish"))
  testthat::expect_identical(formatted$id, c("Control", "A-1"))
  testthat::expect_equal(formatted$www_kg, c(NA_real_, 0.1))
  testthat::expect_equal(formatted$resp_vol_ml, c(NA_real_, 250))
  testthat::expect_identical(formatted$tww_g[1], NA_real_)
  testthat::expect_identical(formatted$resp_vol_ml[1], NA_real_)

  metadata$www[1] <- "bad"
  testthat::expect_error(format_metadata(metadata, located, 1),
                         "Invalid values in www_g")
  metadata$www[1] <- "Inf"
  testthat::expect_error(format_metadata(metadata, located, 1),
                         "Invalid values in www_g")

  metadata$www[1] <- "100"
  for (label in c("unknown", NA_character_)) {
    metadata$Chamber[1] <- label
    testthat::expect_error(format_metadata(metadata, located, 1),
                           "Each metadata row must identify a chamber")
  }
})

testthat::test_that("concentration window accepts either locator result", {
  start <- as.POSIXct("2023-07-26 09:00:00", tz = "UTC")
  data <- data.frame(
    Chamber = c("CH1", "CH2", rep(NA, 300)),
    `Chamber notes` = c("Fish-A", "Fish-B", rep(NA, 300)),
    www = c(100, 200, rep(NA, 300)),
    tww = c(80, 160, rep(NA, 300)),
    `Resp vol` = c(250, 250, rep(NA, 300)),
    `Chamber vol` = c(500, 500, rep(NA, 300)),
    DateTime = start + 0:301,
    Phase = c("F1", rep("M1", 300), "F2"),
    `CH1 O2 mgO2` = 1, `CH2 O2 mgO2` = 2,
    check.names = FALSE
  )
  col_info <- locate_columns(data, "concentration")
  subset <- select_chamber_subset(col_info, 1)
  outputs <- lapply(list(col_info, subset), function(located) {
    series <- extract_data(data, located)$time_series
    extract_experimental_data(series, located, "concentration",
                              "2023-07-26 09:00:00",
                              "2023-07-26 09:05:01", "UTC")
  })
  testthat::expect_identical(outputs[[1]], outputs[[2]])
  testthat::expect_equal(nrow(outputs[[1]]), 301L)
  testthat::expect_equal(tail(outputs[[1]]$time_sec, 1), 300)
})
