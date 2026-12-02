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
  subset <- select_chamber_subset(col_info, "concentration", c(1, 3))

  testthat::expect_identical(subset$chamber_numbers, c(3L, 1L))
  for (located in list(col_info, subset)) {
    parts <- extract_data(data, located)
    testthat::expect_identical(parts$descriptive$`Chamber notes`,
                               data$`Chamber notes`)
    desc <- format_descriptive_data(parts$descriptive, located, experiment = 1)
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
      testthat::expect_identical(desc$chamber, c(1L, 2L, 3L))
    }
  }
})

testthat::test_that("rate measurements are matched by chamber without a subset", {
  col_info <- list(names = list(
    datetime = "DateTime", time_sec = "Time sec",
    mo2 = c("CH2 MO2", "CH1 MO2"),
    slope = c("CH1 slope", "CH2 slope"),
    r2 = c("CH1 R2", "CH2 R2")
  ))
  data <- data.frame(
    DateTime = as.POSIXct(c("2023-07-26 09:00:00", "2023-07-26 09:00:01"),
                          tz = "UTC"),
    `Time sec` = c(100, 101),
    `CH2 MO2` = c(2, 3), `CH1 MO2` = c(10, 11),
    `CH1 slope` = c(-1, -2), `CH2 slope` = c(-3, -4),
    `CH1 R2` = c(.9, .8), `CH2 R2` = c(.7, .6), check.names = FALSE
  )
  desc <- data.frame(
    experiment = 1, chamber = c(1L, 2L), species = c("Fish", "Control"),
    id = c("A", "Control"), www_kg = c(.1, NA_real_)
  )
  experimental <- extract_experimental_data(
    data, col_info, "rate", "2023-07-26 09:00:00",
    "2023-07-26 09:00:01", "UTC"
  )
  chambers <- build_chamber_list(experimental, desc, col_info, "rate")

  testthat::expect_identical(names(chambers), c("CH2", "CH1"))
  testthat::expect_equal(chambers$CH2$raw_mo2_ch, c(2, 3))
  testthat::expect_equal(chambers$CH2$slope, c(-3, -4))
  testthat::expect_equal(chambers$CH1$r2, c(.9, .8))
  testthat::expect_equal(chambers$CH1$raw_mo2_ch, c(1, 1.1))
  testthat::expect_equal(chambers$CH1$time_sec, c(0, 1))

  aligned <- col_info
  aligned$names$slope <- rev(aligned$names$slope)
  aligned$names$r2 <- rev(aligned$names$r2)
  selected <- select_chamber_subset(aligned, "rate", c(1, 2))
  selected_chambers <- build_chamber_list(
    experimental, desc, selected, "rate"
  )
  testthat::expect_identical(names(selected_chambers), c("CH2", "CH1"))
  testthat::expect_equal(selected_chambers$CH2$slope, c(-3, -4))
  testthat::expect_equal(selected_chambers$CH1$r2, c(.9, .8))

  missing <- col_info
  missing$names$slope <- "CH1 slope"
  testthat::expect_error(build_chamber_list(experimental, desc, missing, "rate"),
                         "inconsistent chambers")
  duplicate <- col_info
  duplicate$names$mo2 <- c("CH1 MO2", "CH1 MO2")
  testthat::expect_error(build_chamber_list(experimental, desc, duplicate, "rate"),
                         "duplicate chamber")
})

testthat::test_that("concentration window accepts either locator result", {
  start <- as.POSIXct("2023-07-26 09:00:00", tz = "UTC")
  data <- data.frame(
    DateTime = start + 0:301,
    Phase = c("F1", rep("M1", 300), "F2")
  )
  col_info <- list(names = list(datetime = "DateTime", phase = "Phase"))
  subset <- list(col_info = col_info, chamber_numbers = 1L,
                 columns = list(o2 = "CH1 O2 mgO2"))
  outputs <- lapply(list(col_info, subset), function(located) {
    extract_experimental_data(data, located, "concentration",
                              "2023-07-26 09:00:00",
                              "2023-07-26 09:05:01", "UTC")
  })
  testthat::expect_identical(outputs[[1]], outputs[[2]])
  testthat::expect_equal(nrow(outputs[[1]]), 301L)
  testthat::expect_equal(tail(outputs[[1]]$time_sec, 1), 300)
})
