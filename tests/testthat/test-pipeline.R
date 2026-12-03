pipeline_candidates <- c(
  "pipeline.R", file.path("..", "pipeline.R"),
  file.path("..", "..", "pipeline.R")
)
pipeline_path <- pipeline_candidates[file.exists(pipeline_candidates)][1]
if (is.na(pipeline_path)) stop("Could not locate pipeline.R.")
pipeline_env <- new.env(parent = baseenv())
source(file.path(dirname(pipeline_path), "locate.R"), local = pipeline_env)
source(file.path(dirname(pipeline_path), "extract.R"), local = pipeline_env)

# Load only the function while pipeline.R contains a temporary example.
expressions <- parse(pipeline_path)
definitions <- Filter(function(expr) {
  is.call(expr) && identical(expr[[1]], as.name("<-")) &&
    identical(expr[[2]], as.name("prepare_data"))
}, as.list(expressions))
if (length(definitions) != 1L) stop("Expected one prepare_data definition.")
eval(definitions[[1]], envir = pipeline_env)
prepare_data <- pipeline_env$prepare_data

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
})

testthat::test_that("pipeline prepares selected rate chambers", {
  data <- data.frame(
    Chamber = c("CH1", "CH2"),
    `Chamber notes` = c("Fish-A", "Control-Control"),
    www = c(100, NA), tww = c(80, NA),
    `Resp vol` = c(250, NA), `Chamber vol` = c(500, 500),
    DateTime = c("2023-07-26 09:00:00", "2023-07-26 09:00:01"),
    `Time sec` = c(100, 101),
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
  testthat::expect_equal(result$chambers$CH1$raw_mo2_ch, c(1, 1.1))
})
