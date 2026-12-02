locate_candidates <- c(
  "locate.R", file.path("..", "locate.R"),
  file.path("..", "..", "locate.R")
)
locate_path <- locate_candidates[file.exists(locate_candidates)][1]
if (is.na(locate_path)) stop("Could not locate locate.R.")
source(locate_path, local = TRUE)

testthat::test_that("rate chamber order is checked before optional selection", {
  data <- data.frame(
    Chamber = 1, `Chamber notes` = "Fish-A", www = 100, tww = 80,
    `Resp vol` = 250, `Chamber vol` = 500, DateTime = "2023-07-26",
    `Time sec` = 0, `CH2 MO2` = 2, `CH1 MO2` = 1,
    `CH2 slope` = -2, `CH1 slope` = -1,
    `CH2 R2` = .9, `CH1 R2` = .8, check.names = FALSE
  )

  col_info <- locate_columns(data, "rate")
  selected <- select_chamber_subset(col_info, "rate", c(1, 2))
  testthat::expect_identical(selected$chamber_numbers, c(2L, 1L))
  testthat::expect_identical(selected$columns$slope, c("CH2 slope", "CH1 slope"))
  testthat::expect_identical(
    select_chamber_subset(col_info, "rate", 1)$chamber_numbers, 1L
  )

  out_of_order <- data[, c(
    setdiff(names(data), c("CH2 slope", "CH1 slope")),
    "CH1 slope", "CH2 slope"
  )]
  testthat::expect_error(locate_columns(out_of_order, "rate"),
                         "inconsistent chamber order")

  missing <- data[, names(data) != "CH1 R2"]
  testthat::expect_error(locate_columns(missing, "rate"),
                         "inconsistent chamber order")
})

testthat::test_that("rate columns must have valid unique chamber numbers", {
  data <- data.frame(
    Chamber = 1, `Chamber notes` = "Fish-A", www = 100, tww = 80,
    `Resp vol` = 250, `Chamber vol` = 500, DateTime = "2023-07-26",
    `Time sec` = 0, `CH1 MO2` = 1, `CH1 slope` = -1,
    `CH1 R2` = .9, check.names = FALSE
  )
  invalid <- data
  names(invalid)[names(invalid) == "CH1 slope"] <- "CH slope"
  testthat::expect_error(locate_columns(invalid, "rate"),
                         "Invalid or duplicate chamber numbers in slope")

  duplicate <- data
  duplicate$`CH1 MO2 extra` <- 2
  testthat::expect_error(locate_columns(duplicate, "rate"),
                         "Invalid or duplicate chamber numbers in mo2")
})
