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
    `CH2 R2` = .9, `CH1 R2` = .8, Loop = 1, check.names = FALSE
  )

  col_info <- locate_columns(data, "rate")
  testthat::expect_identical(col_info$names$loop, "Loop")
  testthat::expect_error(locate_columns(data[, names(data) != "Loop"], "rate"),
                         "Missing required columns: loop")
  duplicated_loop <- data
  duplicated_loop$loop <- 1
  testthat::expect_error(locate_columns(duplicated_loop, "rate"),
                         "Multiple columns matched loop")
  testthat::expect_identical(names(col_info$chambers), c("2", "1"))
  testthat::expect_identical(
    col_info$chambers[["1"]],
    list(mo2 = 10L, slope = 12L, r2 = 14L)
  )
  testthat::expect_identical(
    col_info$chambers[["2"]],
    list(mo2 = 9L, slope = 11L, r2 = 13L)
  )
  selected <- select_chamber_subset(col_info, c(1, 2))
  testthat::expect_identical(selected, col_info)
  testthat::expect_identical(
    select_chamber_subset(col_info, 1)$chambers,
    col_info$chambers["1"]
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

  for (field in c("MO2", "slope", "R2")) {
    missing <- data[, !grepl(paste0(" ", field, "$"), names(data))]
    testthat::expect_error(
      locate_columns(missing, "rate"),
      paste0("Missing required columns: ", tolower(field))
    )
  }
})

testthat::test_that("concentration columns map original positions by chamber", {
  data <- data.frame(
    Chamber = 1, `Chamber notes` = "Fish-A", www = 100, tww = 80,
    `Resp vol` = 250, `Chamber vol` = 500, DateTime = "2023-07-26",
    Phase = "F1", `CH3 O2 mgO2` = 3, `CH1 O2 mgO2` = 1,
    check.names = FALSE
  )
  info <- locate_columns(data, "concentration")
  testthat::expect_identical(info$chambers, list(
    "3" = list(o2 = 9L), "1" = list(o2 = 10L)
  ))
  testthat::expect_identical(
    names(select_chamber_subset(info, c(1, 3))$chambers),
    c("3", "1")
  )
  single <- select_chamber_subset(info, 1)
  testthat::expect_identical(names(single), names(info))
  testthat::expect_identical(single$idx, info$idx)
  testthat::expect_identical(single$names, info$names)
  testthat::expect_identical(single$chambers, info$chambers["1"])
  testthat::expect_error(select_chamber_subset(info, 2),
                         "Missing columns for chambers: 2")
  data$`CH1 O2 mgO2 extra` <- 2
  testthat::expect_error(locate_columns(data, "concentration"),
                         "duplicate chamber numbers in o2")
})

testthat::test_that("column order validation runs only for rate input", {
  data <- data.frame(
    Chamber = 1, `Chamber notes` = "Fish-A", www = 100, tww = 80,
    `Resp vol` = 250, `Chamber vol` = 500, DateTime = "2023-07-26",
    Phase = "F1", `CH1 O2 mgO2` = 1, `Time sec` = 0, `CH1 MO2` = 1,
    `CH1 slope` = -1, `CH1 R2` = .9, Loop = 1, check.names = FALSE
  )
  env <- new.env(parent = environment(locate_columns))
  env$validate_column_order <- function(extracted_chambers) {
    stop("order check called", call. = FALSE)
  }
  locate <- locate_columns
  environment(locate) <- env

  testthat::expect_silent(locate(data, "concentration"))
  testthat::expect_error(locate(data, "rate"), "order check called")
  data$`CH1 O2 mgO2 extra` <- 2
  testthat::expect_error(locate(data, "concentration"),
                         "duplicate chamber numbers in o2")
})

testthat::test_that("rate columns must have valid unique chamber numbers", {
  data <- data.frame(
    Chamber = 1, `Chamber notes` = "Fish-A", www = 100, tww = 80,
    `Resp vol` = 250, `Chamber vol` = 500, DateTime = "2023-07-26",
    `Time sec` = 0, `CH1 MO2` = 1, `CH1 slope` = -1,
    `CH1 R2` = .9, Loop = 1, check.names = FALSE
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
