box::use(
  ../../correct[select_rate_sources, analyze_control_chambers,
                correct_background, clean_corrected_data,
                summarise_corrected_data],
  ../../filter[process_quality_control],
  ../../pipeline[export_workflow_stage]
)

make_correction_inputs <- function() {
  metadata <- data.frame(
    experiment = rep(1, 4), chamber = c(1L, 2L, 5L, 6L),
    species = c("Fish", "Control", "Fish", "Control"),
    id = c("A", "Control", "B", "Control"),
    www_kg = c(.1, NA, .2, NA), ch_vol_ml = rep(500, 4)
  )
  chamber <- function(number, id, mo2, source = "rate") {
    data.frame(
      experiment = 1, chamber = number, species = if (id == "Control") {
        "Control"
      } else {
        "Fish"
      },
      id = id, loop = 1:2, time = 0:1,
      r2 = if (number == 1) c(.8, .95) else c(.95, .8),
      slope = c(-1, -2), raw_mo2_ch = mo2,
      raw_mo2_kg_www = if (id == "Control") NA_real_ else mo2 / .1,
      rate_source = source
    )
  }
  chambers <- list(
    CH1 = chamber(1, "A", c(-10, 20)),
    CH2 = chamber(2, "Control", c(-3, 2)),
    CH5 = chamber(5, "B", c(30, 40)),
    CH6 = chamber(6, "Control", c(3, 4))
  )
  list(metadata = metadata, chambers = chambers)
}

testthat::test_that("correction matches loops and supports trough controls", {
  input <- make_correction_inputs()
  shuffled <- input$chambers
  shuffled$CH2 <- shuffled$CH2[2:1, ]
  shuffled$CH6 <- shuffled$CH6[2:1, ]

  corrected <- correct_background(shuffled, input$metadata)
  testthat::expect_equal(corrected$CH1$background_mo2_ch, c(0, 3))
  testthat::expect_equal(corrected$CH1$corrected_mo2_ch, c(-10, 17))
  testthat::expect_equal(corrected$CH5$background_mo2_ch, c(0, 3))

  troughs <- correct_background(shuffled, input$metadata, by_trough = TRUE)
  testthat::expect_equal(troughs$CH1$background_mo2_ch, c(-3, 2))
  testthat::expect_equal(troughs$CH5$background_mo2_ch, c(3, 4))
  testthat::expect_identical(troughs$CH1$negative_corrected_mo2, c(TRUE, FALSE))

  summary <- summarise_corrected_data(troughs, .9)
  testthat::expect_equal(summary$n_negative_mo2, c(1, 0))
  testthat::expect_equal(summary$n_clean, c(1, 1))
  clean <- clean_corrected_data(troughs, .9)
  testthat::expect_equal(clean$chamber, c(1, 5))
  testthat::expect_equal(clean$loop, c(2, 1))

  originally_negative <- input$chambers
  originally_negative$CH1$r2[1] <- .95
  originally_negative$CH2$raw_mo2_ch[1] <- -20
  corrected_negative <- correct_background(
    originally_negative, input$metadata, by_trough = TRUE
  )
  retained <- clean_corrected_data(corrected_negative, .9)
  testthat::expect_equal(
    retained$corrected_mo2_ch[retained$chamber == 1],
    c(10, 18)
  )

  quality <- process_quality_control(input$chambers, input$metadata, .9)
  testthat::expect_equal(quality$summary$n_negative_mo2, c(1, 1, 0, 0))
  testthat::expect_equal(quality$summary$perc_pass_r2, rep(50, 4))
})

testthat::test_that("regression-derived controls require explicit analysis", {
  input <- make_correction_inputs()
  for (name in c("CH1", "CH5")) {
    x <- input$chambers[[name]][rep(1, 4), ]
    x$loop <- 1:4
    x$time <- 0:3
    x$r2 <- rep(.99, 4)
    x$raw_mo2_ch <- if (name == "CH1") 10 else 30
    input$chambers[[name]] <- x
  }
  input$metadata <- input$metadata[input$metadata$chamber <= 2, ]
  input$chambers <- input$chambers[c("CH1", "CH2")]
  regression_control <- input$chambers$CH2
  regression_control$rate_source <- "regression"
  regression_control$slope <- 1:2
  regression_control$r2 <- c(.99, .99)
  selected <- select_rate_sources(
    input$chambers, list(CH2 = regression_control), input$metadata
  )
  testthat::expect_error(
    correct_background(selected, input$metadata, by_trough = TRUE),
    "Analyze regression-derived control"
  )

  regression_control <- regression_control[rep(1, 4), ]
  regression_control$loop <- 1:4
  regression_control$time <- 0:3
  regression_control$slope <- c(1, 2.1, 2.9, 4.2)
  regression_control$r2 <- rep(.99, 4)
  regression_control$raw_mo2_ch <- c(1, 2.1, 2.9, 4.2) * .5
  selected <- select_rate_sources(
    input$chambers, list(CH2 = regression_control), input$metadata
  )
  analysis <- analyze_control_chambers(
    list(CH2 = regression_control), input$metadata
  )
  testthat::expect_identical(analysis$summary$method, "regression")
  testthat::expect_true(all(is.finite(analysis$data$CH2$corrected_mo2_ch)))
  corrected <- correct_background(
    selected, input$metadata, analysis, by_trough = TRUE
  )
  testthat::expect_equal(
    corrected$CH1$background_mo2_ch,
    analysis$data$CH2$corrected_mo2_ch[1:4]
  )
})

testthat::test_that("corrected and clean stages export CSV and resumable RDS", {
  input <- make_correction_inputs()
  corrected <- correct_background(input$chambers, input$metadata)
  prefix <- tempfile()

  export_workflow_stage(corrected, "corrected", prefix, r2_threshold = .9)
  testthat::expect_true(file.exists(paste0(prefix, "_corrected_data.csv")))
  testthat::expect_true(file.exists(paste0(prefix, "_corrected_summary.csv")))
  saved <- readRDS(paste0(prefix, "_corrected.rds"))
  testthat::expect_equal(saved$results, corrected)
  testthat::expect_equal(
    utils::read.csv(paste0(prefix, "_corrected_summary.csv"))$n_clean,
    c(1, 1)
  )

  clean <- clean_corrected_data(corrected, .9)
  export_workflow_stage(clean, "clean", prefix)
  testthat::expect_equal(readRDS(paste0(prefix, "_clean.rds"))$results, clean)
  testthat::expect_equal(
    utils::read.csv(paste0(prefix, "_clean_data.csv"))$loop,
    c(2, 1)
  )
})
