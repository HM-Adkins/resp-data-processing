# resp-data-processing

Prepare, inspect, assess, regress and correct respirometry data in explicit,
restartable stages. No quality-control or background-correction stage removes
observations; only the final cleaning step removes low-R2 and negative corrected
MO2 rows.

## 1. Prepare and inspect rate data first

Prepare rate data without regression, plot it, and save the prepared tables and
checkpoint. Each stage's `export_path` is a prefix; use a different prefix for
each stage so earlier records are not overwritten.

```r
box::use(
  ./pipeline[run_pipeline, export_workflow_stage],
  ./plots[plot_raw_data, plot_raw_control_data]
)

rate <- run_pipeline(
  rate_input, data_type = "rate", experiment = 18,
  start_time = "2023-07-26 09:00:00",
  end_time = "2023-07-26 16:30:00",
  tz = "America/Chicago", date_format = "%m/%d/%Y/%I:%M:%S %p",
  run_regression = FALSE, export_path = "output/exp18_rate"
)
plot_raw_data(rate$chambers, rate$metadata,
              output_file = "output/exp18_rate_raw_data.pdf")
plot_raw_control_data(rate$chambers, rate$metadata,
                      output_file = "output/exp18_rate_raw_control_data.pdf")
```

Preparation writes metadata, experimental rows, flattened chamber data and an
RDS checkpoint. The RDS preserves the full result for later work.

## 2. Assess rate R2 and negative MO2

This step flags every row and reports each chamber's pass/low/missing R2 counts,
percentages and negative/missing raw MO2 counts. Its `filtered_chambers` is a
convenience view of passing rows; the flagged source data remain unchanged.

```r
box::use(./filter[process_quality_control],
         ./plots[plot_quality_diagnostics])

rate_quality <- process_quality_control(rate$chambers, rate$metadata, 0.9)
plot_quality_diagnostics(rate_quality,
                         output_file = "output/exp18_rate_quality.pdf")
export_workflow_stage(rate_quality, "quality", "output/exp18_rate_qc")
```

Use the per-chamber low-R2 percentages to decide which chambers need
concentration regressions. The diagnostics show R2 against time and uncorrected
MO2 (mg O2/chamber/hr), colored by chamber, plus an R2 histogram and stacked
per-chamber counts. The red line marks the selected threshold (0.9 by default).
Equality with the threshold passes; percentages are in the summary.

## 3. Prepare concentration data and compare regressions

Only prepare concentration data when regressions are needed. Inspect its oxygen
plots first and retain the stage checkpoint. Then compare unbinned regressions
with the requested bin sizes. The comparison includes regression-point
concentrations, calculated rates, R2 results and per-chamber summaries for each
variant. The summary reports pass/low counts and percentages at the 0.9
threshold and, by default, also at 0.85 (`extra_r2_thresholds`).

```r
box::use(./pipeline[prepare_data, compare_regression_quality, export_stage,
                    export_workflow_stage],
         ./plots[plot_raw_instrument_data, plot_regression_points,
                 plot_raw_data, plot_raw_control_data, plot_quality_diagnostics])

concentration <- prepare_data(
  concentration_input, "concentration", 18,
  "2023-07-26 09:00:00", "2023-07-26 16:30:00",
  "America/Chicago", "%m/%d/%Y/%I:%M:%S %p"
)
plot_raw_instrument_data(concentration$chambers,
                          output_file = "output/exp18_concentration_raw.pdf")
export_stage(concentration, "prepared", "concentration",
             "output/exp18_concentration")

comparison <- compare_regression_quality(concentration, c(5, 10, 20), 0.9)
plot_regression_points(comparison$variants$bin_10,
                       output_file = "output/exp18_bin10_points.pdf")
plot_raw_data(comparison$variants$bin_10$chamber_list, concentration$metadata,
              output_file = "output/exp18_bin10_rates.pdf")
plot_raw_control_data(comparison$variants$bin_10$chamber_list,
                      concentration$metadata,
                      output_file = "output/exp18_bin10_control_rates.pdf")
plot_quality_diagnostics(comparison$quality$bin_10,
                         output_file = "output/exp18_bin10_quality.pdf")
export_workflow_stage(comparison, "comparison", "output/exp18_regressions")
```

In the regression-point plots, points in measure periods with R2 below 0.9 are
red (`r2_threshold` changes this).

Choose the unbinned or binned result to continue. Each selected result retains
its `loop`, so it can be matched to the rate data. To save concentration
preparation separately, call `export_stage()` with stage `"prepared"` and
data type `"concentration"`, or use `run_pipeline(..., run_regression = FALSE,
export_path = ...)`. Concentration regressions and comparisons can be repeated
from the saved preparation RDS with `resume_regressions()`.

## 4. Select rate sources, then correct controls

Replace only the chambers for which concentration regression results were
selected. Control analysis is intentionally a separate, explicit action: run it
for every selected regression-derived control before correction. It applies the
legacy procedure (low-R2 slopes become zero; fewer than three qualifying points
means negligible background; otherwise choose a linear time trend at R2 >= 0.6
or the mean). Inspect and save those results before using them.

```r
box::use(./correct[select_rate_sources, analyze_control_chambers,
                   correct_background, clean_corrected_data],
         ./pipeline[export_workflow_stage],
         ./plots[plot_control_analysis, plot_corrected_data])

selected <- select_rate_sources(
  rate$chambers,
  list(CH3 = comparison$variants$bin_10$chamber_list$CH3,
       CH6 = comparison$variants$bin_10$chamber_list$CH6),
  rate$metadata
)

# Do this explicitly for each selected regression-derived control.
control <- analyze_control_chambers(
  list(CH6 = selected$CH6), rate$metadata, r2_threshold = 0.85
)
plot_control_analysis(control,
                      output_file = "output/exp18_control.pdf")
export_workflow_stage(control, "control", "output/exp18_control")

corrected <- correct_background(
  selected, rate$metadata, control_analysis = control, by_trough = TRUE
)
plot_corrected_data(corrected,
                    output_file = "output/exp18_corrected.pdf")
export_workflow_stage(corrected, "corrected", "output/exp18_corrected")
```

For rate-source controls, omit them from `control_analysis`; their original
rates are used directly. A regression-derived control without explicit
analysis is an error. When `by_trough = TRUE`, chambers 1-4 and 5-8 are separate
troughs, and each trough must have exactly one control. Otherwise all controls
are averaged per matching loop. Control and experimental data are joined by
loop identifiers, not row order. Every experimental loop must have a matching
control measurement. Rows with negative corrected MO2 are flagged and retained.

## 5. Save the final clean data

Cleaning keeps only finite R2 values at or above the threshold and finite,
nonnegative corrected MO2. Original negative MO2 is not itself an exclusion
criterion.

```r
clean <- clean_corrected_data(corrected, r2_threshold = 0.9)
export_workflow_stage(clean, "clean", "output/exp18_final")
```

Each workflow-stage export writes stage-labelled CSV table(s) and a full RDS
checkpoint. Plot functions draw to the current graphics device; the examples above
also save each plot as a PDF by passing `output_file`.

## Input and environment

Rate inputs require a whole-number `Loop` column, `Time sec`, datetime, chamber
metadata, and chamber-specific MO2, slope and R2 columns. Concentration inputs
require datetime, phase, chamber metadata and chamber-specific oxygen columns.
Missing or blank measurements remain `NA`; other invalid numeric values error.

Create the supplied conda environment with
`conda env create -f resp-processing-env.yml`. Tests use `testthat`.
