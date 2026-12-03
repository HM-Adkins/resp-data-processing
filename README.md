# resp-data-processing
Process respirometry data for use in analyses. Filter raw respiration rates based on a r-squared threshold and correct for background respiration.

Use `run_pipeline()` to prepare data and run regressions for concentration
input:

```r
box::use(./pipeline[run_pipeline])

result <- run_pipeline(
  data, data_type = "concentration", experiment = 18,
  start_time = "2023-07-26 09:00:00",
  end_time = "2023-07-26 16:30:00",
  tz = "America/Chicago", date_format = "%m/%d/%Y/%I:%M:%S %p",
  bin_size = NULL
)
```

Set `data_type = "rate"` for rate data. Pass `chamber_numbers` to select a
subset; omitting it keeps all chambers. For concentration data, set `bin_size`
to a positive whole number to average observations before regression; `NULL`
uses unbinned observations. Rate data do not use `bin_size`.
Concentration regressions require positive whole wet weight and respiration
volume for experimental chambers, and positive chamber volume for controls.
Rate input must contain a `Loop` column with whole-number loop identifiers.
Blank or missing values remain `NA`; other invalid values produce an error.
Prepared rate chambers retain these as `loop`, and concentration regression
chambers retain the loop number derived from each measurement phase. These
identifiers are available for later matching; background correction is not
implemented yet.

The result contains `located`, `metadata`, `experimental`, `chambers`, and
`regression`. The regression result contains `regression_points`,
`measure_stats`, `chamber_list`, and `bin_size`; it is `NULL` for rate data.
Correction is not yet run by the pipeline. Use `prepare_data()` separately
when preparation without regression is needed.

Run R² quality control independently on prepared rate chambers or on the
regression chambers for concentration data:

```r
box::use(./filter[process_quality_control])

# After run_pipeline() with rate data:
quality <- process_quality_control(result$chambers, result$metadata, 0.9)

# After run_pipeline() with concentration data:
quality <- process_quality_control(
  result$regression$chamber_list, result$metadata, 0.9
)
```

Quality control returns all chambers with `r2_quality` flags, a separate
`filtered_chambers` list containing only passing rows, and a per-chamber
summary. Controls are included. Missing R² and values below the threshold do
not pass; values equal to the threshold pass. This step does not filter negative
MO2 or perform background correction.

Plot prepared concentration chambers, raw MO2, or R² quality diagnostics
independently:

```r
box::use(./plots[plot_raw_instrument_data, plot_raw_data,
                plot_raw_control_data, plot_quality_diagnostics])

# Concentration input after run_pipeline():
plot_raw_instrument_data(result$chambers, output_file = "output/o2.pdf")
plot_raw_data(result$regression$chamber_list, result$metadata)
plot_raw_control_data(result$regression$chamber_list, result$metadata)
plot_quality_diagnostics(quality, output_file = "output/quality.pdf")
```

For rate input, pass `result$chambers` instead of
`result$regression$chamber_list` to the raw MO2 plots. Experimental and control
MO2 are plotted separately because their units differ. Plots are drawn on the
current graphics device and optionally saved to PDF. Panels with no finite
time/measurement pairs are marked; a plot with no finite pairs errors.

To save preparation and run regression later:

```r
box::use(./pipeline[run_pipeline, resume_regressions])

prepared <- run_pipeline(
  data, "concentration", experiment = 18,
  start_time = "2023-07-26 09:00:00",
  end_time = "2023-07-26 16:30:00",
  tz = "America/Chicago", date_format = "%m/%d/%Y/%I:%M:%S %p",
  run_regression = FALSE, export_path = "output/experiment18"
)

regression <- resume_regressions(
  "output/experiment18_prepared.rds", bin_size = 10,
  export_path = "output/experiment18"
)
```

`export_path` is a file prefix; its directory is created if needed. Preparation
writes `_metadata.csv`, `_experimental.csv`, and `_prepared.rds`. Regression
writes `_regression_points.csv`, `_measure_stats.csv`, and `_regression.rds`.
Existing files with those names are overwritten; files from stages that do not
run are not removed. Use a new prefix to avoid confusing older exports with the
current run. RDS checkpoints preserve the complete stage results; only
concentration preparation checkpoints can be resumed for regression. Omit
`export_path` to write no files.
