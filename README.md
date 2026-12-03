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

The result contains `located`, `metadata`, `experimental`, `chambers`, and
`regression`. The regression result contains `regression_points`,
`measure_stats`, `chamber_list`, and `bin_size`; it is `NULL` for rate data.
Correction is not yet run by the pipeline. Use `prepare_data()` separately
when preparation without regression is needed.
