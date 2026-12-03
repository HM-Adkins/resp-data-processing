# resp-data-processing
Process respirometry data for use in analyses. Filter raw respiration rates based on a r-squared threshold and correct for background respiration.

`pipeline.R` contains a temporary example that expects an existing `data` frame
and uses hardcoded settings. To use `prepare_data()` separately, run the
`box::use()` imports and the `prepare_data` function definition from
`pipeline.R`, then pass an input data frame:

```r
prepared <- prepare_data(
  data, data_type = "concentration", experiment = 18,
  start_time = "2023-07-26 09:00:00",
  end_time = "2023-07-26 16:30:00",
  tz = "America/Chicago", date_format = "%m/%d/%Y/%I:%M:%S %p"
)
```

Set `data_type = "rate"` for rate data. Pass `chamber_numbers` to select a
subset; omitting it keeps all chambers. The result contains `located`,
`metadata`, `experimental`, and `chambers`. Regression and correction are
not run by this preparation step.
