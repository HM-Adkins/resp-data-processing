# resp-data-processing
Process respirometry data for use in analyses. Filter raw respiration rates based on a r-squared threshold and correct for background respiration.

To prepare either concentration or rate observations, load the pipeline as a
`box` module and pass an input data frame:

```r
box::use(./pipeline[prepare_data])

prepared <- prepare_data(
  data, data_type = "concentration", experiment = 18,
  start_time = "2023-07-26 09:00:00",
  end_time = "2023-07-26 16:30:00",
  tz = "America/Chicago", date_format = "%m/%d/%Y/%I:%M:%S %p"
)
```

Set `data_type = "rate"` for rate data. Pass `chamber_numbers` to select a
subset; omitting it keeps all chambers. The result contains `located`,
`descriptive`, `experimental`, and `chambers`. Regression and correction are
not run by this preparation step.
