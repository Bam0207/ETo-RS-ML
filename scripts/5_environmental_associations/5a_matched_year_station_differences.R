# =============================================================================
# 5a  Matched-year station differences
# Paper: Methods 2.6.1 (Seasonal station-level difference)
# Pairs station-based and RS-ML ETo (predicted at the station, 2e) by station,
# year and calendar month, keeping only station-year-months that meet the 80%
# daily-coverage rule (Section 2.2), then averages the matched values into
# station-month climatologies for both products and computes statewide agreement
# metrics. These station-month differences are the response in the seasonal
# regressions (5d).
# Inputs:  outputs/1_station_based_eto/1c_station_locations/, 1a_cimis_daily_eto/ (coverage table)
#          outputs/2_rsml_eto/2e_rsml_station_predictions/liu_core107_station_month_predictions_2014_2024.csv
# Outputs: outputs/5_environmental_associations/5a_matched_year_differences/
#            station_month_residuals.csv and matched-year agreement metrics
# Run from the repository root (open ETo-RS-ML.Rproj).
# =============================================================================

options(stringsAsFactors = FALSE)

if (!requireNamespace("dplyr", quietly = TRUE)) {
  stop("Install package 'dplyr' before running this script.", call. = FALSE)
}
library(dplyr)

if (!file.exists("CITATION.cff")) stop("Run this script from the repository root.", call. = FALSE)
output_dir <- file.path("outputs", "5_environmental_associations", "5a_matched_year_differences")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

locations_path <- file.path("outputs", "1_station_based_eto", "1c_station_locations", "cimis_statewide_core107_station_locations.csv")
coverage_path <- file.path("outputs", "1_station_based_eto", "1a_cimis_daily_eto", "cimis_statewide_station_month_year_coverage.csv")
predictions_path <- file.path("outputs", "2_rsml_eto", "2e_rsml_station_predictions", "liu_core107_station_month_predictions_2014_2024.csv")
required_paths <- c(locations_path, coverage_path, predictions_path)
if (!all(file.exists(required_paths))) {
  stop(
    "Missing required input(s):\n",
    paste(required_paths[!file.exists(required_paths)], collapse = "\n"),
    call. = FALSE
  )
}

locations <- read.csv(locations_path, check.names = FALSE)
coverage <- read.csv(coverage_path, check.names = FALSE)
predictions <- read.csv(predictions_path, check.names = FALSE)

locations$station_id <- as.character(locations$station_id)
coverage$station_id <- as.character(coverage$station_id)
predictions$station_id <- as.character(predictions$station_id)

required_location_columns <- c("station_id", "station_name", "cimis_region", "latitude", "longitude")
required_coverage_columns <- c(
  "station_id", "year", "month", "valid_daily_observations",
  "mean_pm_eto_mm_day", "month_year_80_percent_complete"
)
required_prediction_columns <- c("station_id", "year", "month", "liu_eto_mm_day")
if (!all(required_location_columns %in% names(locations))) {
  stop("Station-location file is missing required columns.", call. = FALSE)
}
if (!all(required_coverage_columns %in% names(coverage))) {
  stop("CIMIS coverage file is missing required columns.", call. = FALSE)
}
if (!all(required_prediction_columns %in% names(predictions))) {
  stop("RS-ML prediction file is missing required columns.", call. = FALSE)
}

core_station_ids <- unique(locations$station_id)
if (length(core_station_ids) != 107L || anyDuplicated(locations$station_id)) {
  stop("Expected exactly 107 unique screened CIMIS stations.", call. = FALSE)
}

# Retain one CIMIS station-year-month only when it met the pre-established
# 80% daily PM ETo completeness rule. The existing coverage table already
# reflects the eight-year-per-calendar-month station-screening rule.
eligible_cimis <- coverage %>%
  filter(
    station_id %in% core_station_ids,
    month_year_80_percent_complete %in% TRUE
  ) %>%
  select(
    station_id, year, month, mean_pm_eto_mm_day,
    valid_daily_observations
  )

if (anyDuplicated(eligible_cimis[c("station_id", "year", "month")])) {
  stop("Duplicate eligible CIMIS station-year-month records found.", call. = FALSE)
}
if (anyDuplicated(predictions[c("station_id", "year", "month")])) {
  stop("Duplicate RS-ML station-year-month predictions found.", call. = FALSE)
}

# Inner join enforces the matched-year comparison: both products must be
# available for exactly the same station, year, and month. Predictions with
# documented filled MODIS LST inputs are retained, consistent with the saved
# RS-ML prediction table and the original matched benchmark.
matched_records <- eligible_cimis %>%
  inner_join(
    predictions %>% select(station_id, year, month, liu_eto_mm_day),
    by = c("station_id", "year", "month")
  ) %>%
  arrange(as.integer(station_id), year, month)

unmatched_eligible <- eligible_cimis %>%
  anti_join(predictions %>% select(station_id, year, month), by = c("station_id", "year", "month")) %>%
  mutate(exclusion_reason = "No RS-ML station-month prediction") %>%
  arrange(as.integer(station_id), year, month)

if (nrow(matched_records) != 13628L || n_distinct(matched_records$station_id) != 107L) {
  stop(
    "Expected 13,628 matched station-year-month records across 107 stations; found ",
    nrow(matched_records), " records across ", n_distinct(matched_records$station_id), " stations.",
    call. = FALSE
  )
}
if (nrow(unmatched_eligible) != 1L) {
  stop("Expected one eligible CIMIS record without an RS-ML prediction; found ", nrow(unmatched_eligible), ".", call. = FALSE)
}

write.csv(
  matched_records,
  file.path(output_dir, "matched_station_year_month_records.csv"),
  row.names = FALSE
)
write.csv(
  unmatched_eligible,
  file.path(output_dir, "matched_year_pairing_exclusions.csv"),
  row.names = FALSE
)

# First average within each station-month across only the matched years. Each
# of the resulting 1,284 station-month climatologies is then equally weighted
# in the statewide metrics below; raw station-year-month records are not pooled
# directly for the reportable MBE, MAE, RMSE, or correlation.
station_month_base <- matched_records %>%
  group_by(station_id, month) %>%
  summarise(
    pm_eto_mm_day = mean(mean_pm_eto_mm_day),
    liu_eto_mm_day = mean(liu_eto_mm_day),
    years_in_matched_climatology = n_distinct(year),
    valid_daily_observations = sum(valid_daily_observations),
    .groups = "drop"
  ) %>%
  left_join(
    locations %>% select(station_id, station_name, cimis_region, latitude, longitude),
    by = "station_id"
  ) %>%
  mutate(model_minus_cimis_mm_day = liu_eto_mm_day - pm_eto_mm_day) %>%
  arrange(as.integer(station_id), month)

if (nrow(station_month_base) != 107L * 12L ||
    anyDuplicated(station_month_base[c("station_id", "month")]) ||
    anyNA(station_month_base$pm_eto_mm_day) || anyNA(station_month_base$liu_eto_mm_day)) {
  stop("Expected a complete 1,284-row matched-year station-month comparison table.", call. = FALSE)
}

climatologies <- station_month_base %>%
  select(
    station_id, month, pm_eto_mm_day, liu_eto_mm_day,
    years_in_matched_climatology, valid_daily_observations,
    station_name, cimis_region, model_minus_cimis_mm_day
  )
write.csv(
  climatologies,
  file.path(output_dir, "matched_year_station_month_climatologies.csv"),
  row.names = FALSE
)

station_month <- station_month_base %>%
  mutate(
    absolute_error_mm_day = abs(model_minus_cimis_mm_day),
    absolute_percentage_error_percent = ifelse(
      pm_eto_mm_day > 0,
      100 * absolute_error_mm_day / pm_eto_mm_day,
      NA_real_
    ),
    month_name = month.abb[month]
  ) %>%
  select(
    station_id, month, pm_eto_mm_day, liu_eto_mm_day,
    years_in_matched_climatology, valid_daily_observations,
    station_name, cimis_region, model_minus_cimis_mm_day,
    latitude, longitude, absolute_error_mm_day,
    absolute_percentage_error_percent, month_name
  )
write.csv(
  station_month,
  file.path(output_dir, "station_month_residuals.csv"),
  row.names = FALSE
)

metrics <- function(data) {
  observed <- data$pm_eto_mm_day
  predicted <- data$liu_eto_mm_day
  error <- predicted - observed
  mape_ok <- observed > 0
  data.frame(
    n_pairs = length(observed),
    mean_cimis_pm_eto_mm_day = mean(observed),
    mean_rsml_eto_mm_day = mean(predicted),
    mbe_mm_day = mean(error),
    mae_mm_day = mean(abs(error)),
    rmse_mm_day = sqrt(mean(error^2)),
    mape_percent = if (any(mape_ok)) mean(abs(error[mape_ok] / observed[mape_ok])) * 100 else NA_real_,
    pbias_percent = 100 * sum(error) / sum(observed),
    pearson_r = cor(observed, predicted),
    r_squared = cor(observed, predicted)^2
  )
}

metrics_by_group <- function(data, group_column) {
  split_data <- split(data, data[[group_column]])
  result <- lapply(split_data, function(group_data) {
    cbind(group_data[1, group_column, drop = FALSE], metrics(group_data))
  })
  rownames(result) <- NULL
  do.call(rbind, result)
}

overall_metrics <- metrics(station_month)
monthly_metrics <- metrics_by_group(station_month, "month")
station_metrics <- metrics_by_group(station_month, "station_id")
write.csv(overall_metrics, file.path(output_dir, "station_metrics_overall.csv"), row.names = FALSE)
write.csv(monthly_metrics, file.path(output_dir, "station_metrics_by_month.csv"), row.names = FALSE)
write.csv(station_metrics, file.path(output_dir, "station_metrics_by_station.csv"), row.names = FALSE)

station_map_summary <- station_month %>%
  group_by(station_id, latitude, longitude) %>%
  summarise(
    pm_eto_mm_day = mean(pm_eto_mm_day),
    liu_eto_mm_day = mean(liu_eto_mm_day),
    mean_bias_mm_day = mean(model_minus_cimis_mm_day),
    mean_mae_mm_day = mean(absolute_error_mm_day),
    .groups = "drop"
  ) %>%
  select(
    station_id, pm_eto_mm_day, liu_eto_mm_day,
    mean_bias_mm_day, mean_mae_mm_day, latitude, longitude
  )
write.csv(station_map_summary, file.path(output_dir, "station_map_summary.csv"), row.names = FALSE)

writeLines(
  c(
    "Matched-year station metrics rebuild",
    "CIMIS station-year-month records require >=80% daily PM ETo coverage.",
    "RS-ML and CIMIS are paired by station, year, and month before climatological averaging.",
    "Reportable statewide metrics use equally weighted station-month climatologies, not pooled raw records.",
    sprintf("Matched records: %d", nrow(matched_records)),
    sprintf("Station-month climatologies: %d", nrow(station_month)),
    sprintf("MBE: %.6f mm/day", overall_metrics$mbe_mm_day),
    sprintf("MAE: %.6f mm/day", overall_metrics$mae_mm_day),
    sprintf("RMSE: %.6f mm/day", overall_metrics$rmse_mm_day),
    sprintf("Pearson r: %.6f", overall_metrics$pearson_r)
  ),
  file.path(output_dir, "README_matched_year_station_metrics.txt")
)

cat("Wrote matched-year station metrics to:\n", normalizePath(output_dir), "\n", sep = "")
print(overall_metrics)
