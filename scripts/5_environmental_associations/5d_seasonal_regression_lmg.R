# =============================================================================
# 5d  Seasonal regressions and relative importance (LMG)
# Paper: Methods 2.6.1-2.6.3; Results 3.3 (Figure 7)
# Joins the matched-year station-month differences (5a) with the weather
# climatologies (5b) and distance to coast (5c). Signed percentage difference =
# 100 x (RS-ML - station-based) / station-based. Each station's warm-season
# (Apr-Sep) and cool-season (Oct-Mar) value is the mean of its six monthly values,
# for the response and for each predictor. Fits one multiple linear regression per
# season (99 stations) of the seasonal difference on minimum RH, low-sun days,
# wind speed, daily temperature range and distance to coast, and partitions R2
# among the predictors with LMG (relaimpo, rela = TRUE). LMG shares describe
# associations, not causal contributions.
# Inputs:  outputs/5_environmental_associations/5a_matched_year_differences/station_month_residuals.csv
#          outputs/5_environmental_associations/5b_weather_climatologies/cimis_core107_weather_climatology_2014_2024.csv
#          outputs/5_environmental_associations/5c_distance_to_coast/station_locations_with_distance_to_coast.csv
# Outputs: outputs/5_environmental_associations/5d_seasonal_regression/
#            station-month and station-season tables, predictor correlations, final_model_data.csv,
#            model_summary.csv, lmg_relative_importance.csv
# Run from the repository root (open ETo-RS-ML.Rproj).
# =============================================================================

options(stringsAsFactors = FALSE)

need_package <- function(package) {
  if (!requireNamespace(package, quietly = TRUE)) {
    stop("Install package '", package, "' before running this script.", call. = FALSE)
  }
}
invisible(lapply(c("dplyr", "relaimpo"), need_package))
library(dplyr)

if (!file.exists("CITATION.cff")) stop("Run this script from the repository root.", call. = FALSE)
metrics_dir <- file.path("outputs", "5_environmental_associations", "5a_matched_year_differences")
weather_dir <- file.path("outputs", "5_environmental_associations", "5b_weather_climatologies")
weather_out_dir <- file.path("outputs", "5_environmental_associations", "5d_seasonal_regression")
contribution_dir <- file.path("outputs", "5_environmental_associations", "5d_seasonal_regression")
dir.create(weather_out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(contribution_dir, recursive = TRUE, showWarnings = FALSE)

residual_path <- file.path(metrics_dir, "station_month_residuals.csv")
weather_path <- file.path(weather_dir, "cimis_core107_weather_climatology_2014_2024.csv")
distance_path <- file.path("outputs", "5_environmental_associations", "5c_distance_to_coast", "station_locations_with_distance_to_coast.csv")
required_paths <- c(residual_path, weather_path, distance_path)
if (!all(file.exists(required_paths))) {
  stop("Missing required input(s):\n", paste(required_paths[!file.exists(required_paths)], collapse = "\n"), call. = FALSE)
}

residuals <- read.csv(residual_path, check.names = FALSE)
weather <- read.csv(weather_path, check.names = FALSE)
distance <- read.csv(distance_path, check.names = FALSE)
residuals$station_id <- as.character(residuals$station_id)
weather$station_id <- as.character(weather$station_id)
distance$station_id <- as.character(distance$station_id)

required_residual_columns <- c(
  "station_id", "month", "station_name", "pm_eto_mm_day", "liu_eto_mm_day",
  "latitude", "longitude", "model_minus_cimis_mm_day"
)
required_weather_columns <- c(
  "station_id", "month", "clearness_index", "pct_low_sun_days", "rh_min_pct",
  "dewpt_depression_c", "wind_ms", "temp_range_c"
)
if (!all(required_residual_columns %in% names(residuals))) {
  stop("Matched residual table is missing required columns.", call. = FALSE)
}
if (!all(required_weather_columns %in% names(weather))) {
  stop("Weather climatology table is missing required columns.", call. = FALSE)
}

station_month <- residuals %>%
  left_join(weather, by = c("station_id", "month")) %>%
  left_join(distance %>% select(station_id, elevation_ft, distance_to_coast_km), by = "station_id") %>%
  mutate(
    percent_difference = 100 * model_minus_cimis_mm_day / pm_eto_mm_day,
    season = ifelse(month %in% 4:9, "Warm season (Apr-Sep)", "Cool season (Oct-Mar)")
  ) %>%
  arrange(as.integer(station_id), month)

if (nrow(station_month) != 107L * 12L || anyDuplicated(station_month[c("station_id", "month")])) {
  stop("Expected one complete 107-by-12 matched residual-weather table.", call. = FALSE)
}
write.csv(
  station_month,
  file.path(weather_out_dir, "station_month_residuals_with_weather_matched_years.csv"),
  row.names = FALSE
)

# One station-season observation is the mean signed percent difference across
# its six calendar months.
predictors <- c(
  "pct_low_sun_days", "clearness_index", "rh_min_pct", "dewpt_depression_c",
  "wind_ms", "temp_range_c", "elevation_ft", "distance_to_coast_km"
)
final_predictors <- c(
  "pct_low_sun_days", "rh_min_pct", "wind_ms", "temp_range_c", "distance_to_coast_km"
)
predictor_labels <- c(
  pct_low_sun_days = "Low-sun days",
  clearness_index = "Clearness index",
  rh_min_pct = "Minimum RH",
  dewpt_depression_c = "Dew-point depression",
  wind_ms = "Wind speed",
  temp_range_c = "Temperature range",
  elevation_ft = "Elevation",
  distance_to_coast_km = "Distance to coast"
)

station_season <- station_month %>%
  group_by(station_id, station_name, latitude, longitude, elevation_ft, distance_to_coast_km, season) %>%
  summarise(
    n_months = n_distinct(month),
    percent_difference = mean(percent_difference, na.rm = TRUE),
    across(all_of(setdiff(predictors, c("elevation_ft", "distance_to_coast_km"))), ~ mean(.x, na.rm = TRUE)),
    .groups = "drop"
  ) %>%
  filter(n_months == 6L) %>%
  mutate(season = factor(season, levels = c("Warm season (Apr-Sep)", "Cool season (Oct-Mar)")))
write.csv(station_season, file.path(contribution_dir, "station_season_percent_difference_and_predictors.csv"), row.names = FALSE)

correlation_rows <- lapply(split(station_season, station_season$season), function(data) {
  matrix <- cor(data[, predictors], use = "pairwise.complete.obs")
  result <- as.data.frame(as.table(matrix), stringsAsFactors = FALSE)
  names(result) <- c("predictor_1", "predictor_2", "correlation")
  result$season <- as.character(data$season[1])
  result[result$predictor_1 != result$predictor_2, ]
})
correlations <- do.call(rbind, correlation_rows)
write.csv(correlations, file.path(contribution_dir, "predictor_correlations_by_season.csv"), row.names = FALSE)

model_data <- station_season %>%
  select(station_id, station_name, season, percent_difference, all_of(final_predictors)) %>%
  filter(if_all(all_of(c("percent_difference", final_predictors)), ~ !is.na(.x)))
write.csv(model_data, file.path(contribution_dir, "final_model_data.csv"), row.names = FALSE)

fit_one_season <- function(data) {
  stats::lm(stats::reformulate(final_predictors, response = "percent_difference"), data = data)
}
models <- lapply(split(model_data, model_data$season), fit_one_season)
model_summary <- do.call(rbind, lapply(names(models), function(season_name) {
  model <- models[[season_name]]
  data.frame(
    season = season_name,
    n_stations = stats::nobs(model),
    r_squared = summary(model)$r.squared,
    adjusted_r_squared = summary(model)$adj.r.squared
  )
}))
write.csv(model_summary, file.path(contribution_dir, "model_summary.csv"), row.names = FALSE)

lmg <- do.call(rbind, lapply(names(models), function(season_name) {
  importance <- relaimpo::calc.relimp(models[[season_name]], type = "lmg", rela = TRUE)$lmg
  data.frame(
    season = season_name,
    predictor = names(importance),
    relative_importance_percent = 100 * as.numeric(importance)
  )
}))
lmg$predictor_label <- unname(predictor_labels[lmg$predictor])
write.csv(lmg, file.path(contribution_dir, "lmg_relative_importance.csv"), row.names = FALSE)


writeLines(
  c(
    "This folder uses matched-year RS-ML versus CIMIS residuals.",
    "Weather predictors are retained from the existing 2014-2024 weather climatology table.",
    "They have not yet been recalculated from daily weather observations restricted to matched station-year-month records."
  ),
  file.path(contribution_dir, "README_matched_years.txt")
)

cat("Wrote matched-year weather and contribution outputs to:\n", weather_out_dir, "\n", contribution_dir, "\n", sep = "")
