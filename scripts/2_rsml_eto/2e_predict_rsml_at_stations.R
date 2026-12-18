# =============================================================================
# 2e  Predict RS-ML ETo at the CIMIS stations
# Paper: Methods 2.3 (RS-ML ETo surface generation) and 2.6.1
# Applies the supplied random forest to the Earth Engine predictor samples at
# the 107 stations (2a) for every year-month 2014-2024, with day of year set to
# the 15th of each month, then averages the predictions into monthly
# climatologies and pairs them with the station-based climatologies (1b).
# Missing satellite samples are audited explicitly.
# Inputs:  outputs/2_rsml_eto/2a_gee_station_predictors/liu_predictors_cimis_core107_monthly_2014_2024.csv
#          outputs/1_station_based_eto/1b_station_climatologies/, 1c_station_locations/
#          LIU_MODEL_DIR/predicted_ET0.RData
# Outputs: outputs/2_rsml_eto/2e_rsml_station_predictions/
#            station-month predictions, monthly climatologies and comparison table,
#            missing-sample audit
# Run from the repository root (open ETo-RS-ML.Rproj).
# =============================================================================

options(stringsAsFactors = FALSE)

if (!requireNamespace("randomForest", quietly = TRUE)) {
  stop("Install randomForest once with install.packages('randomForest'), then rerun.")
}

if (!file.exists("CITATION.cff")) stop("Run this script from the repository root.", call. = FALSE)
derived_dir <- file.path("outputs", "2_rsml_eto", "2e_rsml_station_predictions")
dir.create(derived_dir, recursive = TRUE, showWarnings = FALSE)
benchmark_path <- file.path("outputs", "1_station_based_eto", "1b_station_climatologies", "cimis_statewide_core107_monthly_pm_eto_benchmark_2014_2024.csv")
points_path <- file.path("outputs", "1_station_based_eto", "1c_station_locations", "cimis_statewide_core107_gee_points.csv")
predictor_path <- Sys.getenv(
  "LIU_GEE_PREDICTORS_FILE",
  unset = file.path("outputs", "2_rsml_eto", "2a_gee_station_predictors", "liu_predictors_cimis_core107_monthly_2014_2024.csv")
)
liu_dir <- Sys.getenv("LIU_MODEL_DIR")
model_path <- file.path(liu_dir, "predicted_ET0.RData")

required_paths <- c(benchmark_path, points_path, predictor_path, model_path)
if (!all(file.exists(required_paths))) {
  stop("Missing required file(s):\n", paste(required_paths[!file.exists(required_paths)], collapse = "\n"))
}

predictors <- read.csv(predictor_path, check.names = FALSE)
points <- read.csv(points_path, check.names = FALSE)
benchmark <- read.csv(benchmark_path, check.names = FALSE)

predictors$station_id <- as.character(predictors$station_id)
points$station_id <- as.character(points$station_id)
benchmark$station_id <- as.character(benchmark$station_id)

needed_columns <- c("station_id", "year", "month", "yDate", "temp_day", "temp_night", "lat")
if (!all(needed_columns %in% names(predictors))) {
  stop("GEE predictor CSV is missing: ", paste(setdiff(needed_columns, names(predictors)), collapse = ", "))
}

# Create the full expected grid and retain an audit record for the one MODIS gap.
expected <- expand.grid(
  station_id = points$station_id,
  year = 2014:2024,
  month = 1:12,
  stringsAsFactors = FALSE
)
sample_key <- paste(predictors$station_id, predictors$year, predictors$month)
expected_key <- paste(expected$station_id, expected$year, expected$month)
missing_samples <- expected[!expected_key %in% sample_key, ]
write.csv(
  missing_samples,
  file.path(derived_dir, "liu_core107_missing_modis_station_months.csv"),
  row.names = FALSE
)

if (nrow(predictors) != nrow(expected) - nrow(missing_samples) ||
    anyDuplicated(sample_key)) {
  stop("Unexpected GEE sample-table row count or duplicate station-months. Inspect the export.")
}

load(model_path)
if (!exists("train.forest")) stop("Saved model object train.forest was not found.")

# Use the exact predictor names and order in Liu's stored random forest.
model_input <- data.frame(
  temp.day = predictors$temp_day,
  temp.night = predictors$temp_night,
  yDate = predictors$yDate,
  lat = predictors$lat
)
predictors$liu_eto_mm_day <- as.numeric(predict(train.forest, newdata = model_input))

write.csv(
  predictors,
  file.path(derived_dir, "liu_core107_station_month_predictions_2014_2024.csv"),
  row.names = FALSE
)

# The CIMIS benchmark is a calendar-month climatology. Match that construction:
# average Liu predictions across all available years for each station and month.
liu_climatology <- aggregate(
  liu_eto_mm_day ~ station_id + month,
  data = predictors,
  FUN = mean
)
liu_year_count <- aggregate(year ~ station_id + month, data = predictors, FUN = length)
names(liu_year_count)[3] <- "years_in_liu_climatology"
liu_climatology <- merge(liu_climatology, liu_year_count, by = c("station_id", "month"))

comparison <- merge(
  benchmark,
  liu_climatology,
  by = c("station_id", "month"),
  all.x = TRUE,
  sort = FALSE
)
comparison$model_minus_cimis_mm_day <- comparison$liu_eto_mm_day - comparison$pm_eto_mm_day
comparison <- comparison[order(as.integer(comparison$station_id), comparison$month), ]

if (nrow(comparison) != 107L * 12L || anyNA(comparison$liu_eto_mm_day)) {
  stop("Expected a complete 1,284-row climatological comparison table.")
}

write.csv(
  comparison,
  file.path(derived_dir, "liu_vs_cimis_core107_monthly_climatology_comparison.csv"),
  row.names = FALSE
)

errors <- comparison$model_minus_cimis_mm_day
overall_summary <- data.frame(
  station_month_pairs = nrow(comparison),
  mean_bias_mm_day = mean(errors),
  mean_absolute_error_mm_day = mean(abs(errors)),
  rmse_mm_day = sqrt(mean(errors^2)),
  pearson_r = cor(comparison$liu_eto_mm_day, comparison$pm_eto_mm_day),
  modis_gap_filled_station_months = sum(predictors$original_lst_available == 0),
  unresolved_modis_station_months = nrow(missing_samples)
)
write.csv(
  overall_summary,
  file.path(derived_dir, "liu_vs_cimis_core107_overall_summary.csv"),
  row.names = FALSE
)

cat("Predicted", nrow(predictors), "station-months with Liu's saved forest.\n")
cat("Created", nrow(comparison), "CIMIS-vs-Liu climatological comparisons.\n")
print(overall_summary)
