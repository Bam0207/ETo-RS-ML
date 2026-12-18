# =============================================================================
# 3a  Sample the RS-ML surfaces at the CIMIS stations
# Paper: Methods 2.4 (Station-point agreement); Results 3.1
# Samples the final 1-km RS-ML monthly surfaces (2f) at the exact CIMIS station
# locations, keeps finite raster values only, pairs them with the station-based
# climatologies (1b), and summarizes agreement. Two stations fall on MODIS pixels
# masked as water and have no RS-ML value, leaving 105 stations and 1,260
# station-month pairs: the station-point comparison reported in the paper.
# Inputs:  outputs/2_rsml_eto/2f_rsml_surfaces/
#          outputs/1_station_based_eto/1b_station_climatologies/, 1c_station_locations/
# Outputs: outputs/3_station_point_agreement/3a_rsml_surfaces_at_stations/
#            station sampling audit, monthly comparison table, overall summary
# Run from the repository root (open ETo-RS-ML.Rproj).
# =============================================================================

options(stringsAsFactors = FALSE)

need_package <- function(package) {
  if (!requireNamespace(package, quietly = TRUE)) {
    stop("Install the R package '", package, "' and rerun.", call. = FALSE)
  }
}

need_package("sf")
need_package("terra")

if (!file.exists("CITATION.cff")) stop("Run this script from the repository root.", call. = FALSE)
derived_dir <- file.path("outputs", "3_station_point_agreement", "3a_rsml_surfaces_at_stations")
dir.create(derived_dir, recursive = TRUE, showWarnings = FALSE)
raster_dir <- file.path("outputs", "2_rsml_eto", "2f_rsml_surfaces")

benchmark_path <- file.path(
  "outputs", "1_station_based_eto", "1b_station_climatologies", "cimis_statewide_core107_monthly_pm_eto_benchmark_2014_2024.csv"
)
locations_path <- file.path(
  "outputs", "1_station_based_eto", "1c_station_locations", "cimis_statewide_core107_station_locations.csv"
)
pair_output_path <- file.path(
  derived_dir, "liu_vs_cimis_core107_surface105_monthly_comparison.csv"
)
station_audit_path <- file.path(
  derived_dir, "liu_surface_sampling_station_audit.csv"
)
summary_output_path <- file.path(
  derived_dir, "liu_vs_cimis_core107_surface105_overall_summary.csv"
)

required_paths <- c(benchmark_path, locations_path, raster_dir)
if (!all(file.exists(required_paths))) {
  stop(
    "Missing required input(s):\n",
    paste(required_paths[!file.exists(required_paths)], collapse = "\n"),
    call. = FALSE
  )
}

month_names <- month.abb
raster_paths <- file.path(
  raster_dir,
  paste0("liu_rs_ml_eto_climatology_", month_names, "_2014_2024.tif")
)
if (!all(file.exists(raster_paths))) {
  stop(
    "Missing monthly RS-ML raster(s):\n",
    paste(raster_paths[!file.exists(raster_paths)], collapse = "\n"),
    call. = FALSE
  )
}

benchmark <- read.csv(benchmark_path, check.names = FALSE)
locations <- read.csv(locations_path, check.names = FALSE)
benchmark$station_id <- as.character(benchmark$station_id)
locations$station_id <- as.character(locations$station_id)

required_benchmark <- c("station_id", "month", "pm_eto_mm_day")
required_locations <- c("station_id", "station_name_official", "latitude", "longitude")
if (!all(required_benchmark %in% names(benchmark))) {
  stop("Benchmark file is missing: ", paste(setdiff(required_benchmark, names(benchmark)), collapse = ", "), call. = FALSE)
}
if (!all(required_locations %in% names(locations))) {
  stop("Location file is missing: ", paste(setdiff(required_locations, names(locations)), collapse = ", "), call. = FALSE)
}
if (nrow(benchmark) != 107L * 12L || length(unique(benchmark$station_id)) != 107L) {
  stop("Expected 107 stations and 1,284 benchmark station-month rows.", call. = FALSE)
}

rasters <- lapply(raster_paths, terra::rast)
template <- rasters[[1]]
if (!all(vapply(rasters, function(x) terra::compareGeom(template, x, stopOnError = FALSE), logical(1)))) {
  stop("The twelve RS-ML rasters do not share one grid.", call. = FALSE)
}
if (terra::nlyr(template) != 1L) stop("Each monthly raster must have exactly one layer.", call. = FALSE)

# Disable network grid downloads so this transformation remains reproducible
# on machines without internet access. EPSG:3310 is the raster CRS.
sf::sf_proj_network(FALSE)
station_sf <- sf::st_as_sf(
  locations,
  coords = c("longitude", "latitude"),
  crs = 4326,
  remove = FALSE
)
station_sf <- sf::st_transform(station_sf, 3310)
station_points <- terra::vect(station_sf)

surface_samples <- do.call(rbind, lapply(seq_along(rasters), function(i) {
  sampled <- terra::extract(rasters[[i]], station_points, method = "simple", ID = FALSE)
  data.frame(
    station_id = locations$station_id,
    month = i,
    rsml_surface_eto_mm_day = as.numeric(sampled[, 1]),
    stringsAsFactors = FALSE
  )
}))

comparison <- merge(
  benchmark,
  surface_samples,
  by = c("station_id", "month"),
  all.x = TRUE,
  sort = FALSE
)
comparison <- merge(
  comparison,
  locations[, c("station_id", "station_name_official")],
  by = "station_id",
  all.x = TRUE,
  sort = FALSE
)
comparison <- comparison[order(as.integer(comparison$station_id), comparison$month), ]
comparison$has_surface_value <- is.finite(comparison$rsml_surface_eto_mm_day)
comparison$surface_minus_cimis_mm_day <- ifelse(
  comparison$has_surface_value,
  comparison$rsml_surface_eto_mm_day - comparison$pm_eto_mm_day,
  NA_real_
)

station_audit <- do.call(rbind, lapply(split(comparison, comparison$station_id), function(x) {
  data.frame(
    station_id = x$station_id[1],
    station_name_official = x$station_name_official[1],
    n_surface_months = sum(x$has_surface_value),
    has_all_12_surface_months = all(x$has_surface_value),
    stringsAsFactors = FALSE
  )
}))
station_audit <- station_audit[order(as.integer(station_audit$station_id)), ]

paired <- comparison[comparison$has_surface_value, ]
if (!nrow(paired)) stop("No finite raster values were sampled at CIMIS stations.", call. = FALSE)

errors <- paired$surface_minus_cimis_mm_day
summary_metrics <- data.frame(
  comparison_type = "final statewide RS-ML raster sampled at exact CIMIS station pixel",
  candidate_core_stations = nrow(station_audit),
  retained_surface_stations = sum(station_audit$has_all_12_surface_months),
  excluded_stations_no_complete_surface = sum(!station_audit$has_all_12_surface_months),
  station_month_pairs = nrow(paired),
  mean_bias_mm_day = mean(errors),
  mean_absolute_error_mm_day = mean(abs(errors)),
  rmse_mm_day = sqrt(mean(errors^2)),
  pearson_r = cor(paired$rsml_surface_eto_mm_day, paired$pm_eto_mm_day),
  pbias_percent = 100 * sum(errors) / sum(paired$pm_eto_mm_day),
  stringsAsFactors = FALSE
)

write.csv(comparison, pair_output_path, row.names = FALSE)
write.csv(station_audit, station_audit_path, row.names = FALSE)
write.csv(summary_metrics, summary_output_path, row.names = FALSE)

cat("Surface sampling complete.\n")
cat("Retained stations:", summary_metrics$retained_surface_stations, "of", summary_metrics$candidate_core_stations, "\n")
cat("Station-month pairs:", summary_metrics$station_month_pairs, "\n")
print(summary_metrics)
cat("\nStations without values for all twelve rasters:\n")
print(station_audit[!station_audit$has_all_12_surface_months, c("station_id", "station_name_official", "n_surface_months")])
