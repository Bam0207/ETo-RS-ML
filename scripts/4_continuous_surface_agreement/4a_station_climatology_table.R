# =============================================================================
# 4a  Station climatology table with coordinates
# Paper: Methods 2.5 (Continuous surface agreement)
# Exports one clean table of the 107 stations' monthly station-based ETo
# climatologies with longitude and latitude (EPSG:4326), the source for the
# interpolation inputs (4b).
# Inputs:  outputs/2_rsml_eto/2e_rsml_station_predictions/liu_vs_cimis_core107_monthly_climatology_comparison.csv
#          outputs/1_station_based_eto/1c_station_locations/cimis_statewide_core107_station_locations.csv
# Outputs: outputs/4_continuous_surface_agreement/4a_station_climatology_table/
#            core107_station_monthly_eto_climatologies_with_coordinates.csv
# Run from the repository root (open ETo-RS-ML.Rproj).
# =============================================================================

options(stringsAsFactors = FALSE)

if (!file.exists("CITATION.cff")) stop("Run this script from the repository root.", call. = FALSE)
derived_dir <- file.path("outputs", "4_continuous_surface_agreement", "4a_station_climatology_table")
dir.create(derived_dir, recursive = TRUE, showWarnings = FALSE)
comparison_path <- file.path("outputs", "2_rsml_eto", "2e_rsml_station_predictions", "liu_vs_cimis_core107_monthly_climatology_comparison.csv")
locations_path <- file.path("outputs", "1_station_based_eto", "1c_station_locations", "cimis_statewide_core107_station_locations.csv")
output_path <- file.path(derived_dir, "core107_station_monthly_eto_climatologies_with_coordinates.csv")

if (!all(file.exists(c(comparison_path, locations_path)))) {
  stop("Missing comparison or location table. Run 07 and 08 first.")
}

comparison <- read.csv(comparison_path, check.names = FALSE)
locations <- read.csv(locations_path, check.names = FALSE)
comparison$station_id <- as.character(comparison$station_id)
locations$station_id <- as.character(locations$station_id)

keep_locations <- locations[, c("station_id", "latitude", "longitude", "county", "elevation_ft")]
output <- merge(comparison, keep_locations, by = "station_id", all.x = TRUE, sort = FALSE)
output <- output[order(as.integer(output$station_id), output$month), ]

clean <- data.frame(
  station_id = output$station_id,
  station_name = output$station_name,
  county = output$county,
  x_longitude = output$longitude,
  y_latitude = output$latitude,
  coordinate_crs = "EPSG:4326",
  elevation_ft = output$elevation_ft,
  month = output$month,
  month_name = output$month_name,
  cimis_pm_eto_mm_day = output$pm_eto_mm_day,
  liu_rs_ml_eto_mm_day = output$liu_eto_mm_day,
  liu_minus_cimis_mm_day = output$model_minus_cimis_mm_day,
  cimis_years_in_climatology = output$years_in_climatology,
  liu_years_in_climatology = output$years_in_liu_climatology,
  stringsAsFactors = FALSE
)

if (nrow(clean) != 107L * 12L || anyNA(clean$x_longitude) || anyNA(clean$y_latitude)) {
  stop("Expected 1,284 fully geocoded station-month records.")
}

write.csv(clean, output_path, row.names = FALSE)
cat("Wrote", nrow(clean), "station-month climatologies to", output_path, "\n")
