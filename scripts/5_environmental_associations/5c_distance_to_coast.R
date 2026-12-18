# =============================================================================
# 5c  Station distance to the Pacific coast
# Paper: Methods 2.6.2 (Environmental and climatological predictors); Table 2
# Straight-line distance from each CIMIS station to the nearest Pacific
# coastline (Natural Earth 1:50m coastline via rnaturalearth), measured in
# EPSG:3310 (metres) and reported in kilometres. Used as a broad indicator of
# marine influence, not a direct measure of coastal weather.
# Input:   outputs/5_environmental_associations/5b_weather_climatologies/station_month_residuals_with_weather.csv
#          (station IDs, names, coordinates and elevation)
# Output:  outputs/5_environmental_associations/5c_distance_to_coast/station_locations_with_distance_to_coast.csv
# Run from the repository root (open ETo-RS-ML.Rproj).
# =============================================================================

options(stringsAsFactors = FALSE)

required_packages <- c("dplyr", "readr", "sf", "rnaturalearth")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0) {
  stop("Install these packages first: ", paste(missing_packages, collapse = ", "), call. = FALSE)
}
library(dplyr)
library(readr)
library(sf)

if (!file.exists("CITATION.cff")) stop("Run this script from the repository root.", call. = FALSE)
INPUT_FILE <- file.path("outputs", "5_environmental_associations", "5b_weather_climatologies", "station_month_residuals_with_weather.csv")
OUTPUT_DIR <- file.path("outputs", "5_environmental_associations", "5c_distance_to_coast")
if (!file.exists(INPUT_FILE)) stop("Input file not found: ", INPUT_FILE, call. = FALSE)
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

station_month <- read_csv(INPUT_FILE, show_col_types = FALSE)
required_columns <- c("station_id", "station_name", "latitude", "longitude", "elevation_ft")
missing_columns <- setdiff(required_columns, names(station_month))
if (length(missing_columns) > 0) {
  stop("Missing expected columns: ", paste(missing_columns, collapse = ", "), call. = FALSE)
}

# ---- Distance to Pacific coastline -----------------------------------------
# EPSG:3310 has metre units, then distances are converted to kilometres.
station_locations <- station_month %>%
  distinct(station_id, station_name, latitude, longitude, elevation_ft) %>%
  filter(!is.na(latitude), !is.na(longitude))

stations_sf <- st_as_sf(
  station_locations,
  coords = c("longitude", "latitude"),
  crs = 4326,
  remove = FALSE
) %>%
  st_transform(3310)

coast_bbox <- st_as_sfc(
  st_bbox(c(xmin = -126, xmax = -113, ymin = 30, ymax = 43), crs = st_crs(4326))
)
pacific_coast <- rnaturalearth::ne_coastline(scale = 50, returnclass = "sf")
pacific_coast <- pacific_coast[
  lengths(st_intersects(pacific_coast, coast_bbox)) > 0,
]
pacific_coast <- st_transform(pacific_coast, 3310)

station_locations <- station_locations %>%
  mutate(
    distance_to_coast_km = vapply(
      seq_len(nrow(stations_sf)),
      function(i) as.numeric(min(st_distance(stations_sf[i, ], pacific_coast))) / 1000,
      numeric(1)
    )
  )
write_csv(
  station_locations,
  file.path(OUTPUT_DIR, "station_locations_with_distance_to_coast.csv")
)
message("Wrote station distances to the coast: ", OUTPUT_DIR)
