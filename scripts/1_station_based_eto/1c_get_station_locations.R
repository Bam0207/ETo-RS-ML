# =============================================================================
# 1c  Station locations
# Paper: Methods 2.2 (Station-based ETo data and monthly climatologies)
#
# Joins CIMIS station metadata (coordinates, elevation, county, region) to the
# 107 retained stations and writes a point table for sampling the satellite
# predictors in Earth Engine (2a). The metadata are a saved copy of the CIMIS
# Web API station list retrieved on 2026-08-26 (that endpoint was retired with
# the CIMIS 3.0 website in late 2026).
#
# Inputs:  outputs/1_station_based_eto/1b_station_climatologies/cimis_statewide_core107_station_list.csv
#          data/cimis_station_metadata_2026-08-26.csv
# Outputs: outputs/1_station_based_eto/1c_station_locations/
#            cimis_statewide_core107_station_locations.csv, cimis_statewide_core107_gee_points.csv
# Run from the repository root (open ETo-RS-ML.Rproj).
# =============================================================================

options(stringsAsFactors = FALSE)

if (!file.exists("CITATION.cff")) stop("Run this script from the repository root.", call. = FALSE)
derived_dir <- file.path("outputs", "1_station_based_eto", "1c_station_locations")
dir.create(derived_dir, recursive = TRUE, showWarnings = FALSE)
station_list_path <- file.path("outputs", "1_station_based_eto", "1b_station_climatologies", "cimis_statewide_core107_station_list.csv")
output_path <- file.path(derived_dir, "cimis_statewide_core107_station_locations.csv")
gee_output_path <- file.path(derived_dir, "cimis_statewide_core107_gee_points.csv")

if (!file.exists(station_list_path)) {
  stop("Missing core station list. Run 1b_build_station_climatologies.R first.")
}

# CIMIS station metadata for the 107 stations, as returned by the CIMIS Web API
# station endpoint (https://et.water.ca.gov/api/station) on 2026-08-26 for the
# fields kept here. CIMIS retired that endpoint with its 3.0 website in late
# 2026, so the saved snapshot is the source of record. Coordinates are the decimal
# degrees CIMIS gives after the "/" in its latitude and longitude fields.
snapshot_path <- file.path("data", "cimis_station_metadata_2026-08-26.csv")
if (!file.exists(snapshot_path)) stop("Missing ", snapshot_path, call. = FALSE)
metadata <- read.csv(snapshot_path, check.names = FALSE, colClasses = "character")
metadata$latitude <- as.numeric(metadata$latitude)
metadata$longitude <- as.numeric(metadata$longitude)
core <- read.csv(station_list_path, check.names = FALSE)
core$station_id <- as.character(core$station_id)

locations <- merge(core, metadata, by = "station_id", all.x = TRUE, sort = FALSE)
locations <- locations[order(as.integer(locations$station_id)), ]

if (nrow(locations) != 107L) {
  stop("Expected 107 station locations but found ", nrow(locations), ".")
}
if (anyNA(locations$latitude) || anyNA(locations$longitude)) {
  missing_ids <- locations$station_id[is.na(locations$latitude) | is.na(locations$longitude)]
  stop("Missing or unparsable CIMIS coordinates for station(s): ", paste(missing_ids, collapse = ", "))
}

write.csv(locations, output_path, row.names = FALSE)

# Minimal upload table for Earth Engine. Do not alter station_id: it is the key
# used to join sampled Liu predictions to CIMIS PM ETo benchmarks in R.
gee_points <- locations[, c("station_id", "latitude", "longitude")]
write.csv(gee_points, gee_output_path, row.names = FALSE)

cat("Wrote CIMIS station locations for", nrow(locations), "stations.\n")
cat("GEE upload table:", gee_output_path, "\n")
