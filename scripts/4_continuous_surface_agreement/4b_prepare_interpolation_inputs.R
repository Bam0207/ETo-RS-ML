# =============================================================================
# 4b  Prepare the interpolation inputs
# Paper: Methods 2.5 (Continuous surface agreement)
# Writes one table per calendar month of the 107 station climatologies (mm/day)
# with coordinates projected to EPSG:3310 (NAD83 / California Albers, metres), the
# projection of the RS-ML surfaces. These tables were the inputs to Empirical
# Bayesian Kriging in ArcGIS Pro and to the interpolation comparison (4d-4f).
# Inputs:  outputs/4_continuous_surface_agreement/4a_station_climatology_table/
# Outputs: outputs/4_continuous_surface_agreement/4b_interpolation_inputs/
#            cimis_pm_eto_climatology_<MM>_<Mon>_2014_2024_EBK_input.csv (12)
# Run from the repository root (open ETo-RS-ML.Rproj).
# =============================================================================

options(stringsAsFactors = FALSE)

if (!requireNamespace("sf", quietly = TRUE)) {
  stop("Package 'sf' is required. Install it with install.packages('sf') and rerun.")
}

if (!file.exists("CITATION.cff")) stop("Run this script from the repository root.", call. = FALSE)
input_path <- file.path("outputs", "4_continuous_surface_agreement", "4a_station_climatology_table", "core107_station_monthly_eto_climatologies_with_coordinates.csv")
output_dir <- file.path("outputs", "4_continuous_surface_agreement", "4b_interpolation_inputs")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(input_path)) {
  stop("Missing station climatology table: ", input_path,
       "\nRun 4a_station_climatology_table.R first.")
}

source <- read.csv(input_path, check.names = FALSE)
required <- c("station_id", "station_name", "county", "x_longitude", "y_latitude",
              "elevation_ft", "month", "month_name", "cimis_pm_eto_mm_day",
              "cimis_years_in_climatology")
missing <- setdiff(required, names(source))
if (length(missing) > 0) stop("Missing required field(s): ", paste(missing, collapse = ", "))

if (nrow(source) != 107L * 12L) stop("Expected 1,284 station-month records; found ", nrow(source), ".")
if (anyNA(source$x_longitude) || anyNA(source$y_latitude) || anyNA(source$cimis_pm_eto_mm_day)) {
  stop("Coordinates or CIMIS PM ETo values are missing. Stop and resolve before interpolation.")
}

# Transform station coordinates once to the exact projection used by the RS-ML TIFFs.
# EPSG:3310 = NAD83 / California Albers, with meters as the horizontal unit.
stations <- unique(source[c("station_id", "x_longitude", "y_latitude")])
station_sf <- sf::st_as_sf(stations, coords = c("x_longitude", "y_latitude"), crs = 4326, remove = FALSE)
station_ca_albers <- sf::st_transform(station_sf, 3310)
xy_3310 <- sf::st_coordinates(station_ca_albers)
stations$x_ca_albers_m <- xy_3310[, "X"]
stations$y_ca_albers_m <- xy_3310[, "Y"]

ebk <- merge(source, stations[c("station_id", "x_ca_albers_m", "y_ca_albers_m")],
             by = "station_id", all.x = TRUE, sort = FALSE)
ebk <- ebk[order(ebk$month, as.integer(ebk$station_id)), ]

manifest <- data.frame(
  month = integer(), month_name = character(), station_count = integer(),
  min_pm_eto_mm_day = numeric(), max_pm_eto_mm_day = numeric(),
  min_years_in_climatology = integer(), max_years_in_climatology = integer(),
  coordinate_system = character(), eto_units = character(), file_name = character(),
  stringsAsFactors = FALSE
)

for (m in 1:12) {
  month_data <- ebk[ebk$month == m, ]
  if (nrow(month_data) != 107L) stop("Month ", m, " has ", nrow(month_data), " stations; expected 107.")

  # Keep only fields needed for EBK and transparent QA. Short field names import cleanly to ArcGIS Pro.
  out <- data.frame(
    station_id = as.character(month_data$station_id),
    station_name = month_data$station_name,
    county = month_data$county,
    lon_wgs84 = month_data$x_longitude,
    lat_wgs84 = month_data$y_latitude,
    x_ca_albers_m = month_data$x_ca_albers_m,
    y_ca_albers_m = month_data$y_ca_albers_m,
    elevation_ft = month_data$elevation_ft,
    month = month_data$month,
    month_name = month_data$month_name,
    PM_ETo_mm_day = month_data$cimis_pm_eto_mm_day,
    n_years = month_data$cimis_years_in_climatology,
    stringsAsFactors = FALSE
  )

  file_name <- sprintf("cimis_pm_eto_climatology_%02d_%s_2014_2024_EBK_input.csv", m, month_data$month_name[1])
  write.csv(out, file.path(output_dir, file_name), row.names = FALSE, na = "")

  manifest <- rbind(manifest, data.frame(
    month = m,
    month_name = month_data$month_name[1],
    station_count = nrow(out),
    min_pm_eto_mm_day = min(out$PM_ETo_mm_day),
    max_pm_eto_mm_day = max(out$PM_ETo_mm_day),
    min_years_in_climatology = min(out$n_years),
    max_years_in_climatology = max(out$n_years),
    coordinate_system = "EPSG:3310 (NAD83 / California Albers; meters)",
    eto_units = "mm/day", file_name = file_name,
    stringsAsFactors = FALSE
  ))
}

write.csv(manifest, file.path(output_dir, "EBK_input_manifest.csv"), row.names = FALSE)

cat("Created 12 EBK-ready monthly CSVs in ", output_dir, "\n", sep = "")
cat("Use lon_wgs84 and lat_wgs84 to create XY points in ArcGIS Pro (input CRS = WGS 1984),\n")
cat("then project the point feature class to EPSG:3310 before running EBK.\n")
