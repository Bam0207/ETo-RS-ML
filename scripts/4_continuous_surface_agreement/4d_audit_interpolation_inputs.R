# =============================================================================
# 4d  Audit the interpolation inputs
# Paper: Methods 2.5.1 (Interpolation method selection)
# Checks that the January, July and October interpolation inputs (4b) and the
# aligned EBK surfaces (4c, used as the common output grid) are ready for a fair
# comparison of IDW, ordinary kriging and thin-plate spline: station counts,
# missing values, duplicate locations, value ranges and identical grids. Reads
# only; changes nothing. Run 4c first (it supplies the grid template).
# Inputs:  outputs/4_continuous_surface_agreement/4b_interpolation_inputs/ (Jan, Jul, Oct)
#          outputs/4_continuous_surface_agreement/4c_ebk_surfaces_aligned/ (Jan, Jul, Oct)
# Outputs: outputs/4_continuous_surface_agreement/4d_4f_interpolation_selection/audit/
# Run from the repository root (open ETo-RS-ML.Rproj).
# =============================================================================


# Keep these as NULL unless the script reports that it cannot find the fields.
x_field <- "x_ca_albers_m"
y_field <- "y_ca_albers_m"
eto_field <- "PM_ETo_mm_day"
station_coordinate_crs <- "EPSG:3310"

# --------------------------------------------------------------------------- #

if (!file.exists("CITATION.cff")) stop("Run this script from the repository root.", call. = FALSE)
project_root <- "."

required_packages <- c("sf", "terra")
missing_packages <- required_packages[!vapply(
  required_packages, requireNamespace, logical(1), quietly = TRUE
)]

if (length(missing_packages) > 0) {
  stop("Install these packages first: ", paste(missing_packages, collapse = ", "), call. = FALSE)
}

library(sf)
library(terra)

month_files <- data.frame(
  month = c("Jan", "Jul", "Oct"),
  station_csv = file.path(
    project_root, "outputs", "4_continuous_surface_agreement", "4b_interpolation_inputs",
    c(
      "cimis_pm_eto_climatology_01_Jan_2014_2024_EBK_input.csv",
      "cimis_pm_eto_climatology_07_Jul_2014_2024_EBK_input.csv",
      "cimis_pm_eto_climatology_10_Oct_2014_2024_EBK_input.csv"
    )
  ),
  ebk_template = file.path(
    project_root, "outputs", "4_continuous_surface_agreement", "4c_ebk_surfaces_aligned",
    c("ebk_pm_eto_Jan.tif", "ebk_pm_eto_Jul.tif", "ebk_pm_eto_Oct.tif")
  ),
  stringsAsFactors = FALSE
)

audit_dir <- file.path(project_root, "outputs", "4_continuous_surface_agreement", "4d_4f_interpolation_selection", "audit")
dir.create(audit_dir, recursive = TRUE, showWarnings = FALSE)

find_field <- function(column_names, preferred, candidates, description) {
  if (!is.null(preferred)) {
    if (!preferred %in% column_names) {
      stop(
        sprintf(
          "Configured %s field '%s' is not present.\nAvailable fields:\n%s",
          description, preferred, paste(column_names, collapse = ", ")
        ),
        call. = FALSE
      )
    }
    return(preferred)
  }

  candidate_index <- match(tolower(candidates), tolower(column_names))
  candidate_index <- candidate_index[!is.na(candidate_index)]
  if (length(candidate_index) == 0) {
    stop(
      sprintf(
        "Could not identify a %s field. Set it in USER SETTINGS at the top of this script.\nAvailable fields:\n%s",
        description, paste(column_names, collapse = ", ")
      ),
      call. = FALSE
    )
  }
  column_names[candidate_index[1]]
}

check_file <- function(path) {
  if (!file.exists(path)) stop("Required file is missing:\n", path, call. = FALSE)
}

audit_one_month <- function(month, csv_path, raster_path) {
  check_file(csv_path)
  check_file(raster_path)

  station_data <- utils::read.csv(csv_path, check.names = FALSE)
  if (nrow(station_data) == 0) stop(month, " input CSV has no rows.", call. = FALSE)

  columns <- names(station_data)
  value_name <- find_field(columns, eto_field, character(), "PM-ETo")
  x_name <- find_field(
    columns, x_field,
    c("POINT_X", "X", "x", "Easting", "easting", "EASTING", "lon", "longitude", "Longitude", "LONGITUDE"),
    "X-coordinate"
  )
  y_name <- find_field(
    columns, y_field,
    c("POINT_Y", "Y", "y", "Northing", "northing", "NORTHING", "lat", "latitude", "Latitude", "LATITUDE"),
    "Y-coordinate"
  )

  station_data[[value_name]] <- suppressWarnings(as.numeric(station_data[[value_name]]))
  station_data[[x_name]] <- suppressWarnings(as.numeric(station_data[[x_name]]))
  station_data[[y_name]] <- suppressWarnings(as.numeric(station_data[[y_name]]))

  missing_eto <- sum(!is.finite(station_data[[value_name]]))
  missing_xy <- sum(!is.finite(station_data[[x_name]]) | !is.finite(station_data[[y_name]]))
  negative_eto <- sum(station_data[[value_name]] < 0, na.rm = TRUE)
  if (missing_eto > 0 || missing_xy > 0 || negative_eto > 0) {
    stop(
      sprintf(
        "%s input failed: %s missing ETo values; %s missing coordinate pairs; %s negative ETo values.",
        month, missing_eto, missing_xy, negative_eto
      ),
      call. = FALSE
    )
  }

  points <- sf::st_as_sf(
    station_data, coords = c(x_name, y_name),
    crs = station_coordinate_crs, remove = FALSE
  )
  points <- sf::st_transform(points, "EPSG:3310")
  coordinates <- sf::st_coordinates(points)
  duplicate_locations <- sum(duplicated(data.frame(coordinates)))

  template <- terra::rast(raster_path)
  if (!terra::same.crs(template, terra::vect(points))) {
    stop(month, ": points and template raster have different CRS values.", call. = FALSE)
  }

  e <- terra::ext(template)
  in_extent <- coordinates[, 1] >= e$xmin & coordinates[, 1] <= e$xmax &
    coordinates[, 2] >= e$ymin & coordinates[, 2] <= e$ymax
  if (!all(in_extent)) {
    stop(
      sprintf(
        "%s has %s point(s) outside the EBK template extent. Most likely, update x_field, y_field, or station_coordinate_crs in USER SETTINGS.",
        month, sum(!in_extent)
      ),
      call. = FALSE
    )
  }

  # Values are read only for descriptive QA; the raster remains unchanged.
  raster_values <- terra::values(template, mat = FALSE)
  raster_values <- raster_values[is.finite(raster_values)]
  if (length(raster_values) == 0) stop(month, " EBK template has no valid cells.", call. = FALSE)

  checked_points <- cbind(
    sf::st_drop_geometry(points),
    easting_epsg3310 = coordinates[, 1],
    northing_epsg3310 = coordinates[, 2]
  )
  utils::write.csv(
    checked_points,
    file.path(audit_dir, paste0(month, "_station_input_checked.csv")),
    row.names = FALSE
  )

  grDevices::png(
    file.path(audit_dir, paste0(month, "_station_locations.png")),
    width = 1800, height = 1400, res = 180
  )
  terra::plot(template, main = paste(month, "EBK template and PM-ETo stations"))
  terra::plot(terra::vect(points), add = TRUE, pch = 21, bg = "white", col = "black", cex = 0.8)
  grDevices::dev.off()

  list(
    template = template,
    summary = data.frame(
      month = month,
      station_count = nrow(station_data),
      eto_field = value_name,
      x_field = x_name,
      y_field = y_name,
      missing_eto = missing_eto,
      duplicate_locations = duplicate_locations,
      eto_min_mm_day = min(station_data[[value_name]]),
      eto_mean_mm_day = mean(station_data[[value_name]]),
      eto_max_mm_day = max(station_data[[value_name]]),
      raster_ncol = terra::ncol(template),
      raster_nrow = terra::nrow(template),
      raster_resolution_x_m = terra::res(template)[1],
      raster_resolution_y_m = terra::res(template)[2],
      raster_xmin = e$xmin, raster_xmax = e$xmax,
      raster_ymin = e$ymin, raster_ymax = e$ymax,
      raster_valid_cells = length(raster_values),
      raster_min_mm_day = min(raster_values),
      raster_max_mm_day = max(raster_values),
      stringsAsFactors = FALSE
    )
  )
}

message("Starting interpolation-input audit. Source files will not be changed.")
results <- Map(audit_one_month, month_files$month, month_files$station_csv, month_files$ebk_template)

# Confirm all three template rasters have the identical grid needed for an
# apples-to-apples interpolation comparison.
grid_matches <- vapply(
  results[-1],
  function(x) terra::compareGeom(results[[1]]$template, x$template, stopOnError = FALSE),
  logical(1)
)
if (!all(grid_matches)) {
  stop("The three aligned EBK rasters do not have identical grid geometry.", call. = FALSE)
}

audit_summary <- do.call(rbind, lapply(results, `[[`, "summary"))
summary_path <- file.path(audit_dir, "input_audit_summary.csv")
utils::write.csv(audit_summary, summary_path, row.names = FALSE)

message(
  "Audit complete. Review:\n  ", summary_path,
  "\n  ", audit_dir
)
