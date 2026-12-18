# =============================================================================
# 6c  Almond net-irrigation requirement under the two ETo scenarios
# Paper: Methods 2.7 (Marginal-difference analysis of net-irrigation requirement); Results 3.4 (Figure 8)
# Runs the same calculation with the RS-ML surfaces (2f) and the continuous
# station-based (EBK) surfaces (4c), holding every other input constant:
#   1. Precipitation: each station's monthly climatology is the mean of complete
#      monthly totals 2014-2024 (stations with >= 8 complete years), interpolated
#      to the 1-km grid by IDW (power 2, 12 nearest stations, at least 3,
#      1,500-km search radius). All precipitation is treated as effective.
#   2. Almond area: the fraction of each 1-km cell in 2024 CDL class 75 (6b).
#      Cells must have valid RS-ML ETo, EBK ETo and precipitation in all twelve
#      months; others are excluded.
#   3. Monthly ETo depth = mean daily ETo x mean days in the calendar month over
#      2014-2024 (February 28.27). ETc = ETo x Kc(month).
#   4. NIR = max(ETc - P, 0) (mm), weighted by almond fraction and converted to
#      volume with terra::cellSize() cell areas (m3), and to acre-feet
#      (1 acre-foot = 1,233.48184 m3).
#   5. Scenario comparison: RS-ML minus continuous station-based; percent
#      difference relative to the continuous station-based scenario.
# Kc: Sanden (2007) in FAO Paper 66 Table 1 for March-November; FAO-56 Table 12
# initial-stage value 0.40 for December-February (dormant season). In the
# output tables, eto_source "EBK CIMIS PM" is the continuous station-based scenario.
# Inputs:  outputs/6_net_irrigation_requirement/6a_daily_weather/daily_2014_2024_consolidated_deduplicated.csv
#          outputs/1_station_based_eto/1c_station_locations/cimis_statewide_core107_station_locations.csv
#          data/almond_monthly_kc.csv
#          outputs/6_net_irrigation_requirement/6b_almond_cdl/cdl_2024_ca_almonds_class75.tif
#          outputs/2_rsml_eto/2f_rsml_surfaces/, outputs/4_continuous_surface_agreement/4c_ebk_surfaces_aligned/
# Outputs: outputs/6_net_irrigation_requirement/6c_almond_net_irrigation/
#            monthly and annual water accounting, monthly_scenario_differences.csv,
#            annual NIR rasters (RS-ML, EBK, RS-ML minus EBK), almond fraction, precipitation
#            surfaces and their leave-one-out check, analysis_metadata.csv
# Run from the repository root (open ETo-RS-ML.Rproj).
# =============================================================================

options(stringsAsFactors = FALSE)

if (!file.exists("CITATION.cff")) stop("Run this script from the repository root.", call. = FALSE)
OUTPUT <- file.path("outputs", "6_net_irrigation_requirement", "6c_almond_net_irrigation")
dir.create(OUTPUT, recursive = TRUE, showWarnings = FALSE)

if (!requireNamespace("terra", quietly = TRUE)) stop("Package 'terra' is required.", call. = FALSE)
library(terra)

MONTHS <- month.abb
ACRE_M2 <- 4046.8564224
ACRE_FOOT_M3 <- 1233.48184

daily_file <- file.path("outputs", "6_net_irrigation_requirement", "6a_daily_weather", "daily_2014_2024_consolidated_deduplicated.csv")
station_file <- file.path("outputs", "1_station_based_eto", "1c_station_locations", "cimis_statewide_core107_station_locations.csv")
kc_file <- file.path("data", "almond_monthly_kc.csv")
cdl_file <- file.path("outputs", "6_net_irrigation_requirement", "6b_almond_cdl", "cdl_2024_ca_almonds_class75.tif")
rsml_dir <- file.path("outputs", "2_rsml_eto", "2f_rsml_surfaces")
ebk_dir <- file.path("outputs", "4_continuous_surface_agreement", "4c_ebk_surfaces_aligned")
required_files <- c(daily_file, station_file, kc_file, cdl_file)
if (!all(file.exists(required_files))) stop("One or more required inputs are missing.", call. = FALSE)

mean_days_month <- function(years = 2014:2024) {
  sapply(1:12, function(m) mean(vapply(years, function(y) {
    d1 <- as.Date(sprintf("%04d-%02d-01", y, m))
    d2 <- if (m == 12) as.Date(sprintf("%04d-01-01", y + 1)) else as.Date(sprintf("%04d-%02d-01", y, m + 1))
    as.integer(d2 - d1)
  }, integer(1))))
}

monthly_year_precip <- function(daily) {
  group <- interaction(daily$station_id, daily$year, daily$month, drop = TRUE)
  rows <- lapply(split(daily, group), function(x) {
    first_day <- as.Date(sprintf("%04d-%02d-01", x$year[1], x$month[1]))
    next_day <- if (x$month[1] == 12) as.Date(sprintf("%04d-01-01", x$year[1] + 1)) else as.Date(sprintf("%04d-%02d-01", x$year[1], x$month[1] + 1))
    expected_days <- as.integer(next_day - first_day)
    valid_days <- sum(!is.na(x$precip_mm))
    data.frame(station_id = x$station_id[1], year = x$year[1], month = x$month[1],
      expected_days = expected_days, reported_days = nrow(x), valid_precip_days = valid_days,
      complete_month = nrow(x) == expected_days && valid_days == expected_days,
      monthly_precip_mm = if (nrow(x) == expected_days && valid_days == expected_days) sum(x$precip_mm) else NA_real_)
  })
  do.call(rbind, rows)
}

idw_loo <- function(xy, z, max_points = 12L, power = 2) {
  pred <- rep(NA_real_, length(z))
  for (i in seq_along(z)) {
    d <- sqrt((xy[-i, 1] - xy[i, 1])^2 + (xy[-i, 2] - xy[i, 2])^2)
    keep <- order(d)[seq_len(min(max_points, length(d)))]
    w <- 1 / (d[keep]^power)
    pred[i] <- sum(w * z[-i][keep]) / sum(w)
  }
  pred
}

raster_volume_m3 <- function(depth_mm_weighted, cell_area_m2) {
  as.numeric(global((depth_mm_weighted / 1000) * cell_area_m2, "sum", na.rm = TRUE)[1, 1])
}

rsml_file <- function(m) file.path(rsml_dir, sprintf("liu_rs_ml_eto_climatology_%s_2014_2024.tif", MONTHS[m]))
ebk_file <- function(m) file.path(ebk_dir, sprintf("ebk_pm_eto_%s.tif", MONTHS[m]))
if (!all(file.exists(vapply(1:12, rsml_file, character(1)))) || !all(file.exists(vapply(1:12, ebk_file, character(1))))) stop("Expected 12 RS-ML and 12 EBK monthly ETo rasters.", call. = FALSE)

# 1. Station precipitation climatologies
daily <- read.csv(daily_file, check.names = TRUE, na.strings = c("", "NA"))
names(daily)[names(daily) == "Stn.Id"] <- "station_id"
if (!"Precip..mm." %in% names(daily)) stop("Precipitation column not found.", call. = FALSE)
daily$date <- as.Date(daily$Date, format = "%m/%d/%Y")
if (anyNA(daily$date)) stop("Unparseable dates in daily precipitation input.", call. = FALSE)
daily$station_id <- as.character(daily$station_id)
daily$year <- as.integer(format(daily$date, "%Y"))
daily$month <- as.integer(format(daily$date, "%m"))
daily$precip_mm <- as.numeric(daily$Precip..mm.)
daily <- daily[daily$year %in% 2014:2024, c("station_id", "year", "month", "precip_mm")]

station_month_year <- monthly_year_precip(daily)
station_month_year <- station_month_year[order(as.integer(station_month_year$station_id), station_month_year$year, station_month_year$month), ]
write.csv(station_month_year, file.path(OUTPUT, "station_month_year_precipitation_qc.csv"), row.names = FALSE)

complete <- station_month_year[station_month_year$complete_month, ]
station_month_precip <- do.call(rbind, lapply(split(complete, list(complete$station_id, complete$month), drop = TRUE), function(x) {
  data.frame(station_id = x$station_id[1], month = x$month[1], month_name = MONTHS[x$month[1]], complete_years = nrow(x), precipitation_climatology_mm = mean(x$monthly_precip_mm))
}))
station_month_precip <- station_month_precip[station_month_precip$complete_years >= 8, ]

stations <- read.csv(station_file, check.names = FALSE)
stations$station_id <- as.character(stations$station_id)
station_month_precip <- merge(station_month_precip, stations[, c("station_id", "station_name", "latitude", "longitude")], by = "station_id", all.x = TRUE, sort = FALSE)
if (anyNA(station_month_precip$latitude) || anyNA(station_month_precip$longitude)) stop("Station coordinates are missing.", call. = FALSE)
station_month_precip <- station_month_precip[order(station_month_precip$month, as.integer(station_month_precip$station_id)), ]
write.csv(station_month_precip, file.path(OUTPUT, "station_monthly_precipitation_climatology_2014_2024.csv"), row.names = FALSE)

# 2. Fixed 2024 almond mask and monthly precipitation surfaces
template <- rast(rsml_file(1))
for (m in 1:12) {
  if (!compareGeom(template, rast(rsml_file(m)), stopOnError = FALSE) || !compareGeom(template, rast(ebk_file(m)), stopOnError = FALSE)) stop("All ETo rasters must share one grid.", call. = FALSE)
}

almond_30m <- rast(cdl_file)
almond_indicator <- ifel(almond_30m == 75, 1, 0)
mask_file <- file.path(OUTPUT, "almond_fraction_1km.tif")
almond_fraction <- project(almond_indicator, template, method = "average")
almond_fraction <- clamp(almond_fraction, lower = 0, upper = 1, values = TRUE)
writeRaster(almond_fraction, mask_file, overwrite = TRUE)

precip_dir <- file.path(OUTPUT, "monthly_precipitation_idw")
dir.create(precip_dir, recursive = TRUE, showWarnings = FALSE)
cv_rows <- vector("list", 12)
for (m in 1:12) {
  x <- station_month_precip[station_month_precip$month == m, ]
  pts <- vect(x, geom = c("longitude", "latitude"), crs = "EPSG:4326")
  pts <- project(pts, crs(template))
  xy <- crds(pts)
  z <- values(pts)[["precipitation_climatology_mm"]]
  loo <- idw_loo(xy, z)
  error <- loo - z
  cv_rows[[m]] <- data.frame(month = m, month_name = MONTHS[m], n_stations = length(z), idw_power = 2, nearest_stations = 12, mean_error_mm = mean(error), mae_mm = mean(abs(error)), rmse_mm = sqrt(mean(error^2)))
  pfile <- file.path(precip_dir, sprintf("precipitation_climatology_%s_2014_2024_mm.tif", MONTHS[m]))
  p <- interpIDW(template, pts, field = "precipitation_climatology_mm", radius = 1500000, power = 2, maxPoints = 12, minPoints = 3, near = TRUE, fill = NA, filename = pfile, overwrite = TRUE)
}
precip_cv <- do.call(rbind, cv_rows)
write.csv(precip_cv, file.path(OUTPUT, "precipitation_idw_leave_one_out_summary.csv"), row.names = FALSE)

# 3. Monthly ETc and net irrigation requirement
kc <- read.csv(kc_file, check.names = FALSE)
if (!all(c("month", "kc") %in% names(kc)) || anyDuplicated(kc$month) || !setequal(kc$month, 1:12) || anyNA(kc$kc)) stop("Kc input must have one non-missing month and kc value for months 1-12.", call. = FALSE)
days <- mean_days_month()

valid_all <- NULL
for (m in 1:12) {
  p <- rast(file.path(precip_dir, sprintf("precipitation_climatology_%s_2014_2024_mm.tif", MONTHS[m])))
  valid_m <- ifel(!is.na(rast(rsml_file(m))) & !is.na(rast(ebk_file(m))) & !is.na(p), 1, 0)
  valid_all <- if (is.null(valid_all)) valid_m else valid_all * valid_m
}
supported_mask <- almond_fraction * valid_all
writeRaster(supported_mask, file.path(OUTPUT, "almond_fraction_1km_supported_all_months.tif"), overwrite = TRUE)
cell_area <- cellSize(template, unit = "m")
almond_area_m2 <- raster_volume_m3(supported_mask * 1000, cell_area)
almond_area_acres <- almond_area_m2 / ACRE_M2

nir_dir <- file.path(OUTPUT, "monthly_nir")
dir.create(nir_dir, recursive = TRUE, showWarnings = FALSE)
monthly_rows <- list()
annual_rsml <- NULL
annual_ebk <- NULL
for (m in 1:12) {
  rsml <- rast(rsml_file(m))
  ebk <- rast(ebk_file(m))
  p <- rast(file.path(precip_dir, sprintf("precipitation_climatology_%s_2014_2024_mm.tif", MONTHS[m])))
  k <- kc$kc[match(m, kc$month)]
  rsml_etc <- rsml * k * days[m]
  ebk_etc <- ebk * k * days[m]
  rsml_nir <- ifel(rsml_etc > p, rsml_etc - p, 0)
  ebk_nir <- ifel(ebk_etc > p, ebk_etc - p, 0)
  rsml_credit <- ifel(p < rsml_etc, p, rsml_etc)
  ebk_credit <- ifel(p < ebk_etc, p, ebk_etc)
  rsml_etc_w <- ifel(supported_mask > 0, rsml_etc * supported_mask, NA)
  ebk_etc_w <- ifel(supported_mask > 0, ebk_etc * supported_mask, NA)
  rsml_nir_w <- ifel(supported_mask > 0, rsml_nir * supported_mask, NA)
  ebk_nir_w <- ifel(supported_mask > 0, ebk_nir * supported_mask, NA)
  rsml_credit_w <- ifel(supported_mask > 0, rsml_credit * supported_mask, NA)
  ebk_credit_w <- ifel(supported_mask > 0, ebk_credit * supported_mask, NA)
  writeRaster(rsml_nir_w, file.path(nir_dir, sprintf("rsml_nir_%s_mm_almond_fraction_weighted.tif", MONTHS[m])), overwrite = TRUE)
  writeRaster(ebk_nir_w, file.path(nir_dir, sprintf("ebk_nir_%s_mm_almond_fraction_weighted.tif", MONTHS[m])), overwrite = TRUE)
  writeRaster(rsml_nir_w - ebk_nir_w, file.path(nir_dir, sprintf("rsml_minus_ebk_nir_%s_mm_almond_fraction_weighted.tif", MONTHS[m])), overwrite = TRUE)
  annual_rsml <- if (is.null(annual_rsml)) rsml_nir_w else annual_rsml + rsml_nir_w
  annual_ebk <- if (is.null(annual_ebk)) ebk_nir_w else annual_ebk + ebk_nir_w
  for (source in c("RS-ML", "EBK CIMIS PM")) {
    if (source == "RS-ML") {
      etc_v <- raster_volume_m3(rsml_etc_w, cell_area)
      credit_v <- raster_volume_m3(rsml_credit_w, cell_area)
      nir_v <- raster_volume_m3(rsml_nir_w, cell_area)
    } else {
      etc_v <- raster_volume_m3(ebk_etc_w, cell_area)
      credit_v <- raster_volume_m3(ebk_credit_w, cell_area)
      nir_v <- raster_volume_m3(ebk_nir_w, cell_area)
    }
    monthly_rows[[length(monthly_rows) + 1L]] <- data.frame(month = m, month_name = MONTHS[m], eto_source = source, kc = k, crop_water_demand_m3 = etc_v, precipitation_credited_m3 = credit_v, net_irrigation_requirement_m3 = nir_v, net_irrigation_requirement_acre_feet = nir_v / ACRE_FOOT_M3)
  }
}

names(annual_rsml) <- "rsml_annual_nir_mm_almond_fraction_weighted"
names(annual_ebk) <- "ebk_annual_nir_mm_almond_fraction_weighted"
annual_diff <- annual_rsml - annual_ebk
names(annual_diff) <- "rsml_minus_ebk_annual_nir_mm_almond_fraction_weighted"
writeRaster(annual_rsml, file.path(OUTPUT, "rsml_annual_nir_mm_almond_fraction_weighted.tif"), overwrite = TRUE)
writeRaster(annual_ebk, file.path(OUTPUT, "ebk_annual_nir_mm_almond_fraction_weighted.tif"), overwrite = TRUE)
writeRaster(annual_diff, file.path(OUTPUT, "rsml_minus_ebk_annual_nir_mm_almond_fraction_weighted.tif"), overwrite = TRUE)

monthly_summary <- do.call(rbind, monthly_rows)
monthly_summary <- monthly_summary[order(monthly_summary$month, monthly_summary$eto_source), ]
write.csv(monthly_summary, file.path(OUTPUT, "monthly_water_accounting_summary.csv"), row.names = FALSE)

annual_rows <- do.call(rbind, lapply(split(monthly_summary, monthly_summary$eto_source), function(x) {
  etc_v <- sum(x$crop_water_demand_m3)
  credit_v <- sum(x$precipitation_credited_m3)
  nir_v <- sum(x$net_irrigation_requirement_m3)
  data.frame(eto_source = x$eto_source[1], almond_area_acres = almond_area_acres,
    crop_water_demand_m3 = etc_v, precipitation_credited_m3 = credit_v,
    net_irrigation_requirement_m3 = nir_v, net_irrigation_requirement_acre_feet = nir_v / ACRE_FOOT_M3,
    mean_nir_mm_over_almond_area = nir_v / almond_area_m2 * 1000)
}))
rsml_nir <- annual_rows$net_irrigation_requirement_m3[annual_rows$eto_source == "RS-ML"]
ebk_nir <- annual_rows$net_irrigation_requirement_m3[annual_rows$eto_source == "EBK CIMIS PM"]
difference_row <- data.frame(eto_source = "RS-ML minus EBK CIMIS PM", almond_area_acres = almond_area_acres,
  crop_water_demand_m3 = annual_rows$crop_water_demand_m3[annual_rows$eto_source == "RS-ML"] - annual_rows$crop_water_demand_m3[annual_rows$eto_source == "EBK CIMIS PM"],
  precipitation_credited_m3 = annual_rows$precipitation_credited_m3[annual_rows$eto_source == "RS-ML"] - annual_rows$precipitation_credited_m3[annual_rows$eto_source == "EBK CIMIS PM"],
  net_irrigation_requirement_m3 = rsml_nir - ebk_nir,
  net_irrigation_requirement_acre_feet = (rsml_nir - ebk_nir) / ACRE_FOOT_M3,
  mean_nir_mm_over_almond_area = (rsml_nir - ebk_nir) / almond_area_m2 * 1000)
annual_summary <- rbind(annual_rows, difference_row)
annual_summary$percent_difference_vs_ebk <- c(NA_real_, NA_real_, 100 * (rsml_nir - ebk_nir) / ebk_nir)
write.csv(annual_summary, file.path(OUTPUT, "annual_water_accounting_summary.csv"), row.names = FALSE)

# 4. Monthly and annual scenario differences (from the volumes computed above).
# Direction: RS-ML minus continuous station-based (EBK) ETo scenario.
# Percent difference denominator: continuous station-based scenario.
# The stored label "EBK CIMIS PM" is the continuous station-based scenario.
r_m <- monthly_summary[monthly_summary$eto_source == "RS-ML", ]
e_m <- monthly_summary[monthly_summary$eto_source == "EBK CIMIS PM", ]
if (!identical(r_m$month, e_m$month)) stop("Monthly scenario rows do not align.", call. = FALSE)
scenario_diff <- data.frame(
  month = c(r_m$month, NA), month_name = c(r_m$month_name, "Annual"),
  rsml_nir_m3 = c(r_m$net_irrigation_requirement_m3, sum(r_m$net_irrigation_requirement_m3)),
  station_based_nir_m3 = c(e_m$net_irrigation_requirement_m3, sum(e_m$net_irrigation_requirement_m3))
)
scenario_diff$rsml_nir_acre_feet <- scenario_diff$rsml_nir_m3 / ACRE_FOOT_M3
scenario_diff$station_based_nir_acre_feet <- scenario_diff$station_based_nir_m3 / ACRE_FOOT_M3
scenario_diff$difference_m3 <- scenario_diff$rsml_nir_m3 - scenario_diff$station_based_nir_m3
scenario_diff$difference_acre_feet <- scenario_diff$difference_m3 / ACRE_FOOT_M3
scenario_diff$percent_difference_vs_station_based <- 100 * scenario_diff$difference_m3 / scenario_diff$station_based_nir_m3
scenario_diff$difference_direction <- "RS-ML minus continuous station-based (EBK)"
scenario_diff$percent_denominator <- "Continuous station-based (EBK) scenario"
write.csv(scenario_diff, file.path(OUTPUT, "monthly_scenario_differences.csv"), row.names = FALSE)

metadata <- data.frame(
  item = c("Study period", "ETo units", "Precipitation metric", "Precipitation interpolation", "IDW settings", "Net irrigation equation", "Irrigation efficiency", "Almond footprint", "Kc active-season source", "Kc winter source", "Winter Kc convention", "Almond area used"),
  value = c("2014-2024 calendar-month climatology", "mm/day", "Mean of complete monthly precipitation totals", "Inverse-distance weighting", "Power 2; nearest 12 stations; 1,500-km search radius", "max(ETc - precipitation, 0)", "Not applied", "2024 USDA NASS CDL class 75, area-fractional 1-km mask", "Steduto et al. (2012), FAO Irrigation and Drainage Paper 66, Table 1: Sanden (2007) mature-almond values for March-November (https://www.fao.org/4/i2800e/i2800e.pdf)", "Allen et al. (1998), FAO Irrigation and Drainage Paper 56, Table 12: single Kc initial-stage value = 0.40 for almonds without ground cover (https://www.fao.org/4/X0490E/x0490e0b.htm)", "December-February use Kc = 0.40 as a dormant-season convention because FAO Paper 66 has no month-specific almond values for those months.", sprintf("%.1f acres with complete support in all 12 months", almond_area_acres))
)
write.csv(metadata, file.path(OUTPUT, "analysis_metadata.csv"), row.names = FALSE)

cat("Completed almond net irrigation sensitivity analysis. Outputs:", OUTPUT, "\n")
