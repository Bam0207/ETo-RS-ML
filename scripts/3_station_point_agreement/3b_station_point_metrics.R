# =============================================================================
# 3b  Station-month table and point-prediction metrics
# Paper: Methods 2.4 (supporting table); used by 5b and Figures 2-4
# Builds the station-month table that pairs station-based ETo with RS-ML ETo
# predicted at the 107 station points (2e), and summarizes agreement overall,
# by month, and by station: mean bias (MBE), MAE, RMSE, MAPE, percent bias
# (PBIAS), Pearson r and r-squared. Signed difference = RS-ML minus station-based.
# The station-point statistics reported in the paper (105 stations, RS-ML
# sampled from the statewide surfaces) come from 3a. This table supplies the
# station names and station-based values used in Figures 2-4 and the station-
# month input to the weather climatologies (5b).
# Inputs:  outputs/2_rsml_eto/2e_rsml_station_predictions/
#            liu_vs_cimis_core107_monthly_climatology_comparison.csv
#          outputs/1_station_based_eto/1c_station_locations/cimis_statewide_core107_gee_points.csv
# Outputs: outputs/3_station_point_agreement/3b_station_point_metrics/
#            station_month_residuals.csv, station_metrics_overall.csv,
#            station_metrics_by_month.csv, station_metrics_by_station.csv,
#            station_map_summary.csv
# Run from the repository root (open ETo-RS-ML.Rproj).
# =============================================================================

options(stringsAsFactors = FALSE)

if (!file.exists("CITATION.cff")) stop("Run this script from the repository root.", call. = FALSE)
STATION_OUT <- file.path("outputs", "3_station_point_agreement", "3b_station_point_metrics")
dir.create(STATION_OUT, recursive = TRUE, showWarnings = FALSE)

MONTHS <- month.abb

metrics <- function(observed, predicted) {
  keep <- is.finite(observed) & is.finite(predicted)
  observed <- observed[keep]
  predicted <- predicted[keep]
  if (length(observed) < 2L) stop("At least two paired values are required.", call. = FALSE)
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

by_group_metrics <- function(x, group = NULL) {
  if (is.null(group)) return(metrics(x$pm_eto_mm_day, x$liu_eto_mm_day))
  out <- do.call(rbind, lapply(split(x, x[[group]]), function(z) {
    cbind(z[1, group, drop = FALSE], metrics(z$pm_eto_mm_day, z$liu_eto_mm_day))
  }))
  rownames(out) <- NULL
  out
}

comparison_file <- file.path("outputs", "2_rsml_eto", "2e_rsml_station_predictions", "liu_vs_cimis_core107_monthly_climatology_comparison.csv")
point_file <- file.path("outputs", "1_station_based_eto", "1c_station_locations", "cimis_statewide_core107_gee_points.csv")
if (!file.exists(comparison_file) || !file.exists(point_file)) stop("Missing statewide station-comparison inputs.", call. = FALSE)

x <- read.csv(comparison_file, check.names = FALSE)
points <- read.csv(point_file, check.names = FALSE)
x$station_id <- as.character(x$station_id)
points$station_id <- as.character(points$station_id)
required <- c("station_id", "month", "pm_eto_mm_day", "liu_eto_mm_day")
if (!all(required %in% names(x))) stop("Comparison data missing: ", paste(setdiff(required, names(x)), collapse = ", "), call. = FALSE)

x$signed_error_mm_day <- x$liu_eto_mm_day - x$pm_eto_mm_day
x$absolute_error_mm_day <- abs(x$signed_error_mm_day)
x$absolute_percentage_error_percent <- ifelse(x$pm_eto_mm_day > 0, 100 * x$absolute_error_mm_day / x$pm_eto_mm_day, NA_real_)
x$month_name <- factor(MONTHS[x$month], levels = MONTHS, ordered = TRUE)
station_month <- merge(x, points, by = "station_id", all.x = TRUE, sort = FALSE)
station_month <- station_month[order(as.integer(station_month$station_id), station_month$month), ]

write.csv(station_month, file.path(STATION_OUT, "station_month_residuals.csv"), row.names = FALSE)
write.csv(by_group_metrics(station_month), file.path(STATION_OUT, "station_metrics_overall.csv"), row.names = FALSE)
write.csv(by_group_metrics(station_month, "month"), file.path(STATION_OUT, "station_metrics_by_month.csv"), row.names = FALSE)
write.csv(by_group_metrics(station_month, "station_id"), file.path(STATION_OUT, "station_metrics_by_station.csv"), row.names = FALSE)

map_summary <- aggregate(
  cbind(pm_eto_mm_day, liu_eto_mm_day, signed_error_mm_day, absolute_error_mm_day) ~ station_id,
  station_month, mean
)
map_summary <- merge(map_summary, points, by = "station_id", all.x = TRUE)
names(map_summary)[names(map_summary) == "signed_error_mm_day"] <- "mean_bias_mm_day"
names(map_summary)[names(map_summary) == "absolute_error_mm_day"] <- "mean_mae_mm_day"
write.csv(map_summary, file.path(STATION_OUT, "station_map_summary.csv"), row.names = FALSE)
cat("Station metrics completed:", STATION_OUT, "\n")
