# =============================================================================
# 4f  Interpolation cross-validation summary (January, July, October)
# Paper: Methods 2.5.1 (Interpolation method selection); Table 1
# Compares leave-one-out cross-validation of four interpolators applied to the
# same 107-station monthly station-based ETo climatologies (4b):
#   - IDW, ordinary kriging, thin-plate spline: tuned in R (4e); the best setting
#     per method and month is the one with the lowest LOOCV RMSE.
#   - EBK: cross-validated in ArcGIS Pro (Geostatistical Analyst Cross
#     Validation). The per-station tables exported from ArcGIS Pro are
#     summarized with ArcGIS Pro's own definitions, so the summaries reproduce
#     the values ArcGIS Pro displays.
# Pooled values (the Table 1 entries) summarize all 321 station-month
# predictions per method (107 stations x 3 months).
# This script reads saved tables only. It fits no model, recomputes no
# cross-validation and reads no raster.
# Inputs:  outputs/4_continuous_surface_agreement/4d_4f_interpolation_selection/
#            loocv/all_month_candidate_loocv_summary.csv, best_method_settings_by_month.csv (from 4e)
#          data/ebk_arcgis_cross_validation/jan_cv.csv, jul_cv.csv, oct_cv.csv (ArcGIS Pro exports)
#          outputs/4_continuous_surface_agreement/4b_interpolation_inputs/ Jan, Jul, Oct EBK input
#            CSVs (station-order check only)
# Outputs: outputs/4_continuous_surface_agreement/4d_4f_interpolation_selection/
#            ebk_cross_validation_summary.csv, interpolation_rmse_comparison.csv,
#            interpolation_metrics_pooled.csv (drawn as Table 1)
# Run from the repository root (open ETo-RS-ML.Rproj).
# =============================================================================

if (!file.exists("CITATION.cff")) stop("Run this script from the repository root.", call. = FALSE)

out_dir <- file.path("outputs", "4_continuous_surface_agreement", "4d_4f_interpolation_selection")
cv_dir  <- file.path("data", "ebk_arcgis_cross_validation")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

loocv_file <- file.path(out_dir, "loocv", "all_month_candidate_loocv_summary.csv")
best_file  <- file.path(out_dir, "best_method_settings_by_month.csv")
months     <- c("Jan", "Jul", "Oct")
cv_files   <- file.path(cv_dir, paste0(tolower(months), "_cv.csv"))
input_files <- file.path("outputs", "4_continuous_surface_agreement", "4b_interpolation_inputs", sprintf(
  "cimis_pm_eto_climatology_%s_2014_2024_EBK_input.csv", c("01_Jan", "07_Jul", "10_Oct")
))
needed <- c(loocv_file, best_file, cv_files, input_files)
missing <- needed[!file.exists(needed)]
if (length(missing)) stop("Missing input(s):\n", paste(missing, collapse = "\n"), call. = FALSE)

loocv <- read.csv(loocv_file, stringsAsFactors = FALSE)
best  <- read.csv(best_file, stringsAsFactors = FALSE)

r_methods  <- c("IDW", "ordinary_kriging", "thin_plate_spline_gcv")
n_stations <- 107L

# ---- EBK cross-validation summary from the ArcGIS Pro per-station tables ----
# ArcGIS Pro definitions: mean error = mean(Error); RMSE = sqrt(mean(Error^2));
# average standard error = sqrt(mean(StdError^2)); mean standardized error =
# mean(Stdd_Error); RMS standardized error = sqrt(mean(Stdd_Error^2)); coverage =
# share of stations inside the 90% / 95% prediction interval; CRPS = mean(CRPS).
summarize_ebk_cv <- function(month, cv_path, input_path) {
  cv <- read.csv(cv_path, fileEncoding = "UTF-8-BOM", stringsAsFactors = FALSE)
  stations <- read.csv(input_path, stringsAsFactors = FALSE)
  if (nrow(cv) != n_stations || any(cv$Included != "Yes")) {
    stop(month, ": the EBK cross-validation table must include all ", n_stations, " stations.", call. = FALSE)
  }
  # Same stations, same order as the analyzed EBK input (to export precision).
  if (nrow(stations) != nrow(cv) || max(abs(cv$Measured - stations$PM_ETo_mm_day)) > 1e-6) {
    stop(month, ": EBK cross-validation 'Measured' values do not match the EBK input CSV.", call. = FALSE)
  }
  data.frame(
    month = month,
    method = "EBK",
    count = nrow(cv),
    mean_error_mm_day = mean(cv$Error),
    mae_mm_day = mean(abs(cv$Error)),
    rmse_mm_day = sqrt(mean(cv$Error^2)),
    average_standard_error_mm_day = sqrt(mean(cv$StdError^2)),
    mean_standardized_error = mean(cv$Stdd_Error),
    rms_standardized_error = sqrt(mean(cv$Stdd_Error^2)),
    coverage_90_pct = 100 * mean(cv$Interval90 == "Yes"),
    coverage_95_pct = 100 * mean(cv$Interval95 == "Yes"),
    crps = mean(cv$CRPS),
    provenance = paste0(
      "Computed from ", file.path("data", "ebk_arcgis_cross_validation", basename(cv_path)),
      " (ArcGIS Pro Geostatistical Analyst Cross Validation export of the monthly EBK model,",
      " 107-station input outputs/4_continuous_surface_agreement/4b_interpolation_inputs/", basename(input_path), ")"
    ),
    stringsAsFactors = FALSE
  )
}
ebk <- do.call(rbind, Map(summarize_ebk_cv, months, cv_files, input_files))
write.csv(ebk, file.path(out_dir, "ebk_cross_validation_summary.csv"), row.names = FALSE)

# ---- Checks: the saved best settings must be the lowest-RMSE candidates ----
for (m in months) for (meth in r_methods) {
  cand <- loocv[loocv$month == m & loocv$method == meth, ]
  b <- best[best$month == m & best$method == meth, ]
  if (nrow(cand) == 0 || nrow(b) != 1) stop("No unique ", meth, " result for ", m, ".", call. = FALSE)
  if (abs(min(cand$rmse) - b$rmse) > 1e-12) {
    stop("best_method_settings_by_month.csv does not hold the lowest-RMSE ", meth, " candidate for ", m, ".", call. = FALSE)
  }
}
if (any(best$n != n_stations)) stop("An R candidate was not validated on all ", n_stations, " stations.", call. = FALSE)
if (!setequal(ebk$month, months) || any(ebk$count != n_stations)) {
  stop("ebk_cross_validation_summary.csv must have one 107-station row for each of Jan, Jul and Oct.", call. = FALSE)
}

# ---- Comparison table -------------------------------------------------------
method_label <- c(
  IDW = "IDW",
  ordinary_kriging = "Ordinary kriging",
  thin_plate_spline_gcv = "Thin-plate spline",
  EBK = "EBK"
)

setting_text <- function(r) {
  if (r$method == "IDW") return(sprintf("power %s, %s nearest stations", r$power, r$nmax))
  if (r$method == "ordinary_kriging") return(sprintf("%s variogram, %s nearest stations", r$variogram_model, r$nmax))
  "smoothing chosen by GCV"
}

r_rows <- do.call(rbind, lapply(seq_len(nrow(best)), function(i) {
  r <- best[i, ]
  data.frame(
    month = r$month,
    method = method_label[[r$method]],
    selected_setting = setting_text(r),
    n_stations = r$n,
    mean_error_mm_day = r$mean_error,
    mae_mm_day = r$mae,
    rmse_mm_day = r$rmse,
    validation = "R leave-one-out cross-validation (scripts/4_continuous_surface_agreement/4e_compare_interpolation_methods.R)",
    stringsAsFactors = FALSE
  )
}))

ebk_rows <- data.frame(
  month = ebk$month,
  method = "EBK",
  selected_setting = "ArcGIS Pro EBK settings (data/ebk_arcgis_surfaces/README.md)",
  n_stations = ebk$count,
  mean_error_mm_day = ebk$mean_error_mm_day,
  mae_mm_day = ebk$mae_mm_day,
  rmse_mm_day = ebk$rmse_mm_day,
  validation = "ArcGIS Pro cross-validation (data/ebk_arcgis_cross_validation/ per-station tables)",
  stringsAsFactors = FALSE
)

comparison <- rbind(r_rows, ebk_rows)
comparison$month <- factor(comparison$month, levels = months)
comparison$method <- factor(comparison$method, levels = unname(method_label))
comparison <- comparison[order(comparison$month, comparison$method), ]

comparison$rank_within_month <- ave(comparison$rmse_mm_day, comparison$month, FUN = function(x) rank(x, ties.method = "min"))
ebk_rmse <- setNames(ebk$rmse_mm_day, ebk$month)
comparison$rmse_minus_ebk_mm_day <- comparison$rmse_mm_day - ebk_rmse[as.character(comparison$month)]
comparison$rmse_pct_difference_vs_ebk <- 100 * comparison$rmse_minus_ebk_mm_day / ebk_rmse[as.character(comparison$month)]

comparison$month <- as.character(comparison$month)
comparison$method <- as.character(comparison$method)
comparison <- comparison[, c(
  "month", "method", "selected_setting", "n_stations", "mean_error_mm_day", "mae_mm_day",
  "rmse_mm_day", "rank_within_month", "rmse_minus_ebk_mm_day", "rmse_pct_difference_vs_ebk", "validation"
)]
table_file <- file.path(out_dir, "interpolation_rmse_comparison.csv")
write.csv(comparison, table_file, row.names = FALSE)

# ---- Pooled metrics (Jan + Jul + Oct) -------------------------------------------
# Each method is summarized over all 321 station-month predictions (107 stations
# x 3 months). Every month has the same 107 stations, so the pooled values follow
# exactly from the monthly ones: bias and MAE are the means of the monthly
# values, and RMSE is the square root of the mean of the monthly squared RMSEs.
pooled <- do.call(rbind, lapply(split(comparison, comparison$method), function(d) {
  data.frame(
    method = d$method[1],
    n_predictions = sum(d$n_stations),
    bias_mm_day = mean(d$mean_error_mm_day),
    mae_mm_day = mean(d$mae_mm_day),
    rmse_mm_day = sqrt(mean(d$rmse_mm_day^2)),
    stringsAsFactors = FALSE
  )
}))
pooled <- pooled[match(unname(method_label), pooled$method), ]
pooled$rank_abs_bias <- rank(abs(pooled$bias_mm_day), ties.method = "min")
pooled$rank_mae      <- rank(pooled$mae_mm_day, ties.method = "min")
pooled$rank_rmse     <- rank(pooled$rmse_mm_day, ties.method = "min")
pooled_file <- file.path(out_dir, "interpolation_metrics_pooled.csv")
write.csv(pooled, pooled_file, row.names = FALSE)

message("Wrote:\n  ", file.path(out_dir, "ebk_cross_validation_summary.csv"), "\n  ", table_file, "\n  ", pooled_file)
print(pooled, row.names = FALSE, digits = 4)
