# =============================================================================
# 4g  Surface difference metrics
# Paper: Methods 2.5.2 (Surface alignment and outputs); Results 3.2.1
# Subtracts the aligned continuous station-based (EBK) surface from the RS-ML
# surface for each calendar month (RS-ML minus continuous station-based, mm/day)
# and summarizes the differences over all cells with both values: mean and
# median difference, raster MAE and RMSE, standard deviation and 90th-percentile
# absolute difference. The two products must share one grid (see 4c).
# Inputs:  outputs/2_rsml_eto/2f_rsml_surfaces/ (12 RS-ML monthly surfaces)
#          outputs/4_continuous_surface_agreement/4c_ebk_surfaces_aligned/ (12 EBK surfaces)
# Outputs: outputs/4_continuous_surface_agreement/4g_surface_difference_metrics/
#            surface_metrics_by_month.csv, surface_grid_audit.csv,
#            difference_tifs/rsml_minus_ebk_<Mon>.tif (signed and absolute)
# Run from the repository root (open ETo-RS-ML.Rproj).
# =============================================================================

options(stringsAsFactors = FALSE)

if (!file.exists("CITATION.cff")) stop("Run this script from the repository root.", call. = FALSE)
RSML_DIR <- file.path("outputs", "2_rsml_eto", "2f_rsml_surfaces")
EBK_DIR <- file.path("outputs", "4_continuous_surface_agreement", "4c_ebk_surfaces_aligned")
SURFACE_OUT <- file.path("outputs", "4_continuous_surface_agreement", "4g_surface_difference_metrics")
DIFF_OUT <- file.path(SURFACE_OUT, "difference_tifs")
invisible(lapply(c(SURFACE_OUT, DIFF_OUT), dir.create, recursive = TRUE, showWarnings = FALSE))

need_package <- function(x) {
  if (!requireNamespace(x, quietly = TRUE)) stop("Install the R package '", x, "' and rerun.", call. = FALSE)
}
need_package("terra")
library(terra)

MONTHS <- month.abb
MONTH_NUMBER <- setNames(seq_along(MONTHS), MONTHS)

month_tif <- function(folder, month, source) {
  if (!dir.exists(folder)) stop(source, " directory does not exist: ", folder, call. = FALSE)
  files <- list.files(folder, pattern = "\\.tif(f)?$", full.names = TRUE, ignore.case = TRUE)
  hit <- files[grepl(paste0("(^|[_-])", month, "([_.-]|$)"), basename(files), ignore.case = TRUE)]
  if (length(hit) != 1L) {
    stop("Expected exactly one ", source, " TIFF containing ", month, " in ", folder, ". Found ", length(hit), ".", call. = FALSE)
  }
  hit
}

if (!dir.exists(EBK_DIR)) stop("Aligned EBK surfaces not found: ", EBK_DIR, call. = FALSE)
rows <- vector("list", 12)
audit <- vector("list", 12)

for (month in MONTHS) {
  rsml_file <- month_tif(RSML_DIR, month, "RS-ML")
  ebk_file <- month_tif(EBK_DIR, month, "EBK prediction")
  rsml <- rast(rsml_file)
  ebk <- rast(ebk_file)
  if (!compareGeom(rsml, ebk, stopOnError = FALSE)) {
    stop("RS-ML and EBK grids do not match for ", month, ". Align EBK to the RS-ML grid before rerunning.", call. = FALSE)
  }

  difference <- rsml - ebk
  absolute_difference <- abs(difference)
  names(difference) <- "rsml_minus_ebk_mm_day"
  names(absolute_difference) <- "absolute_difference_mm_day"
  writeRaster(difference, file.path(DIFF_OUT, paste0("rsml_minus_ebk_", month, ".tif")),
    overwrite = TRUE, wopt = list(datatype = "FLT4S", gdal = "COMPRESS=DEFLATE"))
  writeRaster(absolute_difference, file.path(DIFF_OUT, paste0("rsml_minus_ebk_", month, "_absolute.tif")),
    overwrite = TRUE, wopt = list(datatype = "FLT4S", gdal = "COMPRESS=DEFLATE"))

  values_d <- values(difference, mat = FALSE)
  values_d <- values_d[is.finite(values_d)]
  if (!length(values_d)) stop("No overlapping cells for ", month, call. = FALSE)
  abs_d <- abs(values_d)
  i <- MONTH_NUMBER[[month]]
  rows[[i]] <- data.frame(
    month = i, month_name = month, n_pixels = length(values_d),
    mean_difference_mm_day = mean(values_d),
    median_difference_mm_day = median(values_d),
    raster_mae_mm_day = mean(abs_d),
    raster_rmse_mm_day = sqrt(mean(values_d^2)),
    sd_difference_mm_day = sd(values_d),
    p90_absolute_difference_mm_day = as.numeric(quantile(abs_d, 0.90, names = FALSE))
  )
  audit[[i]] <- data.frame(
    month = i, month_name = month, rsml_file = basename(rsml_file), ebk_file = basename(ebk_file),
    crs_matches = same.crs(rsml, ebk), ncol = ncol(rsml), nrow = nrow(rsml),
    xmin = xmin(rsml), xmax = xmax(rsml), ymin = ymin(rsml), ymax = ymax(rsml)
  )
}

write.csv(do.call(rbind, rows), file.path(SURFACE_OUT, "surface_metrics_by_month.csv"), row.names = FALSE)
write.csv(do.call(rbind, audit), file.path(SURFACE_OUT, "surface_grid_audit.csv"), row.names = FALSE)
cat("Surface comparison completed:", SURFACE_OUT, "\n")
