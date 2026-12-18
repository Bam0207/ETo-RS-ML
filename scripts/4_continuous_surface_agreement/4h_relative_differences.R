# =============================================================================
# 4h  Relative differences between the RS-ML and continuous station-based surfaces
# Paper: Methods 2.5.2; Results 3.2 (Figure 5 values and Figure 6 maps)
# Percent difference = (RS-ML - EBK) / EBK x 100, where EBK is the continuous
# station-based surface; positive values mean RS-ML ETo is higher. Statistics
# use only cells valid in all twelve months, so every monthly value refers to
# the same spatial footprint. Monthly values: mean EBK ETo, mean signed and
# absolute difference (mm/day), mean difference and MAE relative to the EBK
# area mean (%), percentiles of the cell-level percent difference, and the
# share of cells where RS-ML is higher.
# Inputs:  outputs/4_continuous_surface_agreement/4g_surface_difference_metrics/difference_tifs/
#          outputs/4_continuous_surface_agreement/4c_ebk_surfaces_aligned/
# Outputs: outputs/4_continuous_surface_agreement/4h_relative_differences/
#            rq2_monthly_stats_percent.csv (used by Figure 5 and Results 3.2)
#            relative_difference_percent_12_months.tif (12 layers; mapped in Figure 6)
# Run from the repository root (open ETo-RS-ML.Rproj).
# =============================================================================

options(stringsAsFactors = FALSE)

required_packages <- c("terra", "dplyr")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) {
  stop("Install these packages before running this script: ", paste(missing_packages, collapse = ", "), call. = FALSE)
}
suppressPackageStartupMessages({
  library(terra)
  library(dplyr)
})

if (!file.exists("CITATION.cff")) stop("Run this script from the repository root.", call. = FALSE)
diff_dir <- file.path("outputs", "4_continuous_surface_agreement", "4g_surface_difference_metrics", "difference_tifs")
ebk_dir <- file.path("outputs", "4_continuous_surface_agreement", "4c_ebk_surfaces_aligned")
output_dir <- file.path("outputs", "4_continuous_surface_agreement", "4h_relative_differences")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

month_abbreviations <- month.abb
diff_files <- file.path(diff_dir, sprintf("rsml_minus_ebk_%s.tif", month_abbreviations))
ebk_files <- file.path(ebk_dir, sprintf("ebk_pm_eto_%s.tif", month_abbreviations))
missing_files <- c(diff_files, ebk_files)
missing_files <- missing_files[!file.exists(missing_files)]
if (length(missing_files)) {
  stop("Could not find required raster input(s):\n", paste(missing_files, collapse = "\n"), call. = FALSE)
}

# Read and spatially match the twelve rasters --------------------------------
difference <- rast(diff_files)
names(difference) <- month_abbreviations
ebk <- rast(ebk_files)
names(ebk) <- month_abbreviations

if (!compareGeom(difference, ebk, stopOnError = FALSE)) {
  stop("The RS-ML minus EBK and EBK rasters must share one grid.", call. = FALSE)
}

percent_difference <- 100 * difference / ebk

# Use one complete-data footprint in every month. This is critical for
# intermonth comparison of the summary statistics.
common_valid_mask <- ifel(sum(is.na(percent_difference)) == 0, 1, NA)
percent_difference <- mask(percent_difference, common_valid_mask)
difference <- mask(difference, common_valid_mask)
ebk <- mask(ebk, common_valid_mask)

percent_values <- values(percent_difference, mat = TRUE)
keep <- complete.cases(percent_values)
percent_values <- percent_values[keep, , drop = FALSE]
difference_values <- values(difference, mat = TRUE)[keep, , drop = FALSE]
ebk_values <- values(ebk, mat = TRUE)[keep, , drop = FALSE]
if (!nrow(percent_values)) stop("No cells are valid in all twelve months.", call. = FALSE)

# Monthly relative-difference summary ---------------------------------------
monthly_stats <- bind_rows(lapply(seq_along(month_abbreviations), function(index) {
  relative_difference <- percent_values[, index]
  signed_difference <- difference_values[, index]
  ebk_eto <- ebk_values[, index]
  quantiles <- quantile(relative_difference, c(0.10, 0.25, 0.50, 0.75, 0.90), names = FALSE)
  data.frame(
    month = factor(month_abbreviations[index], levels = month_abbreviations),
    ebk_mean_mm = mean(ebk_eto),
    mean_diff_mm = mean(signed_difference),
    mae_mm = mean(abs(signed_difference)),
    # Difference between the two area means, relative to the EBK area mean.
    mean_diff_pct = 100 * mean(signed_difference) / mean(ebk_eto),
    rel_mae_pct = 100 * mean(abs(signed_difference)) / mean(ebk_eto),
    p10 = quantiles[1],
    p25 = quantiles[2],
    median_pct = quantiles[3],
    p75 = quantiles[4],
    p90 = quantiles[5],
    pct_area_rsml_higher = 100 * mean(signed_difference > 0)
  )
}))
write.csv(monthly_stats, file.path(output_dir, "rq2_monthly_stats_percent.csv"), row.names = FALSE)
print(monthly_stats, digits = 3)

# Masked cell-level percent differences for the Figure 6 maps. Written as 64-bit
# floats so the mapped values are exactly those summarized above.
writeRaster(percent_difference, file.path(output_dir, "relative_difference_percent_12_months.tif"),
  overwrite = TRUE, wopt = list(datatype = "FLT8S", gdal = "COMPRESS=DEFLATE"))
message("Wrote monthly percent statistics and the 12-month relative-difference raster to: ", normalizePath(output_dir))
