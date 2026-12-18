# =============================================================================
# 4c  Align the EBK surfaces to the RS-ML grid
# Paper: Methods 2.5.2 (Surface alignment and outputs)
# Resamples the 12 continuous station-based ETo surfaces produced by Empirical
# Bayesian Kriging in ArcGIS Pro (data/ebk_arcgis_surfaces/) to the RS-ML grid
# (EPSG:3310, 1 km, 922 x 1057 cells, extent -381000 541000 -606000 451000) with
# bilinear interpolation (terra::resample), so both products share one grid.
# EBK model settings are documented in data/ebk_arcgis_surfaces/README.md.
# Inputs:  data/ebk_arcgis_surfaces/cimis_ebk_eto_<mon>_2014_2024*.tif (ArcGIS Pro EBK exports)
#          outputs/2_rsml_eto/2f_rsml_surfaces/liu_rs_ml_eto_climatology_Jan_2014_2024.tif (grid template)
# Outputs: outputs/4_continuous_surface_agreement/4c_ebk_surfaces_aligned/ebk_pm_eto_<Mon>.tif (12)
# Run from the repository root (open ETo-RS-ML.Rproj).
# =============================================================================

if (!requireNamespace("terra", quietly = TRUE)) stop("Install the terra package first.", call. = FALSE)
library(terra)

if (!file.exists("CITATION.cff")) stop("Run this script from the repository root.", call. = FALSE)

native_dir <- file.path("data", "ebk_arcgis_surfaces")
template   <- rast(file.path("outputs", "2_rsml_eto", "2f_rsml_surfaces", "liu_rs_ml_eto_climatology_Jan_2014_2024.tif"))
output_dir <- file.path("outputs", "4_continuous_surface_agreement", "4c_ebk_surfaces_aligned")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

expected_extent <- ext(-381000, 541000, -606000, 451000)
if (!isTRUE(all.equal(ext(template), expected_extent)) || ncol(template) != 922L || nrow(template) != 1057L) {
  stop("The RS-ML template is not the expected statewide 922 x 1057 grid.", call. = FALSE)
}

for (m in month.abb) {
  native_file <- list.files(native_dir,
    pattern = paste0("^cimis_ebk_eto_", tolower(m), "_2014_2024.*\\.tif$"), full.names = TRUE)
  if (length(native_file) != 1L) stop("Expected one native EBK raster for ", m, "; found ", length(native_file), ".", call. = FALSE)
  native <- rast(native_file)
  if (!same.crs(native, template)) stop("CRS mismatch for ", m, "; do not resample across projections.", call. = FALSE)
  aligned <- resample(native, template, method = "bilinear")
  out_file <- file.path(output_dir, paste0("ebk_pm_eto_", m, ".tif"))
  writeRaster(aligned, out_file, overwrite = TRUE, datatype = "FLT4S", gdal = c("COMPRESS=LZW"))
  if (!compareGeom(rast(out_file), template, stopOnError = FALSE)) stop("Written grid does not match the template for ", m, call. = FALSE)
  cat(m, ": ", basename(native_file), " -> ", basename(out_file), "\n", sep = "")
}
