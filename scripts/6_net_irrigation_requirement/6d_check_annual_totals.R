# =============================================================================
# 6d  Check the annual totals against the difference raster
# Paper: Methods 2.7.2-2.7.3 (consistency check)
# Recomputes the statewide annual NIR difference three ways from the 6c
# outputs, so the value in the Results text and the Figure 8 map trace to one
# source:
#   1. Scenario totals (authoritative): the sum of the 6c monthly volumes.
#   2. The annual difference raster summed with the same terra::cellSize()
#      cell areas (equals 1 to within floating-point error).
#   3. The same raster summed with a nominal 1,000,000 m2 per 1-km cell, which
#      gives about 2 acre-feet less because terra's cell areas are slightly larger.
# Inputs:  outputs/6_net_irrigation_requirement/6c_almond_net_irrigation/
# Outputs: outputs/6_net_irrigation_requirement/6d_annual_total_check/annual_nir_totals_reconciliation.csv
# Run from the repository root (open ETo-RS-ML.Rproj).
# =============================================================================

if (!file.exists("CITATION.cff")) stop("Run this script from the repository root.", call. = FALSE)
if (!requireNamespace("terra", quietly = TRUE)) stop("Package 'terra' is required.", call. = FALSE)
library(terra)

IN  <- file.path("outputs", "6_net_irrigation_requirement", "6c_almond_net_irrigation")
OUT <- file.path("outputs", "6_net_irrigation_requirement", "6d_annual_total_check")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
ACRE_FOOT_M3 <- 1233.48184   # same constant as 6c

annual <- read.csv(file.path(IN, "annual_water_accounting_summary.csv"), check.names = FALSE)
rsml_m3 <- annual$net_irrigation_requirement_m3[annual$eto_source == "RS-ML"]
ebk_m3  <- annual$net_irrigation_requirement_m3[annual$eto_source == "EBK CIMIS PM"]

r_rsml <- rast(file.path(IN, "rsml_annual_nir_mm_almond_fraction_weighted.tif"))
r_ebk  <- rast(file.path(IN, "ebk_annual_nir_mm_almond_fraction_weighted.tif"))
r_diff <- rast(file.path(IN, "rsml_minus_ebk_annual_nir_mm_almond_fraction_weighted.tif"))
mask   <- rast(file.path(IN, "almond_fraction_1km_supported_all_months.tif"))
stopifnot(compareGeom(r_rsml, r_diff), compareGeom(r_ebk, r_diff), compareGeom(mask, r_diff))

# Same valid-cell set in every layer: the 6c all-month supported almond mask.
cells_diff <- global(!is.na(r_diff), "sum")[1, 1]
cells_mask <- global(mask > 0, "sum", na.rm = TRUE)[1, 1]
same_cells <- global(xor(!is.na(r_diff), !is.na(r_rsml)) | xor(!is.na(r_diff), mask > 0), "sum", na.rm = TRUE)[1, 1] == 0

cell_area <- cellSize(r_diff, unit = "m")          # as in 6c
vol <- function(depth_mm, area) as.numeric(global((depth_mm / 1000) * area, "sum", na.rm = TRUE)[1, 1])
nominal <- 1e6

rows <- data.frame(
  quantity = c(
    "RS-ML annual NIR (scenario total, 6c)",
    "Continuous station-based (EBK) annual NIR (scenario total, 6c)",
    "RS-ML minus station-based (scenario totals, 6c) [AUTHORITATIVE]",
    "RS-ML annual raster summed, terra::cellSize areas",
    "Station-based annual raster summed, terra::cellSize areas",
    "Difference raster summed, terra::cellSize areas",
    "Difference raster summed, nominal 1,000,000 m2 per cell"
  ),
  volume_m3 = c(
    rsml_m3, ebk_m3, rsml_m3 - ebk_m3,
    vol(r_rsml, cell_area), vol(r_ebk, cell_area), vol(r_diff, cell_area),
    vol(r_diff, nominal)
  ),
  cell_area_treatment = c(rep("terra::cellSize(template, unit = 'm')", 6), "1,000,000 m2 (nominal 1 km x 1 km)"),
  stringsAsFactors = FALSE
)
rows$acre_feet <- rows$volume_m3 / ACRE_FOOT_M3
rows$acre_feet_whole <- round(rows$acre_feet)
rows$valid_cells <- cells_diff
rows$same_valid_cells_as_supported_mask <- same_cells && cells_diff == cells_mask

ca <- global(mask(cell_area, r_diff), c("mean", "min", "max"), na.rm = TRUE)
rows$mean_cell_area_m2_in_mask <- c(rep(ca$mean, 6), nominal)

out_file <- file.path(OUT, "annual_nir_totals_reconciliation.csv")
write.csv(rows, out_file, row.names = FALSE)
options(digits = 15)
print(rows[, c("quantity", "volume_m3", "acre_feet", "acre_feet_whole")], row.names = FALSE)
message(sprintf("terra::cellSize over the %d mask cells: mean %.4f m2 (min %.4f, max %.4f)",
                as.integer(cells_diff), ca$mean, ca$min, ca$max))
message("Written: ", out_file)
