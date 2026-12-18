# =============================================================================
# 6b  Prepare the 2024 almond layer from the Cropland Data Layer
# Paper: Methods 2.7.1 (Spatial inputs and alignment)
# Downloads the 2024 USDA NASS Cropland Data Layer for California (CropScape
# service, FIPS 06; about 1 GB, kept in data/external/nass_cdl/), keeps class 75
# (almonds) as 75 and sets every other class to 0 on the native 30-m grid. 6c
# turns this into the fractional almond area of each 1-km cell.
# Inputs:  USDA NASS CropScape GetCDLFile service (year 2024, FIPS 06); public
# Outputs: outputs/6_net_irrigation_requirement/6b_almond_cdl/
#            cdl_2024_ca_almonds_class75.tif, cdl_2024_ca_almonds_class75_provenance.csv
# Run from the repository root (open ETo-RS-ML.Rproj).
# =============================================================================

options(stringsAsFactors = FALSE)
options(timeout = max(3600, getOption("timeout")))

if (!requireNamespace("terra", quietly = TRUE)) {
  stop("Install the terra package before running this script.", call. = FALSE)
}
library(terra)

# ---- Paths -----------------------------------------------------------------
if (!file.exists("CITATION.cff")) stop("Run this script from the repository root.", call. = FALSE)
INPUT_DIR <- file.path("outputs", "6_net_irrigation_requirement", "6b_almond_cdl")
RAW_DIR <- file.path("data", "external", "nass_cdl")
dir.create(RAW_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(INPUT_DIR, recursive = TRUE, showWarnings = FALSE)

RAW_CDL_FILE <- file.path(RAW_DIR, "nass_cdl_2024_california_fips06.tif")
ALMOND_CDL_FILE <- file.path(INPUT_DIR, "cdl_2024_ca_almonds_class75.tif")
METADATA_FILE <- file.path(INPUT_DIR, "cdl_2024_ca_almonds_class75_provenance.csv")

# California state FIPS is 06. This CropScape request resolves to the direct
# GeoTIFF URL below.
SOURCE_REQUEST_URL <- paste0(
  "https://nassgeodata.gmu.edu/axis2/services/CDLService/",
  "GetCDLFile?year=2024&fips=06"
)
SOURCE_DATA_URL <- paste0(
  "https://nassgeodata.gmu.edu/webservice/nass_data_cache/byfips/",
  "CDL_2024_06.tif"
)
CDL_YEAR <- 2024L
ALMOND_CLASS <- 75L

# ---- Download the original California CDL ----------------------------------
if (!file.exists(RAW_CDL_FILE)) {
  message("Downloading the official 2024 California CDL GeoTIFF...")
  tryCatch(
    download.file(SOURCE_DATA_URL, RAW_CDL_FILE, mode = "wb", method = "libcurl"),
    error = function(e) {
      if (file.exists(RAW_CDL_FILE)) unlink(RAW_CDL_FILE)
      stop("CDL download failed: ", conditionMessage(e), call. = FALSE)
    }
  )
} else {
  message("Using existing source raster: ", RAW_CDL_FILE)
}

# ---- Verify and extract class 75 -------------------------------------------
cdl <- rast(RAW_CDL_FILE)
if (nlyr(cdl) != 1) stop("Expected a one-band CDL GeoTIFF.", call. = FALSE)

value_range <- global(cdl, c("min", "max"), na.rm = TRUE)
if (is.na(value_range$max) || value_range$max < ALMOND_CLASS) {
  stop("The downloaded raster does not contain the expected CDL coding.", call. = FALSE)
}

# The state-specific download is already limited to California's CDL extent.
# Keep its grid and projection unchanged; only recode crop classes.
almond_class75 <- ifel(cdl == ALMOND_CLASS, ALMOND_CLASS, 0)
names(almond_class75) <- "nass_cdl_2024_almond_class75"
writeRaster(
  almond_class75,
  ALMOND_CDL_FILE,
  overwrite = TRUE,
  wopt = list(datatype = "INT1U", gdal = c("COMPRESS=LZW"))
)

# ---- Write source and processing provenance --------------------------------
output_raster <- rast(ALMOND_CDL_FILE)
metadata <- data.frame(
  field = c(
    "dataset", "provider", "year", "state_fips", "state", "source_request_url",
    "source_data_url", "download_date", "source_file", "source_md5",
    "source_resolution_m", "source_crs", "spatial_subset", "crop_class",
    "crop_label", "processing", "output_file", "output_md5",
    "output_resolution_m", "output_crs"
  ),
  value = c(
    "Cropland Data Layer (CDL)", "USDA National Agricultural Statistics Service",
    CDL_YEAR, "06", "California", SOURCE_REQUEST_URL, SOURCE_DATA_URL,
    as.character(Sys.Date()), RAW_CDL_FILE, unname(tools::md5sum(RAW_CDL_FILE)),
    paste(res(cdl), collapse = " x "), crs(cdl, proj = TRUE),
    "California state-specific CDL extent returned by FIPS 06 service request; no additional geographic clip",
    ALMOND_CLASS, "Almonds",
    "Retained CDL code 75; recoded all other cells to 0; preserved source grid and CRS",
    ALMOND_CDL_FILE, unname(tools::md5sum(ALMOND_CDL_FILE)),
    paste(res(output_raster), collapse = " x "), crs(output_raster, proj = TRUE)
  ),
  stringsAsFactors = FALSE
)
write.csv(metadata, METADATA_FILE, row.names = FALSE)

message("Completed CDL preparation.")
message("Source raster: ", RAW_CDL_FILE)
message("Almond class-75 raster: ", ALMOND_CDL_FILE)
message("Provenance record: ", METADATA_FILE)
