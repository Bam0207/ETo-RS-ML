# =============================================================================
# 2f  Build the statewide RS-ML ETo surfaces
# Paper: Methods 2.3 (RS-ML ETo surface generation)
# Applies the supplied random forest to the 12 statewide monthly predictor stacks
# from Earth Engine (2b) for each year 2014-2024 (day of year = 15th of the month),
# then averages the 11 yearly predictions in each cell, ignoring missing ones, to
# give 12 monthly ETo climatology surfaces (mm/day, EPSG:3310, 1 km).
# Inputs:  data/external/gee_statewide_predictors/ (from 2b; or LIU_STATEWIDE_PREDICTOR_DIR)
#          LIU_MODEL_DIR/predicted_ET0.RData
# Outputs: outputs/2_rsml_eto/2f_rsml_surfaces/
#            liu_rs_ml_eto_climatology_<Mon>_2014_2024.tif (12), grid audit CSV
# Run from the repository root (open ETo-RS-ML.Rproj).
# =============================================================================

options(stringsAsFactors = FALSE)
if (!requireNamespace("terra", quietly = TRUE)) stop("Install terra first.")
if (!requireNamespace("randomForest", quietly = TRUE)) stop("Install randomForest first.")
library(terra)
library(randomForest)

if (!file.exists("CITATION.cff")) stop("Run this script from the repository root.", call. = FALSE)
predictor_dir <- Sys.getenv("LIU_STATEWIDE_PREDICTOR_DIR", unset = file.path("data", "external", "gee_statewide_predictors"))
liu_dir <- Sys.getenv("LIU_MODEL_DIR")
model_path <- file.path(liu_dir, "predicted_ET0.RData")
output_dir <- file.path("outputs", "2_rsml_eto", "2f_rsml_surfaces")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

years <- 2014:2024
month_names <- month.abb
input_paths <- file.path(predictor_dir, paste0("liu_statewide_predictors_", month_names, "_2014_2024.tif"))
if (!all(file.exists(input_paths))) stop("Missing GEE monthly stack(s):\n", paste(input_paths[!file.exists(input_paths)], collapse = "\n"))
if (!file.exists(model_path)) stop("Liu saved model not found: ", model_path)

stacks <- lapply(input_paths, rast)
template <- stacks[[1]]
if (!all(vapply(stacks, function(x) compareGeom(template, x, stopOnError = FALSE), logical(1)))) stop("GEE stacks do not share one grid.")
if (!same.crs(template, rast(nrows = 1, ncols = 1, crs = "EPSG:3310"))) stop("GEE stacks are not EPSG:3310.")

load(model_path)
if (!exists("train.forest")) stop("Saved Liu model object train.forest was not found.")
work_dir <- file.path(tempdir(), "liu_statewide_prediction_work")
dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
audit <- vector("list", 12)

# terra::predict() can exceed memory on a 500-tree forest and a full statewide
# grid. This explicit block writer keeps only a small group of cells in memory.
predict_rf_blockwise <- function(inputs, model, filename) {
  output <- rast(inputs[[1]])
  names(output) <- "liu_rs_ml_eto_mm_day"
  blocks_info <- blocks(inputs, n = 200)
  writeStart(output, filename, overwrite = TRUE,
             wopt = list(datatype = "FLT4S", gdal = "COMPRESS=DEFLATE"))
  readStart(inputs)
  for (i in seq_len(blocks_info$n)) {
    values_block <- readValues(inputs, row = blocks_info$row[i], nrows = blocks_info$nrows[i], mat = TRUE)
    prediction_block <- rep(NA_real_, nrow(values_block))
    usable <- stats::complete.cases(values_block)
    if (any(usable)) {
      model_data <- as.data.frame(values_block[usable, , drop = FALSE])
      names(model_data) <- c("temp.day", "temp.night", "yDate", "lat")
      prediction_block[usable] <- as.numeric(predict(model, newdata = model_data))
    }
    writeValues(output, prediction_block, blocks_info$row[i], blocks_info$nrows[i])
  }
  output <- writeStop(output)
  readStop(inputs)
  output
}

for (month in 1:12) {
  stack <- stacks[[month]]
  prediction_paths <- character(0)
  for (year in years) {
    cat("Processing", month_names[month], year, "\n")
    suffix <- sprintf("%04d_%02d", year, month)
    day_name <- paste0("temp_day_", suffix)
    night_name <- paste0("temp_night_", suffix)
    if (!all(c(day_name, night_name, "lat") %in% names(stack))) stop("Expected bands are missing from ", input_paths[month])
    day <- stack[[day_name]]
    doy <- day
    values(doy) <- as.integer(format(as.Date(sprintf("%04d-%02d-15", year, month)), "%j"))
    inputs <- c(day, stack[[night_name]], doy, stack[["lat"]])
    names(inputs) <- c("temp.day", "temp.night", "yDate", "lat")
    prediction_path <- file.path(work_dir, sprintf("prediction_%04d_%02d.tif", year, month))
    predict_rf_blockwise(
      inputs, train.forest,
      prediction_path
    )
    prediction_paths <- c(prediction_paths, prediction_path)
  }

  # Average the eleven completed prediction files directly. This avoids
  # constructing a large in-memory raster expression during accumulation.
  prediction_stack <- rast(prediction_paths)
  climatology <- app(prediction_stack, fun = mean, na.rm = TRUE)
  valid_year_count <- app(!is.na(prediction_stack), fun = sum)
  names(climatology) <- "liu_rs_ml_eto_mm_day"
  output_path <- file.path(output_dir, sprintf("liu_rs_ml_eto_climatology_%s_2014_2024.tif", month_names[month]))
  writeRaster(climatology, output_path, overwrite = TRUE, wopt = list(datatype = "FLT4S", gdal = "COMPRESS=DEFLATE"))
  audit[[month]] <- data.frame(month = month, month_name = month_names[month], file = basename(output_path), crs = crs(climatology, proj = TRUE), ncol = ncol(climatology), nrow = nrow(climatology), xmin = xmin(climatology), xmax = xmax(climatology), ymin = ymin(climatology), ymax = ymax(climatology), min_years_per_pixel = global(valid_year_count, "min", na.rm = TRUE)[1,1], max_years_per_pixel = global(valid_year_count, "max", na.rm = TRUE)[1,1])
}

final_paths <- file.path(output_dir, sprintf("liu_rs_ml_eto_climatology_%s_2014_2024.tif", month_names))
final_rasters <- lapply(final_paths, rast)
if (!all(vapply(final_rasters, function(x) compareGeom(final_rasters[[1]], x, stopOnError = FALSE), logical(1)))) stop("Final output TIFFs do not share one grid.")
write.csv(do.call(rbind, audit), file.path(output_dir, "liu_rs_ml_eto_climatology_grid_audit.csv"), row.names = FALSE)
cat("Created 12 EPSG:3310 Liu RS-ML climatology TIFFs in", output_dir, "\n")
