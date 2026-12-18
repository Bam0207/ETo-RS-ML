# =============================================================================
# 2d  Check the model application against Liu et al.'s July 2018 output
# Paper: Methods 2.3 (RS-ML ETo surface generation) (application check)
# Applies the supplied random forest to Liu et al.'s own July 2018 predictor
# rasters (day of year 196) and compares the result with their published July
# 2018 ETo raster, to confirm the model is applied exactly as intended.
# Inputs:  LIU_MODEL_DIR: predicted_ET0.RData, GEE_ETo_monthly_all/, ETo_monthly_132/
#          (Liu et al.'s files; not distributed)
# Outputs: outputs/2_rsml_eto/2d_model_check_july_2018/ (comparison summary; the
#          reproduced raster is not distributed because it duplicates the authors' product)
# Run from the repository root (open ETo-RS-ML.Rproj).
# =============================================================================

if (!requireNamespace("terra", quietly = TRUE)) stop("Install terra first: install.packages('terra')")
if (!requireNamespace("randomForest", quietly = TRUE)) stop("Install randomForest first: install.packages('randomForest')")

library(terra)
library(randomForest)

if (!file.exists("CITATION.cff")) stop("Run this script from the repository root.", call. = FALSE)
liu_dir <- Sys.getenv("LIU_MODEL_DIR")
if (!nzchar(liu_dir) || !dir.exists(liu_dir)) {
  stop("LIU_MODEL_DIR is unavailable. Check .Renviron and restart R.")
}

day_path <- file.path(liu_dir, "GEE_ETo_monthly_all", "temp_day_monthly_2018_07_unmasked.tif")
night_path <- file.path(liu_dir, "GEE_ETo_monthly_all", "temp_night_monthly_2018_07_unmasked.tif")
reference_path <- file.path(liu_dir, "ETo_monthly_132", "ETo_monthly_2018_07.tif")
model_path <- file.path(liu_dir, "predicted_ET0.RData")

if (!all(file.exists(c(day_path, night_path, reference_path, model_path)))) {
  stop("One or more Liu July 2018 inputs are missing.")
}

# The existing July output is reproduced with DOY 196 (July 15, 2018).
day_of_year <- 196L

load(model_path)
if (!exists("train.forest")) stop("Saved model object train.forest was not found.")

temp_day <- rast(day_path)
temp_night <- rast(night_path)
reference_eto <- rast(reference_path)

if (!compareGeom(temp_day, temp_night, reference_eto, stopOnError = FALSE)) {
  stop("The July predictor and reference rasters are not on the same grid.")
}

doy <- temp_day
values(doy) <- day_of_year
latitude <- init(temp_day, fun = "y")
predictors <- c(temp_day, temp_night, doy, latitude)
names(predictors) <- c("temp.day", "temp.night", "yDate", "lat")

reproduced_eto <- predict(predictors, train.forest, na.rm = TRUE)
names(reproduced_eto) <- "eto_mm_day"
difference <- reproduced_eto - reference_eto
names(difference) <- "reproduced_minus_existing_mm_day"

output_dir <- file.path("outputs", "2_rsml_eto", "2d_model_check_july_2018")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
writeRaster(reproduced_eto, file.path(output_dir, "liu_july_2018_reproduced_eto.tif"), overwrite = TRUE)
writeRaster(difference, file.path(output_dir, "liu_july_2018_reproduction_difference.tif"), overwrite = TRUE)

diff_values <- values(difference, mat = FALSE)
diff_values <- diff_values[is.finite(diff_values)]
summary <- data.frame(
  month = "2018-07",
  day_of_year = day_of_year,
  compared_pixels = length(diff_values),
  mean_bias_mm_day = mean(diff_values),
  mean_absolute_error_mm_day = mean(abs(diff_values)),
  rmse_mm_day = sqrt(mean(diff_values^2)),
  max_absolute_difference_mm_day = max(abs(diff_values))
)
write.csv(summary, file.path(output_dir, "liu_july_2018_reproduction_summary.csv"), row.names = FALSE)

print(summary)
