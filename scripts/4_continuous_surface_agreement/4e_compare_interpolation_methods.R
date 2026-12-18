# =============================================================================
# 4e  Tune and cross-validate the alternative interpolators
# Paper: Methods 2.5.1 (Interpolation method selection)
# For January, July and October: tunes IDW (powers 1-3, 8-40 neighbours) and
# ordinary kriging (spherical, exponential, Gaussian variograms; 8-40 neighbours)
# by leave-one-out cross-validation, fits a thin-plate spline with smoothing
# chosen by generalized cross-validation, keeps the lowest-RMSE setting per
# method and month, and maps each best setting on the common 1-km grid.
# Run after 4d.
# Inputs:  outputs/4_continuous_surface_agreement/4b_interpolation_inputs/ (Jan, Jul, Oct)
#          outputs/4_continuous_surface_agreement/4c_ebk_surfaces_aligned/ (grid template)
# Outputs: outputs/4_continuous_surface_agreement/4d_4f_interpolation_selection/
#            loocv/ (candidate predictions and summaries), best_method_settings_by_month.csv,
#            candidate_rasters/
# Run from the repository root (open ETo-RS-ML.Rproj).
# =============================================================================

x_field <- "x_ca_albers_m"
y_field <- "y_ca_albers_m"
eto_field <- "PM_ETo_mm_day"
station_coordinate_crs <- "EPSG:3310"

# Deliberately modest, documented tuning grids.
idw_powers <- c(1, 1.5, 2, 2.5, 3)
neighbour_counts <- c(8, 12, 20, 40)
variogram_models <- c("Sph", "Exp", "Gau")

# --------------------------------------------------------------------------- #

if (!file.exists("CITATION.cff")) stop("Run this script from the repository root.", call. = FALSE)
project_root <- "."
needed <- c("sf", "terra", "gstat", "fields")
missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install these packages first: ", paste(missing, collapse = ", "), call. = FALSE)
invisible(lapply(needed, library, character.only = TRUE))

months <- data.frame(
  month = c("Jan", "Jul", "Oct"),
  csv = file.path(project_root, "outputs", "4_continuous_surface_agreement", "4b_interpolation_inputs", c(
    "cimis_pm_eto_climatology_01_Jan_2014_2024_EBK_input.csv",
    "cimis_pm_eto_climatology_07_Jul_2014_2024_EBK_input.csv",
    "cimis_pm_eto_climatology_10_Oct_2014_2024_EBK_input.csv"
  )),
  template = file.path(project_root, "outputs", "4_continuous_surface_agreement", "4c_ebk_surfaces_aligned", c(
    "ebk_pm_eto_Jan.tif", "ebk_pm_eto_Jul.tif", "ebk_pm_eto_Oct.tif"
  )),
  stringsAsFactors = FALSE
)

out_dir <- file.path(project_root, "outputs", "4_continuous_surface_agreement", "4d_4f_interpolation_selection")
cv_dir <- file.path(out_dir, "loocv")
raster_dir <- file.path(out_dir, "candidate_rasters")
dir.create(cv_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(raster_dir, recursive = TRUE, showWarnings = FALSE)

read_points <- function(csv_path) {
  d <- utils::read.csv(csv_path, check.names = FALSE)
  needed_columns <- c(x_field, y_field, eto_field)
  if (!all(needed_columns %in% names(d))) {
    stop("CSV is missing: ", paste(setdiff(needed_columns, names(d)), collapse = ", "), call. = FALSE)
  }
  d[needed_columns] <- lapply(d[needed_columns], as.numeric)
  if (any(!stats::complete.cases(d[needed_columns]))) stop("CSV contains missing coordinates or ETo.", call. = FALSE)
  sf::st_as_sf(d, coords = c(x_field, y_field), crs = station_coordinate_crs, remove = FALSE)
}

metrics <- function(x) {
  x <- x[is.finite(x$prediction) & is.finite(x$observed), , drop = FALSE]
  err <- x$prediction - x$observed
  data.frame(
    n = nrow(x),
    mean_error = mean(err),
    mae = mean(abs(err)),
    rmse = sqrt(mean(err^2)),
    stringsAsFactors = FALSE
  )
}

# A variogram is fitted inside each holdout iteration: the withheld station is
# never used to fit its own prediction model.
fit_variogram <- function(train, model_name) {
  max_distance <- max(as.numeric(sf::st_distance(train)))
  empirical <- gstat::variogram(stats::as.formula(paste(eto_field, "~ 1")), train,
    cutoff = max_distance / 2, width = max_distance / 30
  )
  initial <- gstat::vgm(
    psill = stats::var(train[[eto_field]]) * 0.9,
    model = model_name,
    range = max_distance / 4,
    nugget = stats::var(train[[eto_field]]) * 0.1
  )
  suppressWarnings(gstat::fit.variogram(empirical, initial))
}

cv_idw <- function(points, power, nmax) {
  do.call(rbind, lapply(seq_len(nrow(points)), function(i) {
    train <- points[-i, ]
    test <- points[i, ]
    pred <- tryCatch(
      gstat::idw(stats::as.formula(paste(eto_field, "~ 1")), train, test,
        idp = power, nmax = nmax
      )$var1.pred,
      error = function(e) NA_real_
    )
    data.frame(station_row = i, observed = test[[eto_field]], prediction = pred)
  }))
}

cv_ok <- function(points, model_name, nmax) {
  do.call(rbind, lapply(seq_len(nrow(points)), function(i) {
    train <- points[-i, ]
    test <- points[i, ]
    result <- tryCatch({
      vgm_fit <- fit_variogram(train, model_name)
      prediction <- gstat::krige(
        stats::as.formula(paste(eto_field, "~ 1")), train, test,
        model = vgm_fit, nmax = nmax
      )
      data.frame(prediction = prediction$var1.pred, standard_error = sqrt(prediction$var1.var))
    }, error = function(e) data.frame(prediction = NA_real_, standard_error = NA_real_))
    data.frame(station_row = i, observed = test[[eto_field]], result)
  }))
}

# Tps chooses its smoothing parameter by generalized cross-validation (GCV)
# independently within every LOOCV training set.
cv_tps <- function(points) {
  xy <- sf::st_coordinates(points)
  do.call(rbind, lapply(seq_len(nrow(points)), function(i) {
    keep <- setdiff(seq_len(nrow(points)), i)
    result <- tryCatch({
      fit <- fields::Tps(xy[keep, , drop = FALSE], points[[eto_field]][keep])
      data.frame(
        prediction = as.numeric(stats::predict(fit, xy[i, , drop = FALSE])),
        lambda = fit$lambda
      )
    }, error = function(e) data.frame(prediction = NA_real_, lambda = NA_real_))
    data.frame(station_row = i, observed = points[[eto_field]][i], result)
  }))
}

run_month <- function(month, csv_path, template_path) {
  message("\n--- ", month, ": reading inputs ---")
  points <- read_points(csv_path)
  template <- terra::rast(template_path)

  summaries <- list()
  candidates <- list()
  k <- 1

  for (power in idw_powers) for (nmax in neighbour_counts) {
    message(month, " IDW: power=", power, ", neighbours=", nmax)
    cv <- cv_idw(points, power, nmax)
    cv$method <- "IDW"; cv$power <- power; cv$variogram_model <- NA_character_; cv$nmax <- nmax
    cv$standard_error <- NA_real_; cv$lambda <- NA_real_
    candidates[[k]] <- cv
    s <- cbind(method = "IDW", power = power, variogram_model = NA_character_, nmax = nmax, metrics(cv))
    summaries[[k]] <- s; k <- k + 1
  }

  for (model_name in variogram_models) for (nmax in neighbour_counts) {
    message(month, " ordinary kriging: ", model_name, ", neighbours=", nmax)
    cv <- cv_ok(points, model_name, nmax)
    cv$method <- "ordinary_kriging"; cv$power <- NA_real_; cv$variogram_model <- model_name; cv$nmax <- nmax
    cv$lambda <- NA_real_
    candidates[[k]] <- cv
    s <- cbind(method = "ordinary_kriging", power = NA_real_, variogram_model = model_name, nmax = nmax, metrics(cv))
    summaries[[k]] <- s; k <- k + 1
  }

  message(month, " thin-plate spline: GCV smoothing")
  cv <- cv_tps(points)
  cv$method <- "thin_plate_spline_gcv"; cv$power <- NA_real_; cv$variogram_model <- NA_character_; cv$nmax <- NA_real_
  cv$standard_error <- NA_real_
  candidates[[k]] <- cv
  summaries[[k]] <- cbind(method = "thin_plate_spline_gcv", power = NA_real_, variogram_model = NA_character_, nmax = NA_real_, metrics(cv))

  cv_all <- do.call(rbind, candidates)
  summary_all <- do.call(rbind, summaries)
  summary_all$month <- month
  cv_all$month <- month
  utils::write.csv(cv_all, file.path(cv_dir, paste0(month, "_all_candidate_loocv_predictions.csv")), row.names = FALSE)
  utils::write.csv(summary_all, file.path(cv_dir, paste0(month, "_candidate_loocv_summary.csv")), row.names = FALSE)

  list(points = points, template = template, summary = summary_all)
}

month_results <- Map(run_month, months$month, months$csv, months$template)
all_summary <- do.call(rbind, lapply(month_results, `[[`, "summary"))
utils::write.csv(all_summary, file.path(cv_dir, "all_month_candidate_loocv_summary.csv"), row.names = FALSE)

best_for_method <- function(summary, method) {
  s <- summary[summary$method == method, , drop = FALSE]
  s[which.min(s$rmse), , drop = FALSE]
}

best_settings <- do.call(rbind, lapply(split(all_summary, all_summary$month), function(s) {
  rbind(
    best_for_method(s, "IDW"),
    best_for_method(s, "ordinary_kriging"),
    best_for_method(s, "thin_plate_spline_gcv")
  )
}))
utils::write.csv(best_settings, file.path(out_dir, "best_method_settings_by_month.csv"), row.names = FALSE)

predict_to_template <- function(points, template, method_row) {
  grid <- terra::as.data.frame(template, xy = TRUE, cells = TRUE, na.rm = TRUE)
  grid_sf <- sf::st_as_sf(grid, coords = c("x", "y"), crs = terra::crs(template))
  formula <- stats::as.formula(paste(eto_field, "~ 1"))

  if (method_row$method == "IDW") {
    pred <- gstat::idw(formula, points, grid_sf, idp = method_row$power, nmax = method_row$nmax)$var1.pred
  } else if (method_row$method == "ordinary_kriging") {
    vgm_fit <- fit_variogram(points, method_row$variogram_model)
    pred <- gstat::krige(formula, points, grid_sf, model = vgm_fit, nmax = method_row$nmax)$var1.pred
  } else {
    fit <- fields::Tps(sf::st_coordinates(points), points[[eto_field]])
    pred <- as.numeric(stats::predict(fit, sf::st_coordinates(grid_sf)))
  }

  out <- template
  terra::values(out) <- NA_real_
  out[grid$cell] <- pred
  out
}

message("\n--- Exporting best candidate rasters ---")
for (i in seq_len(nrow(months))) {
  month <- months$month[i]
  current <- best_settings[best_settings$month == month, , drop = FALSE]
  for (j in seq_len(nrow(current))) {
    method <- current$method[j]
    message(month, ": ", method)
    raster <- predict_to_template(month_results[[i]]$points, month_results[[i]]$template, current[j, , drop = FALSE])
    terra::writeRaster(
      raster,
      file.path(raster_dir, paste0(tolower(month), "_", method, "_best.tif")),
      overwrite = TRUE, gdal = c("COMPRESS=LZW")
    )
  }
}

message(
  "\nComplete. Review these first:\n  ",
  file.path(cv_dir, "all_month_candidate_loocv_summary.csv"),
  "\n  ", file.path(out_dir, "best_method_settings_by_month.csv"),
  "\n\nBest rasters are in:\n  ", raster_dir
)
