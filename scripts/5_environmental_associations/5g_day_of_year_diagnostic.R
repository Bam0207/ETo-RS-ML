# =============================================================================
# 5g  Day-of-year diagnostic for the December-January increase
# Paper: Methods 2.6.3; Discussion 4.2; Appendix Figure A2
# The RS-ML model takes day of year (yDate) as a plain number, so December 15
# (day 349) and January 15 (day 15) sit at opposite ends of its range. These tests
# check whether that alone produces the jump in RS-ML ETo from December to
# January. Diagnostic only: the analyzed surfaces are not changed.
# Tests
#   1. Swap test at the 107 stations: predict every December and January
#      station-year with its own LST and latitude, changing only yDate
#      (December 15 = 349/350 vs January 15 = 15).
#   2. Day-of-year sweep: hold each station's mean December-January LST and its
#      latitude fixed and predict for yDate 1-366.
#   3. Split structure: where the forest places its yDate split thresholds
#      (yDate is a plain number in the model, so day 1 and day 365 are far apart).
#   4. Statewide LST: December vs January day and night LST (2014-2024 means),
#      valid-pixel coverage by year, and Jan minus Dec difference rasters.
#   5. Statewide counterfactual (sampled pixels): January predictions with the
#      December yDate, and December predictions with the January yDate.
# Inputs:  LIU_MODEL_DIR/predicted_ET0.RData (from Liu et al.)
#          outputs/2_rsml_eto/2e_rsml_station_predictions/ (station predictors)
#          outputs/2_rsml_eto/2f_rsml_surfaces/ (December and January surfaces)
#          data/external/gee_statewide_predictors/ (December and January stacks from 2b; or
#          LIU_STATEWIDE_PREDICTOR_DIR / LIU_STATEWIDE_PREDICTOR_ZIP)
# Outputs: outputs/5_environmental_associations/5g_day_of_year_diagnostic/
#            swap test, day-of-year sweep, yDate split thresholds, statewide LST summaries,
#            statewide swap summary (used by Figure A2)
# Run from the repository root (open ETo-RS-ML.Rproj).
# =============================================================================

if (!file.exists("CITATION.cff")) stop("Run this script from the repository root.", call. = FALSE)
for (pkg in c("randomForest", "terra", "ggplot2")) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Install the ", pkg, " package.", call. = FALSE)
}
library(randomForest)
library(terra)
library(ggplot2)

OUT <- file.path("outputs", "5_environmental_associations", "5g_day_of_year_diagnostic")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
set.seed(20261129)
SAMPLE_STEP <- 4   # statewide counterfactual: every 4th row and column (about 1/16 of cells)

# .Renviron is only read when R starts in the repository folder; read it here if needed.
if (!nzchar(Sys.getenv("LIU_MODEL_DIR")) && file.exists(".Renviron")) readRenviron(".Renviron")
model_path <- file.path(Sys.getenv("LIU_MODEL_DIR"), "predicted_ET0.RData")
if (!file.exists(model_path)) stop("Liu model not found. Set LIU_MODEL_DIR in .Renviron.", call. = FALSE)
load(model_path)
if (!exists("train.forest")) stop("Saved model object train.forest was not found.", call. = FALSE)
rf <- train.forest
pred <- function(day, night, ydate, lat) {
  as.numeric(predict(rf, newdata = data.frame(temp.day = day, temp.night = night, yDate = ydate, lat = lat)))
}
doy15 <- function(year, month) as.integer(format(as.Date(sprintf("%04d-%02d-15", year, month)), "%j"))

# ---- 1. Swap test at stations ----------------------------------------------
st <- read.csv(file.path("outputs", "2_rsml_eto", "2e_rsml_station_predictions",
                         "liu_core107_station_month_predictions_2014_2024.csv"), check.names = FALSE)
st <- st[st$month %in% c(12, 1) & complete.cases(st[, c("temp_day", "temp_night", "lat", "yDate")]), ]
st$pred_own_ydate  <- pred(st$temp_day, st$temp_night, st$yDate, st$lat)
st$pred_ydate_dec15 <- pred(st$temp_day, st$temp_night, doy15(st$year, 12), st$lat)
st$pred_ydate_jan15 <- pred(st$temp_day, st$temp_night, 15L, st$lat)
st$check_vs_step06 <- st$pred_own_ydate - st$liu_eto_mm_day   # should be 0
write.csv(st, file.path(OUT, "station_swap_test_rows.csv"), row.names = FALSE)

swap <- do.call(rbind, lapply(c(12, 1), function(m) {
  x <- st[st$month == m, ]
  data.frame(month = month.abb[m], n_station_years = nrow(x),
             mean_lst_day_c = mean(x$temp_day), mean_lst_night_c = mean(x$temp_night),
             mean_pred_ydate_dec15 = mean(x$pred_ydate_dec15),
             mean_pred_ydate_jan15 = mean(x$pred_ydate_jan15),
             mean_jan15_minus_dec15 = mean(x$pred_ydate_jan15 - x$pred_ydate_dec15),
             share_jan15_higher = mean(x$pred_ydate_jan15 > x$pred_ydate_dec15),
             max_abs_check_vs_step06 = max(abs(x$check_vs_step06)))
}))
write.csv(swap, file.path(OUT, "station_swap_test_summary.csv"), row.names = FALSE)
print(swap)

# ---- 2. Day-of-year sweep with LST and latitude held fixed -----------------
prof <- aggregate(cbind(temp_day, temp_night, lat) ~ station_id, data = st, FUN = mean)
grid <- merge(prof, data.frame(yDate = 1:366), by = NULL)
grid$pred <- pred(grid$temp_day, grid$temp_night, grid$yDate, grid$lat)
write.csv(grid, file.path(OUT, "doy_sweep_by_station.csv"), row.names = FALSE)
sweep <- aggregate(pred ~ yDate, data = grid, FUN = function(v) c(mean = mean(v), p10 = unname(quantile(v, 0.1)), p90 = unname(quantile(v, 0.9))))
sweep <- data.frame(yDate = sweep$yDate, sweep$pred)
write.csv(sweep, file.path(OUT, "doy_sweep_mean.csv"), row.names = FALSE)
jump <- data.frame(
  comparison = c("yDate 349 (Dec 15) vs 15 (Jan 15)", "yDate 365 vs 1 (Dec 31 vs Jan 1)",
                 "largest one-day change, any yDate"),
  mean_change_mm_day = c(sweep$mean[sweep$yDate == 15] - sweep$mean[sweep$yDate == 349],
                         sweep$mean[sweep$yDate == 1] - sweep$mean[sweep$yDate == 365],
                         max(abs(diff(sweep$mean)))),
  at_yDate = c(NA, NA, which.max(abs(diff(sweep$mean))) + 0.5)
)
write.csv(jump, file.path(OUT, "doy_sweep_boundary_jumps.csv"), row.names = FALSE)
print(jump)

p_sweep <- ggplot(sweep, aes(yDate, mean)) +
  geom_ribbon(aes(ymin = p10, ymax = p90), fill = "#9FD5D1", alpha = 0.6) +
  geom_line(colour = "#00807A", linewidth = 0.9) +
  geom_vline(xintercept = c(15, 349), linetype = "dashed", colour = "grey40") +
  annotate("text", x = c(15, 349), y = max(sweep$p90), label = c("Jan 15", "Dec 15"),
           vjust = -0.3, size = 3.5, fontface = "bold") +
  labs(x = "Day of year given to the model (LST and latitude held at each station's Dec-Jan mean)",
       y = "Predicted RS-ML ETo (mm/day)") +
  theme_minimal(base_size = 12)
ggsave(file.path(OUT, "doy_sweep.png"), p_sweep, width = 8, height = 4.5, dpi = 200, bg = "white")

# ---- 3. Where the forest splits on yDate -----------------------------------
thr <- unlist(lapply(seq_len(rf$ntree), function(k) {
  tr <- getTree(rf, k, labelVar = TRUE)
  tr$`split point`[!is.na(tr$`split var`) & tr$`split var` == "yDate"]
}))
split_bins <- as.data.frame(table(cut(thr, breaks = c(0, 15, 31, 59, 90, 334, 349, 366), right = TRUE)))
names(split_bins) <- c("yDate_interval", "n_splits")
split_bins$share <- split_bins$n_splits / length(thr)
write.csv(split_bins, file.path(OUT, "ydate_split_thresholds_binned.csv"), row.names = FALSE)
write.csv(data.frame(n_ydate_splits = length(thr), min = min(thr), max = max(thr),
                     n_between_15_and_349 = sum(thr > 15 & thr < 349)),
          file.path(OUT, "ydate_split_thresholds_summary.csv"), row.names = FALSE)

# ---- 4. Statewide December vs January LST ----------------------------------
stack_file <- function(m) {
  dir <- Sys.getenv("LIU_STATEWIDE_PREDICTOR_DIR", unset = file.path("data", "external", "gee_statewide_predictors"))
  f <- file.path(dir, sprintf("liu_statewide_predictors_%s_2014_2024.tif", m))
  if (file.exists(f)) return(f)
  zip <- Sys.getenv("LIU_STATEWIDE_PREDICTOR_ZIP")
  if (!nzchar(zip) || !file.exists(zip)) stop("Statewide predictor stacks not found. Put them in data/external/gee_statewide_predictors/ or set LIU_STATEWIDE_PREDICTOR_ZIP.", call. = FALSE)
  inner <- sprintf("Liu_statewide_predictors/liu_statewide_predictors_%s_2014_2024.tif", m)
  utils::unzip(zip, files = inner, exdir = tempdir(), overwrite = TRUE)   # temporary copy only
  file.path(tempdir(), inner)
}
S <- list(Dec = rast(stack_file("Dec")), Jan = rast(stack_file("Jan")))
years <- 2014:2024
band <- function(kind, y, m) sprintf("temp_%s_%04d_%02d", kind, y, m)

lst_rows <- list(); mean_lst <- list()
for (m in c("Dec", "Jan")) {
  mi <- match(m, month.abb)
  for (kind in c("day", "night")) {
    b <- S[[m]][[band(kind, years, mi)]]
    valid <- terra::global(!is.na(b), "sum")[, 1]
    mu <- terra::global(b, "mean", na.rm = TRUE)[, 1]
    lst_rows[[length(lst_rows) + 1]] <- data.frame(month = m, lst = kind, year = years,
                                                   valid_pixels = valid, mean_lst_c = mu)
    mean_lst[[paste(m, kind)]] <- terra::app(b, mean, na.rm = TRUE)
  }
}
lst_by_year <- do.call(rbind, lst_rows)
write.csv(lst_by_year, file.path(OUT, "statewide_lst_dec_jan_by_year.csv"), row.names = FALSE)
d_day <- mean_lst[["Jan day"]] - mean_lst[["Dec day"]]
d_night <- mean_lst[["Jan night"]] - mean_lst[["Dec night"]]
lst_diff <- c(d_day, d_night)
names(lst_diff) <- c("lst_day_jan_minus_dec_c", "lst_night_jan_minus_dec_c")
terra::writeRaster(lst_diff, file.path(OUT, "statewide_lst_jan_minus_dec_day_night_c.tif"), overwrite = TRUE)
qs <- function(r) { v <- terra::values(r, na.rm = TRUE); c(mean = mean(v), p10 = unname(quantile(v, .1)), median = median(v), p90 = unname(quantile(v, .9))) }
write.csv(rbind(day = qs(d_day), night = qs(d_night)),
          file.path(OUT, "statewide_lst_jan_minus_dec_summary.csv"))

rs_dec <- rast(file.path("outputs", "2_rsml_eto", "2f_rsml_surfaces", "liu_rs_ml_eto_climatology_Dec_2014_2024.tif"))
rs_jan <- rast(file.path("outputs", "2_rsml_eto", "2f_rsml_surfaces", "liu_rs_ml_eto_climatology_Jan_2014_2024.tif"))
png(file.path(OUT, "statewide_jan_minus_dec_maps.png"), width = 2400, height = 900, res = 200)
par(mfrow = c(1, 3))
plot(d_day, main = "LST day, Jan - Dec (C)", col = hcl.colors(50, "Blue-Red 3"), range = c(-3, 3))
plot(d_night, main = "LST night, Jan - Dec (C)", col = hcl.colors(50, "Blue-Red 3"), range = c(-3, 3))
plot(rs_jan - rs_dec, main = "RS-ML ETo, Jan - Dec (mm/day)", col = hcl.colors(50, "Blue-Red 3"), range = c(-1.5, 1.5))
dev.off()

# ---- 5. Statewide counterfactual on sampled pixels -------------------------
tmpl <- S$Jan[[1]]
rc <- expand.grid(row = seq(1, nrow(tmpl), SAMPLE_STEP), col = seq(1, ncol(tmpl), SAMPLE_STEP))
cells <- terra::cellFromRowCol(tmpl, rc$row, rc$col)
lat_v <- terra::extract(S$Jan[["lat"]], cells)[, 1]
cf <- list()
for (m in c("Dec", "Jan")) {
  mi <- match(m, month.abb)
  acc <- list(own = NULL, swapped = NULL)
  for (y in years) {
    dv <- terra::extract(S[[m]][[band("day", y, mi)]], cells)[, 1]
    nv <- terra::extract(S[[m]][[band("night", y, mi)]], cells)[, 1]
    ok <- complete.cases(dv, nv, lat_v)
    own <- swapped <- rep(NA_real_, length(cells))
    own[ok] <- pred(dv[ok], nv[ok], doy15(y, mi), lat_v[ok])
    swapped[ok] <- pred(dv[ok], nv[ok], if (m == "Jan") doy15(y - 1, 12) else 15L, lat_v[ok])
    acc$own <- cbind(acc$own, own); acc$swapped <- cbind(acc$swapped, swapped)
  }
  cf[[m]] <- data.frame(cell = cells, own = rowMeans(acc$own, na.rm = TRUE), swapped = rowMeans(acc$swapped, na.rm = TRUE))
}
both <- merge(cf$Dec, cf$Jan, by = "cell", suffixes = c("_dec", "_jan"))
both <- both[complete.cases(both), ]
cf_summary <- data.frame(
  quantity = c("December, own yDate (Dec 15)", "December, given Jan 15 yDate",
               "January, own yDate (Jan 15)", "January, given Dec 15 yDate",
               "Jan minus Dec, own yDates (as analyzed)", "Jan minus Dec, both given Dec 15 yDate",
               "Jan minus Dec, both given Jan 15 yDate"),
  mean_mm_day = c(mean(both$own_dec), mean(both$swapped_dec), mean(both$own_jan), mean(both$swapped_jan),
                  mean(both$own_jan - both$own_dec), mean(both$swapped_jan - both$own_dec),
                  mean(both$own_jan - both$swapped_dec)),
  n_sampled_cells = nrow(both)
)
write.csv(cf_summary, file.path(OUT, "statewide_counterfactual_sampled_summary.csv"), row.names = FALSE)
print(cf_summary)
message("Diagnostic outputs written to ", OUT)
