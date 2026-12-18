# =============================================================================
# 5f  Cool-season regression with and without January
# Paper: Methods 2.6.3 (sensitivity check); Appendix Table A2
# January RS-ML ETo is raised by the model's day-of-year input (see 5g), which
# may inflate cool-season differences and shape their associations. This refits
# the cool-season model without January (OLS of each station's seasonal mean
# signed percentage difference on the five predictors; LMG as in 5d):
#   original     Oct-Mar (6 months), the cool-season model from 5d
#   no_jan       Oct, Nov, Dec, Feb, Mar: January removed from response and predictors
#   no_jan_resp  January removed from the response only; predictors keep 6 months
#   warm         Apr-Sep, reproduced for reference
# The script stops unless the reproduced original and warm models match the R2
# and LMG shares saved by 5d.
# Inputs:  outputs/5_environmental_associations/5d_seasonal_regression/
#            station_month_residuals_with_weather_matched_years.csv, model_summary.csv, lmg_relative_importance.csv
# Outputs: outputs/5_environmental_associations/5f_cool_season_without_january/
#            model_comparison.csv, coefficients_and_lmg.csv, station_values_original_vs_no_january.csv
# Run from the repository root (open ETo-RS-ML.Rproj).
# =============================================================================

if (!file.exists("CITATION.cff")) stop("Run this script from the repository root.", call. = FALSE)
if (!requireNamespace("relaimpo", quietly = TRUE)) stop("Install the relaimpo package.", call. = FALSE)

IN  <- file.path("outputs", "5_environmental_associations", "5d_seasonal_regression")
OUT <- file.path("outputs", "5_environmental_associations", "5f_cool_season_without_january")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

PRED <- c("pct_low_sun_days", "rh_min_pct", "wind_ms", "temp_range_c", "distance_to_coast_km")
MONTHLY <- c("pct_low_sun_days", "rh_min_pct", "wind_ms", "temp_range_c")
LABEL <- c(pct_low_sun_days = "Low-sun days", rh_min_pct = "Minimum RH", wind_ms = "Wind speed",
           temp_range_c = "Temperature range", distance_to_coast_km = "Distance to coast")

sm <- read.csv(file.path(IN, "station_month_residuals_with_weather_matched_years.csv"), check.names = FALSE)
sm$station_id <- as.character(sm$station_id)

# One row per station: mean response over resp_months, mean monthly predictors over
# pred_months (na.rm, as in 5d), distance to coast fixed. Stations need every listed
# month and complete values, as 5d requires.
season_table <- function(resp_months, pred_months) {
  need <- union(resp_months, pred_months)
  rows <- lapply(split(sm, sm$station_id), function(s) {
    if (!all(need %in% s$month)) return(NULL)
    r <- s[s$month %in% resp_months, ]
    p <- s[s$month %in% pred_months, ]
    out <- data.frame(station_id = s$station_id[1],
                      percent_difference = mean(r$percent_difference, na.rm = TRUE))
    for (v in MONTHLY) out[[v]] <- mean(p[[v]], na.rm = TRUE)
    out$distance_to_coast_km <- s$distance_to_coast_km[1]
    out
  })
  d <- do.call(rbind, rows)
  d <- d[stats::complete.cases(d[, c("percent_difference", PRED)]), ]
  d[order(as.integer(d$station_id)), ]
}

COOL <- c(10, 11, 12, 1, 2, 3); NOJAN <- c(10, 11, 12, 2, 3); WARM <- 4:9
data_list <- list(original = season_table(COOL, COOL), no_jan = season_table(NOJAN, NOJAN),
                  no_jan_resp = season_table(NOJAN, COOL), warm = season_table(WARM, WARM))
form <- stats::reformulate(PRED, response = "percent_difference")
fits <- lapply(data_list, function(d) stats::lm(form, data = d))
lmgs <- lapply(fits, function(f) 100 * relaimpo::calc.relimp(f, type = "lmg", rela = TRUE)$lmg[PRED])

# ---- Guard: reproduce the 5d models ----
pub <- read.csv(file.path(IN, "model_summary.csv"), check.names = FALSE)
pub_lmg <- read.csv(file.path(IN, "lmg_relative_importance.csv"), check.names = FALSE)
for (k in c("original", "warm")) {
  season <- if (k == "original") "Cool season (Oct-Mar)" else "Warm season (Apr-Sep)"
  r2_pub <- pub$r_squared[pub$season == season]
  if (abs(summary(fits[[k]])$r.squared - r2_pub) > 1e-8) stop(k, ": R-squared does not match the published model.", call. = FALSE)
  l_pub <- pub_lmg$relative_importance_percent[pub_lmg$season == season][match(PRED, pub_lmg$predictor[pub_lmg$season == season])]
  if (max(abs(lmgs[[k]] - l_pub)) > 1e-6) stop(k, ": LMG shares do not match the published values.", call. = FALSE)
}

# ---- Outputs ----
comparison <- do.call(rbind, lapply(names(fits), function(k) {
  f <- fits[[k]]; d <- data_list[[k]]; s <- summary(f)
  ct <- stats::cor.test(d$rh_min_pct, d$percent_difference)
  data.frame(model = k, n_stations = stats::nobs(f), r_squared = s$r.squared,
             adjusted_r_squared = s$adj.r.squared, mean_percent_difference = mean(d$percent_difference),
             sd_percent_difference = stats::sd(d$percent_difference),
             pearson_r_rh_min = unname(ct$estimate), pearson_p_rh_min = ct$p.value)
}))
write.csv(comparison, file.path(OUT, "model_comparison.csv"), row.names = FALSE)

coefs <- do.call(rbind, lapply(names(fits), function(k) {
  f <- fits[[k]]; d <- data_list[[k]]
  ct <- summary(f)$coefficients
  std_beta <- stats::coef(f)[PRED] * vapply(d[PRED], stats::sd, numeric(1)) / stats::sd(d$percent_difference)
  data.frame(model = k, term = rownames(ct), label = c("Intercept", unname(LABEL[PRED])),
             estimate = ct[, 1], std_error = ct[, 2], t_value = ct[, 3], p_value = ct[, 4],
             standardized_beta = c(NA, std_beta), lmg_percent_of_r2 = c(NA, lmgs[[k]]),
             lmg_rank = c(NA, rank(-lmgs[[k]])), row.names = NULL)
}))
write.csv(coefs, file.path(OUT, "coefficients_and_lmg.csv"), row.names = FALSE)

o <- data_list$original; n <- data_list$no_jan
both <- merge(o[, c("station_id", "percent_difference", "rh_min_pct")],
              n[, c("station_id", "percent_difference", "rh_min_pct")], by = "station_id",
              suffixes = c("_original", "_no_jan"))
names(both) <- c("station_id", "cool_percent_difference_original", "rh_min_pct_original",
                 "cool_percent_difference_no_jan", "rh_min_pct_no_jan")
both <- both[order(as.integer(both$station_id)), c(1, 2, 4, 3, 5)]
write.csv(both, file.path(OUT, "station_values_original_vs_no_january.csv"), row.names = FALSE)

writeLines(c("Cool-season regression with and without January (5f).",
             "Reproduces the 5d cool- and warm-season models (R-squared to 1e-8, LMG to 1e-6)",
             "before fitting the January-excluded variants.",
             "no_jan: January removed from response and predictors (5 months).",
             "no_jan_resp: January removed from the response only."),
           file.path(OUT, "README.txt"))

options(digits = 4)
print(comparison[, c("model", "n_stations", "r_squared", "adjusted_r_squared", "pearson_r_rh_min")], row.names = FALSE)
print(coefs[coefs$model != "warm" & coefs$term != "(Intercept)",
            c("model", "label", "estimate", "p_value", "lmg_percent_of_r2", "lmg_rank")], row.names = FALSE)
message("Reproduced the published models; outputs written to ", OUT)
