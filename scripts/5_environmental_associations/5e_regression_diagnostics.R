# =============================================================================
# 5e  Regression diagnostics
# Paper: Appendix Table A1
# Assumption checks for the seasonal models fitted in 5d. Refits the same
# formula on the saved model data and stops unless R-squared matches
# model_summary.csv, so the models themselves are unchanged.
# Diagnostics (per season, n = 99 stations):
#   - Spatial autocorrelation of residuals: Moran's I, k-nearest-neighbour
#     weights (k = 8 main; k = 4 and 12 as sensitivity), great-circle distance,
#     row-standardised, 9,999-permutation one-sided test (positive clustering).
#   - Heteroscedasticity: Breusch-Pagan, Koenker studentised version.
#   - Functional form: Ramsey RESET (fitted^2 and fitted^3), plus a test of a
#     squared term for each predictor in turn.
#   - Residual normality: Shapiro-Wilk.
#   - Collinearity: variance inflation factors.
#   - Influence: Cook's distance (flag > 4/n).
# Base R only (stats, graphics, grDevices, utils).
# Inputs:  outputs/5_environmental_associations/5d_seasonal_regression/ (final_model_data.csv, model_summary.csv)
#          outputs/5_environmental_associations/5c_distance_to_coast/ (station coordinates)
# Outputs: outputs/5_environmental_associations/5e_regression_diagnostics/
#            regression_diagnostics_tests.csv, regression_diagnostics_vif.csv,
#            regression_diagnostics_influential_stations.csv, regression_diagnostic_plots.pdf
# Run from the repository root (open ETo-RS-ML.Rproj).
# =============================================================================

if (!file.exists("CITATION.cff")) stop("Run this script from the repository root.", call. = FALSE)
tab_dir  <- file.path("outputs", "5_environmental_associations", "5d_seasonal_regression")
stat_dir <- file.path("outputs", "5_environmental_associations", "5d_seasonal_regression")
loc_dir  <- file.path("outputs", "5_environmental_associations", "5c_distance_to_coast")
out_dir  <- file.path("outputs", "5_environmental_associations", "5e_regression_diagnostics")
fig_dir  <- out_dir
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

set.seed(20261015)
n_perm <- 9999

model_data <- read.csv(file.path(tab_dir, "final_model_data.csv"), check.names = FALSE)
locations  <- read.csv(file.path(loc_dir, "station_locations_with_distance_to_coast.csv"), check.names = FALSE)
published  <- read.csv(file.path(stat_dir, "model_summary.csv"), check.names = FALSE)

predictors <- c("pct_low_sun_days", "rh_min_pct", "wind_ms", "temp_range_c", "distance_to_coast_km")
response   <- "percent_difference"

model_data <- merge(model_data, locations[, c("station_id", "latitude", "longitude")],
                    by = "station_id", all.x = TRUE, sort = FALSE)
if (anyNA(model_data$latitude) || anyNA(model_data$longitude)) {
  stop("Some stations in final_model_data.csv have no coordinates.", call. = FALSE)
}

# ---- Helpers -----------------------------------------------------------------
haversine_km <- function(lat, lon) {
  la <- lat * pi / 180; lo <- lon * pi / 180
  dlat <- outer(la, la, "-"); dlon <- outer(lo, lo, "-")
  a <- sin(dlat / 2)^2 + outer(cos(la), cos(la)) * sin(dlon / 2)^2
  2 * 6371.0088 * asin(pmin(sqrt(a), 1))  # sqrt(a) first so the matrix shape is kept
}

knn_weights <- function(d, k) {
  n <- nrow(d); w <- matrix(0, n, n)
  for (i in seq_len(n)) {
    nb <- order(d[i, ]); nb <- nb[nb != i][seq_len(k)]
    w[i, nb] <- 1 / k
  }
  w
}

morans_i <- function(x, w) {
  z <- x - mean(x)
  (length(x) / sum(w)) * sum(z * (w %*% z)) / sum(z^2)
}

moran_perm <- function(x, w, nperm) {
  observed <- morans_i(x, w)
  simulated <- replicate(nperm, morans_i(sample(x), w))
  c(statistic = observed, p_value = (sum(simulated >= observed) + 1) / (nperm + 1))
}

bp_koenker <- function(fit) {
  e2 <- residuals(fit)^2
  X <- model.matrix(fit)
  aux <- lm.fit(X, e2)
  r2 <- 1 - sum(aux$residuals^2) / sum((e2 - mean(e2))^2)
  stat <- length(e2) * r2
  df <- ncol(X) - 1
  c(statistic = stat, df = df, p_value = pchisq(stat, df, lower.tail = FALSE))
}

f_compare <- function(fit_small, fit_big) {
  a <- anova(fit_small, fit_big)
  c(statistic = a$F[2], df = a$Df[2], df2 = a$Res.Df[2], p_value = a[["Pr(>F)"]][2])
}

tests <- list(); vifs <- list(); influential <- list(); fits <- list()
add_test <- function(season, test, detail, v, note = "") {
  tests[[length(tests) + 1]] <<- data.frame(
    season = season, test = test, detail = detail,
    statistic = unname(v["statistic"]),
    df = if ("df" %in% names(v)) unname(v["df"]) else NA_real_,
    df2 = if ("df2" %in% names(v)) unname(v["df2"]) else NA_real_,
    p_value = unname(v["p_value"]), note = note
  )
}

# ---- Diagnostics per season --------------------------------------------------
for (season in unique(model_data$season)) {
  d <- model_data[model_data$season == season, ]
  n <- nrow(d)
  fit <- lm(reformulate(predictors, response = response), data = d)
  fits[[season]] <- list(fit = fit, data = d)

  # Guard: must be the published model
  r2_pub <- published$r_squared[published$season == season]
  if (length(r2_pub) != 1 || abs(summary(fit)$r.squared - r2_pub) > 1e-8) {
    stop("Refitted R-squared for ", season, " does not match model_summary.csv.", call. = FALSE)
  }
  add_test(season, "Model check", "R-squared (matches model_summary.csv)",
           c(statistic = summary(fit)$r.squared, p_value = NA), note = paste("n =", n))

  e <- residuals(fit)
  dist <- haversine_km(d$latitude, d$longitude)
  for (k in c(8, 4, 12)) {
    add_test(season, "Moran's I (residuals)", paste0("k-nearest neighbours, k = ", k),
             moran_perm(e, knn_weights(dist, k), n_perm),
             note = paste0(if (k == 8) "main; " else "sensitivity; ",
                           n_perm, " permutations; expected I = ", round(-1 / (n - 1), 4)))
  }

  add_test(season, "Breusch-Pagan (Koenker)", "residual variance vs predictors", bp_koenker(fit))

  d$fitted_value <- fitted(fit)
  fit_reset <- lm(reformulate(c(predictors, "I(fitted_value^2)", "I(fitted_value^3)"), response = response), data = d)
  add_test(season, "RESET", "fitted^2 + fitted^3", f_compare(fit, fit_reset))

  for (p in predictors) {
    fit_sq <- lm(reformulate(c(predictors, sprintf("I(%s^2)", p)), response = response), data = d)
    add_test(season, "Squared-term test", p, f_compare(fit, fit_sq))
  }

  sw <- shapiro.test(e)
  add_test(season, "Shapiro-Wilk", "residual normality", c(statistic = unname(sw$statistic), p_value = sw$p.value))

  vifs[[season]] <- data.frame(
    season = season, predictor = predictors,
    vif = sapply(predictors, function(p) {
      1 / (1 - summary(lm(reformulate(setdiff(predictors, p), response = p), data = d))$r.squared)
    })
  )

  cd <- cooks.distance(fit)
  flag <- which(cd > 4 / n)
  if (length(flag)) {
    influential[[season]] <- data.frame(
      season = season, station_id = d$station_id[flag], station_name = d$station_name[flag],
      cooks_distance = unname(cd[flag]), threshold = 4 / n,
      residual = unname(e[flag])
    )
  }
}

tests_out <- do.call(rbind, tests)
vif_out <- do.call(rbind, vifs)
infl_out <- if (length(influential)) do.call(rbind, influential) else
  data.frame(season = character(), station_id = character(), station_name = character(),
             cooks_distance = numeric(), threshold = numeric(), residual = numeric())

write.csv(tests_out, file.path(out_dir, "regression_diagnostics_tests.csv"), row.names = FALSE)
write.csv(vif_out, file.path(out_dir, "regression_diagnostics_vif.csv"), row.names = FALSE)
write.csv(infl_out[order(infl_out$season, -infl_out$cooks_distance), ],
          file.path(out_dir, "regression_diagnostics_influential_stations.csv"), row.names = FALSE)

# ---- Diagnostic figure -------------------------------------------------------
pdf(file.path(fig_dir, "regression_diagnostic_plots.pdf"), width = 12, height = 6.5)
par(mfrow = c(2, 4), mar = c(4.2, 4.2, 3, 1))
for (season in names(fits)) {
  fit <- fits[[season]]$fit; d <- fits[[season]]$data
  e <- residuals(fit); fv <- fitted(fit); rs <- rstandard(fit)
  short <- sub(" \\(.*", "", season)

  plot(fv, e, xlab = "Fitted (%)", ylab = "Residual (%)", main = paste(short, ": residuals vs fitted"), pch = 16, col = "grey30")
  abline(h = 0, lty = 2); lines(lowess(fv, e), col = "firebrick", lwd = 2)

  qqnorm(rs, main = paste(short, ": normal Q-Q"), pch = 16, col = "grey30"); qqline(rs, lty = 2)

  plot(fv, sqrt(abs(rs)), xlab = "Fitted (%)", ylab = "sqrt(|standardised residual|)",
       main = paste(short, ": scale-location"), pch = 16, col = "grey30")
  lines(lowess(fv, sqrt(abs(rs))), col = "firebrick", lwd = 2)

  plot(d$longitude, d$latitude, asp = 1 / cos(mean(d$latitude) * pi / 180),
       xlab = "Longitude", ylab = "Latitude", main = paste(short, ": residual map"),
       pch = 21, bg = ifelse(e > 0, "#C0392B", "#2471A3"), col = "white",
       cex = 0.6 + 2.2 * abs(e) / max(abs(e)))
  legend("topright", c("RS-ML higher than predicted", "RS-ML lower than predicted"),
         pt.bg = c("#C0392B", "#2471A3"), pch = 21, col = "white", bty = "n", cex = 0.8)
}
dev.off()

cat("\nRegression diagnostics written to:\n ", out_dir, "\n\n")
print(tests_out[, c("season", "test", "detail", "statistic", "p_value")], row.names = FALSE, digits = 4)
cat("\nVariance inflation factors:\n")
print(vif_out, row.names = FALSE, digits = 3)
