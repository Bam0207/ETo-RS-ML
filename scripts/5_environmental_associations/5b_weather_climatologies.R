# =============================================================================
# 5b  Station weather climatologies
# Paper: Methods 2.6.2 (Environmental and climatological predictors); Table 2
# Downloads CIMIS daily weather for the 107 stations, 2014-2024, through the
# CIMIS Web API (needs your own free API key and the cimir package) and builds
# station x calendar-month climatologies (107 x 12 = 1,284 rows) with the same
# coverage rule as the ETo benchmark (>= 80% valid days, >= 8 valid years):
#   clearness_index     measured / clear-sky solar radiation (low = cloud or fog)
#   pct_low_sun_days    % of days with clearness index < 0.6 (low-sun days)
#   rh_min_pct          daily minimum relative humidity
#   dewpt_depression_c  daily minimum air temperature minus dew point
#   temp_range_c        daily maximum minus minimum air temperature
#   wind_ms             daily mean wind speed
# CIMIS quality-control flags are retained; only missing or non-numeric values
# are excluded (apply_severe_flag_filter = FALSE reproduces the paper).
# Downloads are cached per station, so an interrupted run resumes where it
# stopped. A full download takes roughly 30-90 minutes. Never commit your key.
# Inputs:  CIMIS Web API (key pasted below; cache in data/external/cimis_weather_api_cache/)
#          outputs/1_station_based_eto/1c_station_locations/cimis_statewide_core107_station_locations.csv
#          outputs/3_station_point_agreement/3b_station_point_metrics/station_month_residuals.csv
# Outputs: outputs/5_environmental_associations/5b_weather_climatologies/
#            cimis_core107_weather_climatology_2014_2024.csv, station_month_residuals_with_weather.csv
# Run from the repository root (open ETo-RS-ML.Rproj).
# =============================================================================

suppressPackageStartupMessages({
  library(cimir); library(dplyr); library(tidyr)
})

# ---- 1. Settings --------------------------------------------------------
cimis_key <- "PASTE-YOUR-CIMIS-API-KEY-HERE"

if (!file.exists("CITATION.cff")) stop("Run this script from the repository root.", call. = FALSE)
stations_csv  <- file.path("outputs", "1_station_based_eto", "1c_station_locations", "cimis_statewide_core107_station_locations.csv")
residuals_csv <- file.path("outputs", "3_station_point_agreement", "3b_station_point_metrics", "station_month_residuals.csv")
out_dir   <- file.path("outputs", "5_environmental_associations", "5b_weather_climatologies")
cache_dir <- file.path("data", "external", "cimis_weather_api_cache")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)

start_date <- "2014-01-01"
end_date   <- "2024-12-31"
items <- c("day-sol-rad-avg", "day-air-tmp-max", "day-air-tmp-min", "day-air-tmp-avg",
           "day-rel-hum-min", "day-rel-hum-avg", "day-dew-pnt", "day-wind-spd-avg")

# Same completeness rule as the ETo benchmark (1b):
min_day_share <- 0.80   # a month counts if >= 80% of its days are valid
min_years     <- 8      # a climatology needs >= 8 valid years
low_sun_cut   <- 0.60   # clearness index below this = "low-sun" (fog/cloud) day
severe_qc     <- c("I", "M", "R", "S")   # CIMIS severe flags
# The analysis RETAINED all QC-flagged values. Keep FALSE to reproduce the paper;
# TRUE drops severe-flagged values, which is a different analysis that would
# require rerunning 5b-5f and Figure 7.
apply_severe_flag_filter <- FALSE

if (cimis_key == "PASTE-YOUR-CIMIS-API-KEY-HERE") stop("Paste your CIMIS API key in section 1.")
set_key(cimis_key)

stations <- read.csv(stations_csv) |>
  select(station_id, station_name, elevation_ft, latitude, longitude)
message("Stations: ", nrow(stations))

# ---- 2. Download, one station at a time, cached to disk -----------------
get_station <- function(id) {
  cache_file <- file.path(cache_dir, sprintf("station_%03d.rds", id))
  if (file.exists(cache_file)) return(readRDS(cache_file))

  q <- cimis_split_query(id, start_date, end_date, items)
  pieces <- vector("list", nrow(q))
  for (i in seq_len(nrow(q))) {
    q_items <- q$items[[i]]
    if (length(q_items) == 1) q_items <- strsplit(q_items, ",")[[1]]
    for (attempt in 1:3) {
      res <- tryCatch(
        cimis_data(targets = id, start.date = q$start.date[[i]], end.date = q$end.date[[i]],
                   items = q_items, measure.unit = "M"),
        error = function(e) e)
      if (!inherits(res, "error")) break
      message("  retry ", attempt, " for station ", id, ": ", conditionMessage(res))
      Sys.sleep(5 * attempt)
    }
    if (inherits(res, "error")) stop("Station ", id, " failed after 3 tries. Run the script again to resume.")
    pieces[[i]] <- res
    Sys.sleep(0.3)   # be polite to the API
  }
  out <- bind_rows(pieces)
  saveRDS(out, cache_file)
  out
}

raw <- bind_rows(lapply(seq_len(nrow(stations)), function(k) {
  id <- stations$station_id[k]
  message(sprintf("[%d/%d] station %d %s", k, nrow(stations), id, stations$station_name[k]))
  get_station(id)
}))

# ---- 3. Tidy to one row per station-day ---------------------------------
need <- c("Station", "Date", "Item", "Value", "Qc")
if (!all(need %in% names(raw))) {
  stop("Unexpected column names from cimir: ", paste(names(raw), collapse = ", "),
       "\nSend this message to Claude so the script can be adjusted.")
}

item_key <- c(daysolradavg = "solrad_wm2", dayairtmpmax = "tmax_c", dayairtmpmin = "tmin_c",
              dayairtmpavg = "tavg_c", dayrelhummin = "rh_min_pct", dayrelhumavg = "rh_avg_pct",
              daydewpnt = "dewpt_c", daywindspdavg = "wind_ms")

daily <- raw |>
  mutate(station_id = as.integer(Station),
         date  = as.Date(Date),
         key   = gsub("[^a-z]", "", tolower(Item)),
         value = suppressWarnings(as.numeric(Value)),
         qc    = trimws(as.character(Qc)),
         value = if (apply_severe_flag_filter) ifelse(qc %in% severe_qc, NA, value) else value) |>
  filter(key %in% names(item_key)) |>
  mutate(var = item_key[key]) |>
  select(station_id, date, var, value) |>
  distinct(station_id, date, var, .keep_all = TRUE) |>
  pivot_wider(names_from = var, values_from = value)

# ---- 4. Derived daily markers -------------------------------------------
# Clear-sky solar radiation, FAO-56 eqs. 21-24 and 37
daily <- daily |>
  left_join(stations |> select(station_id, latitude, elevation_ft), by = "station_id") |>
  mutate(
    doy   = as.integer(format(date, "%j")),
    phi   = latitude * pi / 180,
    dr    = 1 + 0.033 * cos(2 * pi * doy / 365),
    delta = 0.409 * sin(2 * pi * doy / 365 - 1.39),
    ws    = acos(pmin(pmax(-tan(phi) * tan(delta), -1), 1)),
    ra    = (24 * 60 / pi) * 0.0820 * dr *
            (ws * sin(phi) * sin(delta) + cos(phi) * cos(delta) * sin(ws)),   # MJ/m2/day
    rso   = (0.75 + 2e-5 * elevation_ft * 0.3048) * ra,
    rs    = solrad_wm2 * 0.0864,                                              # W/m2 -> MJ/m2/day
    clearness_index    = ifelse(rs / rso > 1.2, NA, rs / rso),                # drop impossible values
    low_sun_day        = as.numeric(clearness_index < low_sun_cut),
    dewpt_depression_c = tmin_c - dewpt_c,
    temp_range_c       = tmax_c - tmin_c,
    year  = as.integer(format(date, "%Y")),
    month = as.integer(format(date, "%m"))
  )

vars <- c("clearness_index", "low_sun_day", "rh_min_pct", "dewpt_depression_c",
          "temp_range_c", "wind_ms", "solrad_wm2", "tavg_c")

# ---- 5. Monthly means (per year), then calendar-month climatology --------
monthly <- daily |>
  select(station_id, year, month, all_of(vars)) |>
  pivot_longer(all_of(vars), names_to = "var", values_to = "value") |>
  group_by(station_id, year, month, var) |>
  summarise(n_valid = sum(!is.na(value)),
            n_days  = n(),
            value   = mean(value, na.rm = TRUE), .groups = "drop") |>
  mutate(next_first    = as.Date(sprintf("%d-%02d-01", ifelse(month == 12, year + 1, year),
                                             ifelse(month == 12, 1, month + 1))),
         days_in_month = as.integer(format(next_first - 1, "%d")),
         value = ifelse(n_valid >= min_day_share * days_in_month, value, NA))

clim <- monthly |>
  group_by(station_id, month, var) |>
  summarise(years_valid = sum(!is.na(value)),
            value = ifelse(years_valid >= min_years, mean(value, na.rm = TRUE), NA),
            .groups = "drop")

clim_wide <- clim |>
  select(station_id, month, var, value) |>
  pivot_wider(names_from = var, values_from = value) |>
  mutate(pct_low_sun_days = 100 * low_sun_day) |>
  select(-low_sun_day) |>
  left_join(clim |> group_by(station_id, month) |>
              summarise(min_years_valid = min(years_valid), .groups = "drop"),
            by = c("station_id", "month")) |>
  arrange(station_id, month)

write.csv(clim_wide, file.path(out_dir, "cimis_core107_weather_climatology_2014_2024.csv"), row.names = FALSE)

# ---- 6. Join to RQ1 station-month residuals -----------------------------
resid <- read.csv(residuals_csv)
joined <- resid |>
  left_join(clim_wide, by = c("station_id", "month")) |>
  left_join(stations |> select(station_id, elevation_ft), by = "station_id")
write.csv(joined, file.path(out_dir, "station_month_residuals_with_weather.csv"), row.names = FALSE)

# ---- 7. Quick checks ----------------------------------------------------
message("\nStation-months: ", nrow(joined),
        " | missing clearness index: ", sum(is.na(joined$clearness_index)))
print(summary(clim_wide[, c("clearness_index", "pct_low_sun_days", "rh_min_pct",
                            "dewpt_depression_c", "temp_range_c", "wind_ms")]))
message("Done. Files saved in: ", out_dir)
