# =============================================================================
# 1b  Screen stations and build monthly ETo climatologies
# Paper: Methods 2.2 (Station-based ETo data and monthly climatologies)
# Station rule: a station-year-month qualifies when at least 80% of its daily ETo
# values are present; a station is kept when every calendar month has at least
# 8 qualifying years (107 stations). Each station's monthly climatology is the
# mean of its valid daily values across qualifying years (1,284 station-months).
# Quality-flagged numeric CIMIS values are retained and counted.
# Inputs:  outputs/1_station_based_eto/1a_cimis_daily_eto/
# Outputs: outputs/1_station_based_eto/1b_station_climatologies/
#            107-station list and monthly ETo climatologies (the station-based benchmark)
# Run from the repository root (open ETo-RS-ML.Rproj).
# =============================================================================

options(stringsAsFactors = FALSE)

if (!file.exists("CITATION.cff")) stop("Run this script from the repository root.", call. = FALSE)
input_dir <- file.path("outputs", "1_station_based_eto", "1a_cimis_daily_eto")
derived_dir <- file.path("outputs", "1_station_based_eto", "1b_station_climatologies")
dir.create(derived_dir, recursive = TRUE, showWarnings = FALSE)
coverage_path <- file.path(input_dir, "cimis_statewide_station_month_year_coverage.csv")
daily_path <- file.path(input_dir, "cimis_statewide_daily_pm_eto_2014_2024.csv")
station_path <- file.path(input_dir, "cimis_statewide_station_coverage_audit.csv")

if (!all(file.exists(c(coverage_path, daily_path, station_path)))) {
  stop("Missing statewide imports. Run 1a_import_cimis_daily_eto.R first.")
}

month_coverage <- read.csv(coverage_path, check.names = FALSE)
daily <- read.csv(daily_path, check.names = FALSE)
station_audit <- read.csv(station_path, check.names = FALSE)

month_coverage$station_id <- as.character(month_coverage$station_id)
daily$station_id <- as.character(daily$station_id)
station_audit$station_id <- as.character(station_audit$station_id)

# Find stations with at least 8 >=80%-complete years in all twelve months.
by_station <- split(month_coverage, month_coverage$station_id)
core_ids <- names(Filter(function(x) {
  sum(tapply(x$month_year_80_percent_complete, x$month, sum) >= 8) == 12
}, by_station))
core_ids <- sort(core_ids)

if (length(core_ids) != 107) {
  stop("Expected 107 qualifying stations but found ", length(core_ids), ". Inspect the coverage inputs.")
}

core_station_list <- station_audit[station_audit$station_id %in% core_ids, ]
core_station_list <- core_station_list[order(as.integer(core_station_list$station_id)), ]
core_station_list$benchmark_rule <- ">=80% daily PM ETo coverage in >=8 years for every calendar month"
write.csv(
  core_station_list,
  file.path(derived_dir, "cimis_statewide_core107_station_list.csv"),
  row.names = FALSE
)

# Keep daily observations only from station-year-months that are >=80% complete.
eligible_month_years <- month_coverage[
  month_coverage$station_id %in% core_ids &
    month_coverage$month_year_80_percent_complete,
  c("station_id", "year", "month")
]

daily_core <- merge(
  daily,
  eligible_month_years,
  by = c("station_id", "year", "month"),
  all = FALSE
)

monthly_benchmark <- do.call(rbind, lapply(
  split(daily_core, list(daily_core$station_id, daily_core$month), drop = TRUE),
  function(x) {
    data.frame(
      station_id = x$station_id[1],
      station_name = x$station_name[1],
      cimis_region = x$cimis_region[1],
      month = x$month[1],
      month_name = month.abb[x$month[1]],
      pm_eto_mm_day = mean(x$pm_eto_mm_day),
      valid_daily_observations = nrow(x),
      years_in_climatology = length(unique(x$year)),
      quality_flagged_observations = sum(!is.na(x$pm_eto_qc)),
      benchmark_rule = ">=80% daily PM ETo coverage in >=8 years for every calendar month",
      stringsAsFactors = FALSE
    )
  }
))
monthly_benchmark <- monthly_benchmark[order(
  as.integer(monthly_benchmark$station_id),
  monthly_benchmark$month
), ]

if (nrow(monthly_benchmark) != 107 * 12) {
  stop("Expected 1,284 station-month benchmark rows but found ", nrow(monthly_benchmark), ".")
}

write.csv(
  monthly_benchmark,
  file.path(derived_dir, "cimis_statewide_core107_monthly_pm_eto_benchmark_2014_2024.csv"),
  row.names = FALSE
)

cat("Created benchmark for", length(core_ids), "stations and", nrow(monthly_benchmark), "station-month values.\n")
