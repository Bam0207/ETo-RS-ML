# =============================================================================
# 1a  Import CIMIS daily ETo reports
# Paper: Methods 2.2 (Station-based ETo data and monthly climatologies)
# Reads every downloaded statewide CIMIS daily station report, keeps the published
# Penman-Monteith ETo (mm/day) for 2014-01-01 to 2024-12-31, and audits daily
# coverage by station, year and calendar month. No station is excluded here.
# Inputs:  CIMIS daily station reports (CSV), folder set by CIMIS_STATEWIDE_PM_ETO_DIR in .Renviron
#          (public; see data/README.md)
# Outputs: outputs/1_station_based_eto/1a_cimis_daily_eto/
#            daily ETo table, station-month-year coverage, station coverage audit
# Run from the repository root (open ETo-RS-ML.Rproj).
# =============================================================================

options(stringsAsFactors = FALSE)

source_dir <- Sys.getenv("CIMIS_STATEWIDE_PM_ETO_DIR")
if (!file.exists("CITATION.cff")) stop("Run this script from the repository root.", call. = FALSE)
derived_dir <- file.path("outputs", "1_station_based_eto", "1a_cimis_daily_eto")
dir.create(derived_dir, recursive = TRUE, showWarnings = FALSE)

if (!nzchar(source_dir) || !dir.exists(source_dir)) {
  stop("CIMIS_STATEWIDE_PM_ETO_DIR is unavailable. Check .Renviron and restart R.")
}

input_files <- list.files(source_dir, pattern = "[.]csv$", full.names = TRUE, ignore.case = TRUE)
if (length(input_files) == 0) stop("No station CSV files found in: ", source_dir)

# skipNul = TRUE handles embedded null characters without altering the raw file.
read_cimis_report <- function(path) {
  x <- read.csv(
    path,
    check.names = FALSE,
    colClasses = "character",
    na.strings = c("", "NA", "N/A"),
    skipNul = TRUE
  )
  names(x) <- trimws(names(x))

  required <- c("Stn Id", "Stn Name", "CIMIS Region", "Date", "PM ETo (in)", "qc")
  missing <- setdiff(required, names(x))
  if (length(missing) > 0) {
    stop("Missing column(s) in ", basename(path), ": ", paste(missing, collapse = ", "))
  }

  # CIMIS exports may include a trailing blank line.
  x <- x[!is.na(x$Date) & trimws(x$Date) != "", , drop = FALSE]
  x$source_file <- basename(path)
  x
}

reports_list <- lapply(input_files, read_cimis_report)
combined_raw <- do.call(rbind, reports_list)

combined_raw$date <- as.Date(combined_raw$Date, format = "%m/%d/%Y")
if (anyNA(combined_raw$date)) stop("One or more CIMIS dates could not be parsed.")

combined_raw$station_id <- as.character(combined_raw[["Stn Id"]])
combined_raw$station_name <- combined_raw[["Stn Name"]]
combined_raw$cimis_region <- combined_raw[["CIMIS Region"]]
combined_raw$pm_eto_in_day <- suppressWarnings(as.numeric(combined_raw[["PM ETo (in)"]]))
combined_raw$pm_eto_mm_day <- combined_raw$pm_eto_in_day * 25.4
combined_raw$pm_eto_qc <- trimws(combined_raw$qc)
combined_raw$pm_eto_qc[is.na(combined_raw$pm_eto_qc) | combined_raw$pm_eto_qc == ""] <- NA_character_
combined_raw$year <- as.integer(format(combined_raw$date, "%Y"))
combined_raw$month <- as.integer(format(combined_raw$date, "%m"))

study_start <- as.Date("2014-01-01")
study_end <- as.Date("2024-12-31")
combined_raw <- combined_raw[
  combined_raw$date >= study_start & combined_raw$date <= study_end,
  ,
  drop = FALSE
]

duplicate_rows <- duplicated(combined_raw[c("station_id", "date")])
if (any(duplicate_rows)) {
  stop(
    "Duplicate station-date records found. First examples: ",
    paste(head(paste(combined_raw$station_id[duplicate_rows], combined_raw$date[duplicate_rows]), 5), collapse = "; ")
  )
}

write.csv(
  combined_raw,
  file.path(derived_dir, "cimis_statewide_pm_eto_reports_combined_raw.csv"),
  row.names = FALSE
)

daily_valid <- combined_raw[!is.na(combined_raw$pm_eto_mm_day), c(
  "station_id", "station_name", "cimis_region", "date", "year", "month",
  "pm_eto_in_day", "pm_eto_mm_day", "pm_eto_qc", "source_file"
)]
write.csv(
  daily_valid,
  file.path(derived_dir, "cimis_statewide_daily_pm_eto_2014_2024.csv"),
  row.names = FALSE
)

station_coverage <- do.call(rbind, lapply(split(combined_raw, combined_raw$station_id), function(x) {
  first_date <- min(x$date)
  last_date <- max(x$date)
  available_start <- max(study_start, first_date)
  available_end <- min(study_end, last_date)
  expected_days_while_reporting <- as.integer(available_end - available_start) + 1L
  valid_days <- sum(!is.na(x$pm_eto_mm_day))

  data.frame(
    station_id = x$station_id[1],
    station_name = x$station_name[1],
    cimis_region = x$cimis_region[1],
    first_reported_date = first_date,
    last_reported_date = last_date,
    days_in_2014_2024 = nrow(x),
    valid_pm_eto_days = valid_days,
    expected_days_while_reporting = expected_days_while_reporting,
    coverage_while_reporting_percent = round(100 * valid_days / expected_days_while_reporting, 1),
    study_period_coverage_percent = round(100 * valid_days / as.integer(study_end - study_start + 1L), 1),
    quality_flagged_observations = sum(!is.na(x$pm_eto_qc)),
    stringsAsFactors = FALSE
  )
}))
station_coverage <- station_coverage[order(as.integer(station_coverage$station_id)), ]

month_year_grid <- expand.grid(
  station_id = unique(combined_raw$station_id),
  year = 2014:2024,
  month = 1:12,
  stringsAsFactors = FALSE
)
month_year_grid$month_start <- as.Date(sprintf("%04d-%02d-01", month_year_grid$year, month_year_grid$month))
month_year_grid$expected_days_in_month <- as.integer(
  as.Date(format(month_year_grid$month_start + 32, "%Y-%m-01")) - month_year_grid$month_start
)

month_year_valid <- aggregate(
  pm_eto_mm_day ~ station_id + year + month,
  data = daily_valid,
  FUN = function(v) c(valid_daily_observations = length(v), mean_pm_eto_mm_day = mean(v))
)
month_year_valid <- do.call(data.frame, month_year_valid)
names(month_year_valid)[4:5] <- c("valid_daily_observations", "mean_pm_eto_mm_day")

station_month_coverage <- merge(
  month_year_grid,
  month_year_valid,
  by = c("station_id", "year", "month"),
  all.x = TRUE
)
station_month_coverage$valid_daily_observations[is.na(station_month_coverage$valid_daily_observations)] <- 0L
station_month_coverage$daily_coverage_percent <- round(
  100 * station_month_coverage$valid_daily_observations / station_month_coverage$expected_days_in_month,
  1
)
station_month_coverage$month_year_80_percent_complete <- station_month_coverage$daily_coverage_percent >= 80
station_month_coverage$month_name <- month.abb[station_month_coverage$month]
station_month_coverage <- station_month_coverage[order(
  as.integer(station_month_coverage$station_id),
  station_month_coverage$year,
  station_month_coverage$month
), ]

write.csv(
  station_coverage,
  file.path(derived_dir, "cimis_statewide_station_coverage_audit.csv"),
  row.names = FALSE
)
write.csv(
  station_month_coverage,
  file.path(derived_dir, "cimis_statewide_station_month_year_coverage.csv"),
  row.names = FALSE
)

# This summary does not exclude stations; it reveals their potential eligibility
# under an 80%-daily-coverage / 8-years-per-calendar-month candidate rule.
candidate_rule_preview <- do.call(rbind, lapply(split(station_month_coverage, station_month_coverage$station_id), function(x) {
  calendar_months_with_8_complete_years <- sum(
    tapply(x$month_year_80_percent_complete, x$month, sum) >= 8
  )
  data.frame(
    station_id = x$station_id[1],
    calendar_months_with_at_least_8_complete_years = calendar_months_with_8_complete_years,
    would_meet_candidate_rule = calendar_months_with_8_complete_years == 12,
    stringsAsFactors = FALSE
  )
}))
candidate_rule_preview <- merge(
  station_coverage[c("station_id", "station_name", "cimis_region")],
  candidate_rule_preview,
  by = "station_id",
  all.x = TRUE
)
candidate_rule_preview <- candidate_rule_preview[order(as.integer(candidate_rule_preview$station_id)), ]
write.csv(
  candidate_rule_preview,
  file.path(derived_dir, "cimis_statewide_completeness_rule_preview.csv"),
  row.names = FALSE
)

cat("Imported", nrow(combined_raw), "raw daily records from", length(reports_list), "stations.\n")
cat("Retained", nrow(daily_valid), "daily records with numeric PM ETo.\n")
cat("Wrote statewide raw data and coverage audit tables to", derived_dir, "\n")
