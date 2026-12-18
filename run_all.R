# =============================================================================
# Run the full ETo-RS-ML workflow in the order of the paper's Methods.
#
# Open ETo-RS-ML.Rproj (so the working directory is the repository root), set up
# .Renviron as described in README.md, check the three options below, then:
#   source("run_all.R")
# The two switches can also be set before sourcing, e.g.
#   run_model_steps <- FALSE; source("run_all.R")
#
# Steps that cannot run inside R are listed but skipped:
#   2a, 2b  Google Earth Engine scripts (their exports are provided or must be
#           placed in the paths given in each script's header)
#   EBK     run in ArcGIS Pro; the 12 surfaces are provided in data/ebk_arcgis_surfaces/
# Every step writes to its own folder under outputs/. A log with timings and
# sessionInfo() is written to outputs/run_log.txt.
# =============================================================================

# ---- Options ----------------------------------------------------------------
# Steps 2c-2f and 5g apply the Liu et al. (2024) random forest. They need the
# model file (LIU_MODEL_DIR) and the statewide predictor stacks; 2f takes
# several hours. FALSE uses the RS-ML outputs provided in outputs/2_rsml_eto/.
if (!exists("run_model_steps")) run_model_steps <- TRUE

# Step 5b downloads CIMIS daily weather through the CIMIS Web API (needs your own
# key, pasted in 5b; about 30-90 minutes). FALSE uses the provided 5b outputs.
if (!exists("download_weather")) download_weather <- FALSE

# Python steps (6a, Figure A2, Tables A1-A2). Leave as "" to use the first working
# python3 found, or set the full path of the Python you want to use.
if (!exists("python")) python <- ""
python <- path.expand(python)

# ---- Setup ------------------------------------------------------------------
if (!file.exists("CITATION.cff") || !dir.exists("scripts")) {
  stop("Open ETo-RS-ML.Rproj (or set the working directory to the repository root) first.", call. = FALSE)
}
if (file.exists(".Renviron")) readRenviron(".Renviron")
dir.create("outputs", showWarnings = FALSE)
log_file <- file.path("outputs", "run_log.txt")
log_line <- function(...) {
  line <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "  ", ...)
  message(line)
  cat(line, "\n", file = log_file, append = TRUE, sep = "")
}
cat("", file = log_file)

# ---- Progress bar -------------------------------------------------------------
# Counts every step listed below (run, skipped or not) and prints a bar before each.
step_names <- local({
  x <- readLines("run_all.R")
  x <- x[grepl('^\\s*(run_r|run_py|skip)\\("', x)]
  unique(basename(sub('^\\s*(run_r|run_py|skip)\\("([^"]+)".*$', "\\2", x)))
})
n_steps <- length(step_names)
step_i <- 0
run_t0 <- Sys.time()
progress <- function(script, status) {
  step_i <<- step_i + 1
  width <- 30
  filled <- round(width * step_i / n_steps)
  el <- as.numeric(difftime(Sys.time(), run_t0, units = "secs"))
  bar <- sprintf("[%s%s] %3d%%  step %d of %d  |  elapsed %d:%02d:%02d  |  %s %s",
                 strrep("#", filled), strrep("-", width - filled),
                 round(100 * step_i / n_steps), step_i, n_steps,
                 el %/% 3600, (el %% 3600) %/% 60, floor(el %% 60), status, basename(script))
  message("\n", bar)
  flush.console()
}

# Optional: resume from a step, e.g. start_from <- "6a" (skips everything before it).
if (!exists("start_from")) start_from <- NULL
started <- is.null(start_from)
should_run <- function(script) {
  if (!started && startsWith(basename(script), start_from)) started <<- TRUE
  started
}

# Find a Python 3 that starts (and, for the figure steps, has numpy, pandas and matplotlib).
python_works <- function(py, modules = character()) {
  if (!nzchar(py) || !file.exists(py)) return(FALSE)
  code <- paste0("import sys; assert sys.version_info >= (3, 8)",
                 if (length(modules)) paste0("; import ", paste(modules, collapse = ", ")) else "")
  res <- suppressWarnings(system2(py, c("-c", shQuote(code)), stdout = TRUE, stderr = TRUE))
  is.null(attr(res, "status"))
}
pick_python <- function(modules) {
  if (nzchar(python)) {
    if (!python_works(python, modules)) stop("The Python set in run_all.R (", python,
      ") does not start or lacks: ", paste(modules, collapse = ", "), call. = FALSE)
    return(python)
  }
  candidates <- unique(c("/opt/homebrew/bin/python3", "/usr/local/bin/python3",
                         Sys.which("python3"), "/usr/bin/python3",
                         Sys.glob("/Library/Frameworks/Python.framework/Versions/3.*/bin/python3")))
  for (py in candidates) if (python_works(py, modules)) return(py)
  stop("No working Python 3.8+ with ", if (length(modules)) paste(modules, collapse = ", ") else "the standard library",
       " was found. Install Python 3 (for example with Homebrew) and run\n  python3 -m pip install numpy pandas matplotlib",
       call. = FALSE)
}

run_r <- function(script) {
  if (!should_run(script)) { progress(script, "skipping"); return(invisible(log_line("SKIP  ", script, "  (before start_from)"))) }
  progress(script, "running")
  path <- file.path("scripts", script)
  log_line("START ", script)
  t0 <- Sys.time()
  source(path, local = new.env(parent = globalenv()), echo = FALSE)
  log_line("DONE  ", script, sprintf("  (%.1f min)", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
run_py <- function(script, args = character()) {
  if (!should_run(script)) { progress(script, "skipping"); return(invisible(log_line("SKIP  ", script, "  (before start_from)"))) }
  progress(script, "running")
  modules <- if (grepl("^7_", script)) c("numpy", "pandas", "matplotlib") else character()
  py <- pick_python(modules)
  log_line("START ", script, "  (", py, ")")
  out <- suppressWarnings(system2(py, c(shQuote(file.path("scripts", script)), shQuote(args)),
                                  stdout = TRUE, stderr = TRUE))
  if (length(out)) message(paste(out, collapse = "\n"))
  status <- attr(out, "status")
  if (!is.null(status) && status != 0) stop("Python step failed: ", script, " (see the messages above)", call. = FALSE)
  log_line("DONE  ", script)
}
skip <- function(script, why) { progress(script, "skipping"); log_line("SKIP  ", script, "  (", why, ")") }

# ---- 1  Station-based ETo (Methods 2.2) ------------------------------------
run_r("1_station_based_eto/1a_import_cimis_daily_eto.R")
run_r("1_station_based_eto/1b_build_station_climatologies.R")
run_r("1_station_based_eto/1c_get_station_locations.R")

# ---- 2  RS-ML ETo (Methods 2.3) ---------------------------------------------
skip("2_rsml_eto/2a_gee_station_predictors.js", "Google Earth Engine; uses the provided export")
skip("2_rsml_eto/2b_gee_statewide_predictors.js", "Google Earth Engine; stacks go in data/external/")
if (run_model_steps) {
  run_r("2_rsml_eto/2c_export_model_metadata.R")
  run_r("2_rsml_eto/2d_check_model_july_2018.R")
  run_r("2_rsml_eto/2e_predict_rsml_at_stations.R")
  run_r("2_rsml_eto/2f_build_rsml_surfaces.R")
} else {
  for (s in c("2c_export_model_metadata.R", "2d_check_model_july_2018.R",
              "2e_predict_rsml_at_stations.R", "2f_build_rsml_surfaces.R")) {
    skip(file.path("2_rsml_eto", s), "run_model_steps = FALSE; provided outputs used")
  }
}

# ---- 3  Station-point agreement (Methods 2.4) ------------------------------
run_r("3_station_point_agreement/3a_sample_rsml_surfaces_at_stations.R")
run_r("3_station_point_agreement/3b_station_point_metrics.R")

# ---- 4  Continuous surface agreement (Methods 2.5) -------------------------
run_r("4_continuous_surface_agreement/4a_station_climatology_table.R")
run_r("4_continuous_surface_agreement/4b_prepare_interpolation_inputs.R")
skip("EBK in ArcGIS Pro", "surfaces provided in data/ebk_arcgis_surfaces/")
run_r("4_continuous_surface_agreement/4c_align_ebk_surfaces.R")
run_r("4_continuous_surface_agreement/4d_audit_interpolation_inputs.R")
run_r("4_continuous_surface_agreement/4e_compare_interpolation_methods.R")
run_r("4_continuous_surface_agreement/4f_interpolation_cross_validation.R")
run_r("4_continuous_surface_agreement/4g_surface_difference_metrics.R")
run_r("4_continuous_surface_agreement/4h_relative_differences.R")

# ---- 5  Seasonal and environmental associations (Methods 2.6) -------------
run_r("5_environmental_associations/5a_matched_year_station_differences.R")
if (download_weather) {
  run_r("5_environmental_associations/5b_weather_climatologies.R")
} else {
  skip("5_environmental_associations/5b_weather_climatologies.R", "download_weather = FALSE; provided outputs used")
}
run_r("5_environmental_associations/5c_distance_to_coast.R")
run_r("5_environmental_associations/5d_seasonal_regression_lmg.R")
run_r("5_environmental_associations/5e_regression_diagnostics.R")
run_r("5_environmental_associations/5f_cool_season_without_january.R")
if (run_model_steps) {
  run_r("5_environmental_associations/5g_day_of_year_diagnostic.R")
} else {
  skip("5_environmental_associations/5g_day_of_year_diagnostic.R", "run_model_steps = FALSE; provided outputs used")
}

# ---- 6  Net-irrigation requirement (Methods 2.7) ---------------------------
daily_reports_dir <- Sys.getenv("CIMIS_DAILY_REPORTS_DIR", unset = file.path("data", "external", "cimis_daily_reports"))
run_py("6_net_irrigation_requirement/6a_consolidate_daily_weather.py",
       c(daily_reports_dir, file.path("outputs", "6_net_irrigation_requirement", "6a_daily_weather",
                                      "daily_2014_2024_consolidated_deduplicated.csv")))
run_r("6_net_irrigation_requirement/6b_prepare_almond_cdl.R")
run_r("6_net_irrigation_requirement/6c_almond_net_irrigation.R")
run_r("6_net_irrigation_requirement/6d_check_annual_totals.R")

# ---- 7  Figures and tables (paper numbering) -------------------------------
run_r("7_figures_and_tables/map_boundaries.R")
run_r("7_figures_and_tables/fig01_methods_workflow.R")
run_r("7_figures_and_tables/fig02_04_station_point_agreement.R")
run_r("7_figures_and_tables/fig05_monthly_surface_agreement.R")
run_r("7_figures_and_tables/fig06_monthly_relative_difference_maps.R")
run_r("7_figures_and_tables/fig07_environmental_associations.R")
run_r("7_figures_and_tables/fig08_almond_net_irrigation.R")
run_py("7_figures_and_tables/figA2_day_of_year_diagnostic.py")
run_r("7_figures_and_tables/table01_interpolation_cross_validation.R")
run_r("7_figures_and_tables/table02_environmental_predictors.R")
run_py("7_figures_and_tables/tableA1_A2_appendix_tables.py")

# ---- Session record -----------------------------------------------------------
writeLines(capture.output(sessionInfo()), file.path("outputs", "session_info.txt"))
message("\n[", strrep("#", 30), "] 100%  all ", n_steps, " steps finished")
log_line("Workflow complete. Session details: outputs/session_info.txt")
