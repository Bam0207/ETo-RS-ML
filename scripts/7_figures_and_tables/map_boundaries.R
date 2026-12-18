# =============================================================================
# Map boundaries for the figures
# Paper: used by Figures 4 and 8
#
# Downloads Natural Earth 1:10m Admin 1 - States, Provinces, version 5.1.1 (public
# domain) once into data/external/, records its checksum and retrieval date, and
# writes California, neighbouring-state and Mexican-context layers (EPSG:4326)
# to one GeoPackage. Cartographic context only; no values are computed from it.
#
# Inputs:  https://naturalearth.s3.amazonaws.com/10m_cultural/ne_10m_admin_1_states_provinces.zip
# Outputs: outputs/7_figures_and_tables/map_boundaries/
#            map_context_natural_earth_admin1.gpkg, metadata CSV and README
# Run from the repository root (open ETo-RS-ML.Rproj).
# =============================================================================

options(stringsAsFactors = FALSE)

if (!requireNamespace("sf", quietly = TRUE)) {
  stop("Install package 'sf' before running this script.", call. = FALSE)
}
library(sf)

if (!file.exists("CITATION.cff")) stop("Run this script from the repository root.", call. = FALSE)
external_dir <- file.path("data", "external", "natural_earth_admin1_v5_1_1")
output_dir <- file.path("outputs", "7_figures_and_tables", "map_boundaries")
dir.create(external_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

source_name <- "Natural Earth 1:10m Admin 1 - States, Provinces"
source_version <- "5.1.1"
source_page <- "https://www.naturalearthdata.com/downloads/10m-cultural-vectors/10m-admin-1-states-provinces/"
source_archive_url <- "https://naturalearth.s3.amazonaws.com/10m_cultural/ne_10m_admin_1_states_provinces.zip"
archive_path <- file.path(external_dir, "ne_10m_admin_1_states_provinces.zip")
source_extract_dir <- file.path(external_dir, "ne_10m_admin_1_states_provinces")
context_gpkg <- file.path(output_dir, "map_context_natural_earth_admin1.gpkg")
metadata_csv <- file.path(output_dir, "map_context_natural_earth_admin1_metadata.csv")
readme_path <- file.path(output_dir, "README_map_context_natural_earth_admin1.txt")

if (!file.exists(archive_path)) {
  message("Downloading Natural Earth Admin 1 boundary archive...")
  tryCatch(
    utils::download.file(source_archive_url, archive_path, mode = "wb", quiet = TRUE),
    error = function(error) stop("Natural Earth archive download failed: ", conditionMessage(error), call. = FALSE)
  )
}
if (!file.exists(archive_path) || file.info(archive_path)$size == 0) {
  stop("Natural Earth archive is unavailable or empty: ", archive_path, call. = FALSE)
}

if (!dir.exists(source_extract_dir) || !length(list.files(source_extract_dir, pattern = "[.]shp$", recursive = TRUE))) {
  dir.create(source_extract_dir, recursive = TRUE, showWarnings = FALSE)
  utils::unzip(archive_path, exdir = source_extract_dir)
}
shapefiles <- list.files(source_extract_dir, pattern = "[.]shp$", recursive = TRUE, full.names = TRUE)
if (length(shapefiles) != 1L) {
  stop("Expected one shapefile after extracting the Natural Earth archive; found ", length(shapefiles), ".", call. = FALSE)
}

admin1 <- st_read(shapefiles, quiet = TRUE) |> st_transform(4326)
admin_column <- if ("admin" %in% names(admin1)) "admin" else NA_character_
name_column <- if ("name" %in% names(admin1)) "name" else if ("name_en" %in% names(admin1)) "name_en" else NA_character_
if (anyNA(c(admin_column, name_column))) {
  stop("Natural Earth attribute schema does not contain the expected admin and name fields.", call. = FALSE)
}

admin_values <- as.character(admin1[[admin_column]])
name_values <- as.character(admin1[[name_column]])
california <- admin1[admin_values == "United States of America" & name_values == "California", ]
neighbor_states <- admin1[
  admin_values == "United States of America" & name_values %in% c("Oregon", "Nevada", "Arizona"),
]
mexico_context <- admin1[
  admin_values == "Mexico" & name_values %in% c("Baja California", "Baja California Sur", "Sonora"),
]

if (nrow(california) != 1L || nrow(neighbor_states) != 3L || nrow(mexico_context) != 3L) {
  stop(
    "Unexpected Natural Earth selections: California=", nrow(california),
    ", neighboring states=", nrow(neighbor_states),
    ", Mexican context units=", nrow(mexico_context), ".",
    call. = FALSE
  )
}

retrieved_utc <- format(Sys.time(), tz = "UTC", usetz = TRUE)
citation_text <- paste0(
  "Natural Earth. ", format(Sys.Date(), "%Y"),
  ". Natural Earth 1:10m Cultural Vectors: Admin 1 - States, Provinces, version ",
  source_version, ". Accessed ", format(Sys.Date(), "%Y-%m-%d"), ". ", source_page
)
context_fields <- function(x, layer_label) {
  attributes <- data.frame(
    name = as.character(x[[name_column]]),
    admin = as.character(x[[admin_column]]),
    context_layer = layer_label,
    source_name = source_name,
    source_version = source_version,
    source_page = source_page,
    retrieved_utc = retrieved_utc,
    stringsAsFactors = FALSE
  )
  st_sf(attributes, geometry = st_geometry(x), crs = st_crs(x))
}
california <- context_fields(california, "california")
neighbor_states <- context_fields(neighbor_states, "neighbor_states")
mexico_context <- context_fields(mexico_context, "mexico_context")

# The target is dedicated to regenerated map context, so replacement on rerun
# is safe and prevents stale layers from persisting.
if (file.exists(context_gpkg) && !file.remove(context_gpkg)) {
  stop("Unable to replace existing map-context GeoPackage: ", context_gpkg, call. = FALSE)
}
st_write(california, context_gpkg, layer = "california", quiet = TRUE)
st_write(neighbor_states, context_gpkg, layer = "neighbor_states", append = TRUE, quiet = TRUE)
st_write(mexico_context, context_gpkg, layer = "mexico_context", append = TRUE, quiet = TRUE)

metadata <- data.frame(
  source_name = source_name,
  source_version = source_version,
  source_page = source_page,
  source_archive_url = source_archive_url,
  downloaded_archive = archive_path,
  archive_md5 = unname(tools::md5sum(archive_path)),
  retrieved_utc = retrieved_utc,
  suggested_citation = citation_text,
  coordinate_reference_system = "EPSG:4326 (WGS 84)",
  california_features = nrow(california),
  neighbor_state_features = nrow(neighbor_states),
  mexico_context_features = nrow(mexico_context),
  stringsAsFactors = FALSE
)
write.csv(metadata, metadata_csv, row.names = FALSE)
writeLines(
  c(
    "Map boundaries for the California figures",
    "",
    paste("Source:", source_name, "version", source_version),
    paste("Source page:", source_page),
    paste("Direct archive:", source_archive_url),
    paste("Downloaded archive:", archive_path),
    paste("Archive MD5:", metadata$archive_md5),
    paste("Retrieved (UTC):", retrieved_utc),
    paste("Suggested citation:", citation_text),
    "",
    "Layers:",
    "- california: California, United States of America",
    "- neighbor_states: Oregon, Nevada, and Arizona",
    "- mexico_context: Baja California, Baja California Sur, and Sonora",
    "",
    "Natural Earth presents de facto boundaries by default. These layers provide",
    "cartographic context only; they are not used in ETo calculations or metrics."
  ),
  readme_path
)

cat("Wrote documented map context to:\n", context_gpkg, "\n", sep = "")
print(metadata)
