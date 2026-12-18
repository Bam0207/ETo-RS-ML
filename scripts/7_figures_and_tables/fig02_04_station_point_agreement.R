# =============================================================================
# Figures 2, 3, 4 and A1  Station-point agreement
# Paper: Results 3.1; Appendix Figure A1
# Figure 2   station-month agreement (scatter, 1,260 pairs at 105 stations)
# Figure 3   monthly mean RS-ML and station-based ETo with percent bias
# Figure 4   station-level mean signed differences (map)
# Figure A1  station-month signed differences by CIMIS region (two pages)
# RS-ML values are the statewide surfaces sampled at the stations (3a); the two
# stations on water-masked cells have no value. Signed difference = RS-ML minus
# station-based ETo (mm/day). Figure 4 uses an Esri World Imagery basemap
# downloaded at run time into cache/maptiles (not redistributed).
# Inputs:  outputs/3_station_point_agreement/3a_rsml_surfaces_at_stations/liu_vs_cimis_core107_surface105_monthly_comparison.csv
#          outputs/3_station_point_agreement/3b_station_point_metrics/station_month_residuals.csv
#          outputs/1_station_based_eto/1c_station_locations/cimis_statewide_core107_station_locations.csv
#          outputs/7_figures_and_tables/map_boundaries/map_context_natural_earth_admin1.gpkg
# Outputs: outputs/7_figures_and_tables/Figure_02_station_month_agreement, Figure_03_monthly_mean_eto,
#          Figure_04_station_bias_map (.png/.pdf), Figure_A1_station_month_differences_a/_b (.png/.pdf)
#          and Figure_A1_station_month_differences.pdf (both pages)
# Run from the repository root (open ETo-RS-ML.Rproj).
# =============================================================================

options(stringsAsFactors = FALSE)

required_packages <- c(
  "dplyr", "ggplot2", "maptiles", "patchwork", "readr", "scales", "sf",
  "terra", "tidyr", "tidyterra"
)
missing_packages <- required_packages[!vapply(required_packages, requireNamespace,
  logical(1), quietly = TRUE
)]
if (length(missing_packages)) {
  stop(
    "Install these packages before running this script: ",
    paste(missing_packages, collapse = ", "),
    call. = FALSE
  )
}

library(dplyr)
library(ggplot2)
library(maptiles)
library(readr)
library(scales)
library(sf)
library(terra)
library(tidyr)
library(tidyterra)

if (!file.exists("CITATION.cff")) stop("Run this script from the repository root.", call. = FALSE)
STATION_DIR <- file.path("outputs", "3_station_point_agreement", "3b_station_point_metrics")
FIGURE_DIR <- file.path("outputs", "7_figures_and_tables")
BASEMAP_CACHE_DIR <- file.path("cache", "maptiles")
SURFACE_COMPARISON_CSV <- file.path(
  "outputs", "3_station_point_agreement", "3a_rsml_surfaces_at_stations",
  "liu_vs_cimis_core107_surface105_monthly_comparison.csv"
)
STATION_LOCATIONS_CSV <- file.path(
  "outputs", "1_station_based_eto", "1c_station_locations", "cimis_statewide_core107_station_locations.csv"
)
MAP_CONTEXT_GPKG <- file.path(
  "outputs", "7_figures_and_tables", "map_boundaries", "map_context_natural_earth_admin1.gpkg"
)
dir.create(FIGURE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(BASEMAP_CACHE_DIR, recursive = TRUE, showWarnings = FALSE)

read_metric_csv <- function(name) {
  path <- file.path(STATION_DIR, name)
  if (!file.exists(path)) stop("Missing station-metrics input: ", path, call. = FALSE)
  read_csv(path, show_col_types = FALSE)
}

# The 3b station-month table supplies the station-based climatologies and
# CIMIS-region metadata. RS-ML values come from the statewide surfaces sampled
# at the stations (3a), not from the point predictions.
direct_station_month <- read_metric_csv("station_month_residuals.csv")

for (path in c(SURFACE_COMPARISON_CSV, STATION_LOCATIONS_CSV)) {
  if (!file.exists(path)) stop("Missing input: ", path, call. = FALSE)
}
if (!file.exists(MAP_CONTEXT_GPKG)) {
  stop("Map-boundary GeoPackage is required (run map_boundaries.R): ", MAP_CONTEXT_GPKG, call. = FALSE)
}

# RS-ML surface values sampled at the stations (3a). Pacific Grove (193) and
# Jersey Island (247) fall on water-masked raster cells and have no surface
# value, leaving 105 stations x 12 months = 1,260 comparisons.
surface_comparison <- read_csv(SURFACE_COMPARISON_CSV, show_col_types = FALSE) %>%
  mutate(station_id = as.character(station_id)) %>%
  filter(has_surface_value)
complete_stations <- surface_comparison %>%
  count(station_id) %>%
  filter(n == 12L) %>%
  pull(station_id)
surface_comparison <- filter(surface_comparison, station_id %in% complete_stations)

surface_coordinates <- read_csv(STATION_LOCATIONS_CSV, show_col_types = FALSE) %>%
  transmute(station_id = as.character(station_id), longitude, latitude) %>%
  filter(station_id %in% complete_stations)

surface_bias_long <- surface_comparison %>%
  transmute(station_id, month = as.integer(month), signed_error_mm_day = surface_minus_cimis_mm_day)

cimis_month <- direct_station_month %>%
  transmute(
    station_id = as.character(station_id), month,
    pm_eto_mm_day
  ) %>%
  distinct()

station_metadata <- direct_station_month %>%
  transmute(
    station_id = as.character(station_id), station_name, cimis_region
  ) %>%
  distinct()

station_month <- surface_bias_long %>%
  inner_join(cimis_month, by = c("station_id", "month")) %>%
  left_join(station_metadata, by = "station_id") %>%
  left_join(surface_coordinates, by = "station_id") %>%
  mutate(
    liu_eto_mm_day = pm_eto_mm_day + signed_error_mm_day,
    absolute_error_mm_day = abs(signed_error_mm_day),
    month_name = factor(month.abb[month], levels = month.abb, ordered = TRUE)
  ) %>%
  arrange(as.integer(station_id), month)

if (nrow(station_month) != 105L * 12L ||
    n_distinct(station_month$station_id) != 105L ||
    anyNA(station_month$liu_eto_mm_day)) {
  stop("Expected 1,260 complete raster-surface station-month comparisons.", call. = FALSE)
}

station_summary <- station_month %>%
  group_by(station_id, station_name, cimis_region, longitude, latitude) %>%
  summarise(
    pm_eto_mm_day = mean(pm_eto_mm_day),
    liu_eto_mm_day = mean(liu_eto_mm_day),
    mean_bias_mm_day = mean(signed_error_mm_day),
    mean_mae_mm_day = mean(absolute_error_mm_day),
    .groups = "drop"
  )

monthly_metrics <- station_month %>%
  group_by(month, month_name) %>%
  summarise(
    n_pairs = n(),
    mean_cimis_pm_eto_mm_day = mean(pm_eto_mm_day),
    mean_rsml_eto_mm_day = mean(liu_eto_mm_day),
    mbe_mm_day = mean(signed_error_mm_day),
    mae_mm_day = mean(absolute_error_mm_day),
    rmse_mm_day = sqrt(mean(signed_error_mm_day^2)),
    pbias_percent = 100 * sum(signed_error_mm_day) / sum(pm_eto_mm_day),
    pearson_r = cor(pm_eto_mm_day, liu_eto_mm_day),
    .groups = "drop"
  )

month_levels <- month.abb
monthly_metrics <- monthly_metrics %>%
  mutate(month_name = factor(month_levels[month], levels = month_levels, ordered = TRUE)) %>%
  arrange(month)
station_month <- station_month %>%
  mutate(month_name = factor(month_name, levels = month_levels, ordered = TRUE))

save_plot <- function(plot, name, width, height, dpi = 320) {
  ggsave(
    filename = file.path(FIGURE_DIR, paste0(name, ".png")), plot = plot,
    width = width, height = height, units = "in", dpi = dpi, bg = "white"
  )
  # R's pdf() device cannot encode U+2212 and substitutes "-", which it already
  # draws with the minus glyph, so the PDF still shows a minus sign. The
  # resulting warnings are expected and muffled here; the PNG uses U+2212 directly.
  withCallingHandlers(
    ggsave(
      filename = file.path(FIGURE_DIR, paste0(name, ".pdf")), plot = plot,
      width = width, height = height, units = "in", bg = "white"
    ),
    warning = function(w) if (grepl("U+2212", conditionMessage(w), fixed = TRUE)) invokeRestart("muffleWarning")
  )
}

save_vertical_panels <- function(plots, name, width = 8.5, height = 10) {
  draw_panels <- function() {
    grid::grid.newpage()
    layout <- grid::grid.layout(nrow = length(plots), ncol = 1)
    grid::pushViewport(grid::viewport(layout = layout))
    for (i in seq_along(plots)) {
      print(
        plots[[i]],
        vp = grid::viewport(layout.pos.row = i),
        newpage = FALSE
      )
    }
    grid::popViewport()
  }

  grDevices::png(
    filename = file.path(FIGURE_DIR, paste0(name, ".png")),
    width = width, height = height, units = "in", res = 320, bg = "white"
  )
  draw_panels()
  grDevices::dev.off()

  grDevices::pdf(
    file = file.path(FIGURE_DIR, paste0(name, ".pdf")),
    width = width, height = height, bg = "white"
  )
  draw_panels()
  grDevices::dev.off()
}

theme_station <- function(base_size = 10) {
  # Readability: all figure text bold Helvetica, axis text black.
  theme_minimal(base_size = base_size, base_family = "Helvetica") +
    theme(
      text = element_text(family = "Helvetica", face = "bold"),
      axis.text = element_text(colour = "black"),   
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", margin = margin(b = 3)),
      plot.subtitle = element_text(margin = margin(b = 7)),
      plot.caption = element_text(hjust = 0, colour = "grey35"),
      legend.position = "bottom"
    )
}

month_scale <- scale_x_discrete(drop = FALSE)

# Figure 4: station-level mean signed differences ---------------------------
# Positive bias means that RS-ML predicts a higher ETo value than CIMIS PM ETo.
bias_limit <- 1.75
stations_sf <- st_as_sf(station_summary, coords = c("longitude", "latitude"), crs = 4326)

# Map boundaries come from the Natural Earth GeoPackage built by map_boundaries.R.
california <- st_read(MAP_CONTEXT_GPKG, layer = "california", quiet = TRUE)
california_bbox <- st_bbox(california)

# World Imagery is downloaded only as needed and then retained in cache/maptiles.
# The raster is masked to the California polygon before plotting.
satellite <- maptiles::get_tiles(
  california,
  provider = "Esri.WorldImagery",
  zoom = 6,
  crop = TRUE,
  project = TRUE,
  cachedir = BASEMAP_CACHE_DIR
)
satellite <- terra::mask(satellite, terra::vect(california))
# Esri World Imagery credit, printed on the map as Esri requires for publications.
# Text is the service's own copyrightText, checked 2026-10-15 at
# https://services.arcgisonline.com/arcgis/rest/services/World_Imagery/MapServer?f=json
# Re-check it if the figure is regenerated later; the provider list can change.
ESRI_CREDIT <- "Basemap: Esri World Imagery. Source: Esri, Vantor, Earthstar Geographics, and the GIS User Community"

# Kept intentionally simple and placed just east of the angled border.
north_arrow_x <- -119.35
north_arrow_y0 <- 39.25
north_arrow_y1 <- 39.85
map_x_limits <- c(
  unname(california_bbox["xmin"]) - 0.35,
  unname(california_bbox["xmax"])
)
map_y_limits <- c(
  unname(california_bbox["ymin"]),
  unname(california_bbox["ymax"])
)

# Segmented 200-mile scale bar with 50-mile divisions, styled like Figure 8 and
# computed at its plotted latitude (the map is in geographic coordinates).
# Placed in the empty upper-right area east of the California border. Display only.
scale_y <- 41.25
scale_x0 <- -119.00
scale_miles <- seq(0, 200, by = 50)
scale_x <- scale_x0 + (scale_miles * 1.609344) / (111.32 * cos(scale_y * pi / 180))
scale_tick_height <- 0.18
scale_bar_height <- 0.24   # thicker bar

p_bias_map <- ggplot() +
  tidyterra::geom_spatraster_rgb(
    data = satellite,
    max_col_value = 255,
    alpha = 1
  ) +
  geom_sf(data = california, fill = NA, colour = "black", linewidth = 0.65) +
  annotate(
    "segment",
    x = north_arrow_x, y = north_arrow_y0,
    xend = north_arrow_x, yend = north_arrow_y1,
    colour = "black", linewidth = 0.65,
    arrow = grid::arrow(length = grid::unit(0.12, "in"), type = "closed")
  ) +
  annotate(
    "text",
    x = north_arrow_x, y = north_arrow_y1 + 0.16,
    label = "N", colour = "black", fontface = "bold", size = 4.6, family = "Helvetica"
  ) +
  annotate(
    "rect",
    xmin = head(scale_x, -1), xmax = tail(scale_x, -1),
    ymin = scale_y, ymax = scale_y + scale_bar_height,
    fill = rep(c("black", "white"), length.out = length(scale_x) - 1),
    colour = "black", linewidth = 0.45
  ) +
  # (tick marks extending past the bar removed, author request 2026-11-28)
  annotate(
    "text",
    x = scale_x, y = scale_y - 0.25,
    label = c(head(as.character(scale_miles), -1), paste(tail(scale_miles, 1), "mi")),
    size = 4.4, fontface = "bold", family = "Helvetica"
  ) +
  geom_sf(
    data = stations_sf,
    aes(fill = mean_bias_mm_day),
    shape = 21, size = 4.5, colour = "black", stroke = 1.1, alpha = 1   # thicker outline
  ) +
  # clip = "off" draws stations near the state border in full instead of cutting them at the panel edge.
  coord_sf(xlim = map_x_limits, ylim = map_y_limits, expand = FALSE, clip = "off") +
  labs(
    title = NULL,  # no title; the paper's caption goes below the figure
    # Definition moved from the top to below the legend.
    # Terminology: "mean signed difference" for station-level means;
    # "mean bias" is kept only for the named overall statistic (Figure 2 box).
    caption = "Mean signed difference = RS-ML ETo \u2212 station-based ETo",
    fill = "Mean signed difference (mm/day)"   # one line
  )

p_bias_map <- p_bias_map +
  scale_fill_gradient2(
    # Brighter, more saturated ends for legibility.
    # Neutral near-white midpoint so negative values read blue (not lavender) and positive red.
    low = "#0B57D0", mid = "#F7F7F7", high = "#E3120B", midpoint = 0,
    limits = c(-bias_limit, bias_limit), oob = squish,
    # Label both ends of the colour bar as well as -1, 0, 1 (display only).
    breaks = c(-bias_limit, -1, 0, 1, bias_limit),
    labels = function(x) sub("\\.?0+$", "", formatC(x, format = "f", digits = 2))
  ) +
  theme_station() +
  theme(
    # Print sizing: saved 8.5 in wide, shown about 6.5 in wide (x0.76). Title 18.3 pt -> 14 pt on the page.
    plot.title = element_text(hjust = 0.5, size = 18.3, face = "bold", margin = margin(b = 10)),
    plot.subtitle = element_text(hjust = 0.5, size = 14.5, face = "bold", margin = margin(b = 10)),
    plot.caption = element_text(size = 13, hjust = 0.5, face = "bold", colour = "black", margin = margin(t = 10)),   # smaller
    plot.caption.position = "plot",
    axis.title = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank(),
    legend.title = element_text(size = 13.5, margin = margin(r = 22)),  # room for the -1.75 label
    legend.frame = element_rect(colour = "black", linewidth = 0.5),   # black outline on the colour bar
    legend.text = element_text(size = 13),
    legend.key.height = grid::unit(0.72, "cm"),
    legend.key.width = grid::unit(1.05, "cm"),
    legend.spacing.x = grid::unit(0.45, "cm")
  )

# The Esri credit goes on a separate line under the mean-bias definition.
figure_4 <- p_bias_map + patchwork::plot_annotation(
  caption = ESRI_CREDIT,
  theme = theme(plot.caption = element_text(size = 8.5, hjust = 0.5, colour = "grey30", margin = margin(t = 4)))
)
save_plot(figure_4, "Figure_04_station_bias_map", width = 8.5, height = 8)

# Figure 3: monthly mean ETo and percent bias ------------------------------
# The labels are percent bias: (mean RS-ML - mean CIMIS) / mean CIMIS x 100.
monthly_eto <- monthly_metrics %>%
  select(
    month_name, mean_cimis_pm_eto_mm_day, mean_rsml_eto_mm_day,
    pbias_percent
  ) %>%
  pivot_longer(
    c(mean_cimis_pm_eto_mm_day, mean_rsml_eto_mm_day),
    names_to = "product", values_to = "eto_mm_day"
  ) %>%
  mutate(product = recode(
    product,
    mean_cimis_pm_eto_mm_day = "Station-based ETo",
    mean_rsml_eto_mm_day = "RS-ML ETo"
  ))

# Each label sits above the highest point of either line within +/- 0.45 month
# of its month (the lines slope steeply between months), so no label box
# overlaps a line. Display only; the percentages are unchanged.
label_clearance <- 0.50
line_peak_near <- function(m) {
  xs <- pmin(pmax(seq(m - 0.45, m + 0.45, length.out = 37), 1), 12)
  max(
    approx(monthly_metrics$month, monthly_metrics$mean_cimis_pm_eto_mm_day, xout = xs)$y,
    approx(monthly_metrics$month, monthly_metrics$mean_rsml_eto_mm_day, xout = xs)$y
  )
}
bias_labels <- monthly_metrics %>%
  transmute(
    month_name,
    y = vapply(month, line_peak_near, numeric(1)) + label_clearance,
    # Typographic minus sign (U+2212) for negative values.
    label = sub("^-", "\u2212", sprintf("%+.0f%%", pbias_percent))
  )

mean_eto_ceiling <- max(bias_labels$y) + 0.42

p_monthly_performance <- ggplot(monthly_eto, aes(month_name, eto_mm_day, colour = product, group = product)) +
  geom_linerange(
    data = monthly_metrics,
    aes(
      x = month_name,
      ymin = pmin(mean_cimis_pm_eto_mm_day, mean_rsml_eto_mm_day),
      ymax = pmax(mean_cimis_pm_eto_mm_day, mean_rsml_eto_mm_day)
    ),
    inherit.aes = FALSE, colour = "grey55", linewidth = 0.8
  ) +
  geom_line(linewidth = 1.25) +
  geom_point(size = 3.8) +
  geom_label(
    data = bias_labels,
    aes(x = month_name, y = y, label = label),
    inherit.aes = FALSE,
    size = 5.3, fontface = "bold", linewidth = 0, fill = "white", colour = "black"
  ) +
  scale_colour_manual(values = c("Station-based ETo" = "#333333", "RS-ML ETo" = "#00A6A6"),
                      breaks = c("Station-based ETo", "RS-ML ETo")) +  # keep the original legend order
  scale_y_continuous(
    limits = c(0, ceiling(mean_eto_ceiling)),
    breaks = seq(0, ceiling(mean_eto_ceiling), by = 1),
    expand = expansion(mult = c(0, 0))
  ) +
  month_scale +
  labs(
    title = NULL,  # no title; the paper's caption goes below the figure
    # Label definition moved from the top to below the legend.
    caption = "Labels: percent bias = [(RS-ML \u2212 station-based) / station-based] \u00d7 100",
    x = "Calendar month", y = "Mean ETo (mm/day)", colour = NULL
  ) +
  theme_station(14) +
  theme(
    # Print sizing: saved 10 in wide, shown about 6.5 in wide (x0.65). Title 21.5 pt -> 14 pt on the page.
    plot.title = element_text(hjust = 0.5, size = 21.5, face = "bold", margin = margin(b = 8)),
    plot.caption = element_text(hjust = 0.5, size = 16, colour = "black", margin = margin(t = 12)),
    plot.caption.position = "plot",
    axis.title = element_text(size = 17, face = "bold"),
    axis.title.x = element_text(size = 17, face = "bold", margin = margin(t = 18)),
    axis.title.y = element_text(size = 17, face = "bold", margin = margin(r = 22)),
    axis.text = element_text(size = 15, face = "bold"),
    legend.position = "bottom",
    legend.text = element_text(size = 15, face = "bold"),
    legend.key.width = grid::unit(1.1, "cm"),
    legend.key.spacing.x = grid::unit(2.8, "cm"),
    panel.grid.minor = element_blank()
  )

save_plot(p_monthly_performance, "Figure_03_monthly_mean_eto", width = 10, height = 8)

# Figure 2: station-month agreement ----------------------------------------
# Point colour shows which side of the 1:1 line each station-month falls on.
eto_ceiling <- ceiling(max(c(station_month$pm_eto_mm_day, station_month$liu_eto_mm_day), na.rm = TRUE))
# The y-axis stops at 8 mm/day to remove empty space (RS-ML never exceeds 6.92);
# stop if that would ever hide a point.
y_ceiling <- 8
if (max(station_month$liu_eto_mm_day, na.rm = TRUE) > y_ceiling) stop("RS-ML values exceed the Figure 2 y-axis limit.", call. = FALSE)
pooled_stats <- station_month %>%
  summarise(
    mbe = mean(signed_error_mm_day, na.rm = TRUE),
    mae = mean(absolute_error_mm_day, na.rm = TRUE),
    rmse = sqrt(mean(signed_error_mm_day^2, na.rm = TRUE)),
    r = cor(pm_eto_mm_day, liu_eto_mm_day, use = "complete.obs")
  ) %>%
  # Placed in the empty lower-right corner so the box hides no points.
  mutate(
    x = eto_ceiling - 0.15,
    y = 0.15,
    label = sprintf(
      "Mean bias: %+.2f mm/day\nMean absolute error: %.2f mm/day\nRMSE: %.2f mm/day\nPearson r: %.2f",
      mbe, mae, rmse, r
    )
  )

pooled_scatter_data <- station_month %>%
  mutate(
    agreement_side = if_else(
      signed_error_mm_day >= 0,
      "RS-ML higher than station-based ETo",
      "RS-ML lower than station-based ETo"
    )
  )

p_monthly_scatter <- ggplot(
  pooled_scatter_data,
  aes(pm_eto_mm_day, liu_eto_mm_day, fill = agreement_side)
) +
  geom_abline(slope = 1, intercept = 0, colour = "black", linewidth = 0.9) +
  # Filled circles with a thin black outline.
  geom_point(shape = 21, colour = "black", stroke = 0.3, alpha = 0.85, size = 2.5) +
  geom_label(
    data = pooled_stats,
    aes(x = x, y = y, label = label),
    inherit.aes = FALSE,
    hjust = 1,
    vjust = 0,
    size = 5.6,
    fontface = "bold",
    colour = "black",
    fill = "white",
    linewidth = 0.45,
    label.padding = grid::unit(0.22, "lines")
  ) +
  scale_fill_manual(
    values = c(
      "RS-ML higher than station-based ETo" = "#D73027",
      "RS-ML lower than station-based ETo" = "#0072B2"
    ),
    name = NULL
  ) +
  guides(fill = guide_legend(override.aes = list(size = 4.8, alpha = 1))) +
  scale_x_continuous(breaks = seq(0, eto_ceiling, by = 1)) +
  scale_y_continuous(breaks = seq(0, y_ceiling, by = 1)) +
  coord_equal(xlim = c(0, eto_ceiling), ylim = c(0, y_ceiling), expand = FALSE) +
  labs(
    title = NULL,  # no title; the paper's caption goes below the figure
    x = "Station-based ETo (mm/day)",
    y = "RS-ML ETo (mm/day)"
  ) +
  # Text sized for print: the figure is reduced to about 6.5 inches wide on the page.
  theme_station(19) +
  theme(
    plot.title = element_text(size = 21.5, hjust = 0.5, margin = margin(b = 16)),  # 14 pt on the page
    axis.title.x = element_text(face = "bold", margin = margin(t = 15)),
    axis.title.y = element_text(face = "bold", margin = margin(r = 17)),
    axis.text = element_text(size = 17, colour = "black"),
    axis.ticks = element_line(colour = "black", linewidth = 0.5),
    axis.ticks.length = grid::unit(0.16, "cm"),
    panel.grid.major = element_line(colour = "grey88", linewidth = 0.4),
    legend.position = "bottom",
    legend.text = element_text(size = 16, face = "bold", margin = margin(l = 3)),  # 16 so the longer "station-based ETo" labels fit
    legend.key.width = grid::unit(0.45, "cm"),
    legend.key.height = grid::unit(0.7, "cm"),
    legend.key.spacing.x = grid::unit(0.7, "cm"),
    plot.margin = margin(10, 18, 12, 18)
  )

save_plot(p_monthly_scatter, "Figure_02_station_month_agreement", width = 10, height = 9)

# Figure A1: station-by-month signed differences ----------------------------
# CIMIS regions are an external, agency-defined station grouping. The two-page
# layout keeps each page readable at US Letter portrait size.
page_a_regions <- c(
  "Northeast Plateau", "North Coast Valleys", "Sacramento Valley",
  "Sierra Nevada Foothills", "San Francisco Bay", "Monterey Bay",
  "Central Coast Valleys"
)
page_b_regions <- c(
  "San Joaquin Valley", "Owens Valley", "Mojave High Desert",
  "San Bernardino Mountains", "San Bernardino", "Los Angeles Basin",
  "South Coast Valleys", "Imperial/Coachella Valley"
)
region_order <- c(page_a_regions, page_b_regions)

station_order <- station_month %>%
  distinct(station_id, station_name, cimis_region) %>%
  left_join(
    station_summary %>% select(station_id, mean_bias_mm_day),
    by = "station_id"
  ) %>%
  mutate(cimis_region = factor(cimis_region, levels = region_order)) %>%
  arrange(cimis_region, mean_bias_mm_day, station_name) %>%
  mutate(station_label = station_name)

heatmap_data <- station_month %>%
  left_join(
    station_order %>% select(station_id, station_label),
    by = "station_id"
  ) %>%
  mutate(cimis_region = factor(cimis_region, levels = region_order))

make_residual_heatmap <- function(regions, title, subtitle, continuation_note) {
  page_station_order <- station_order %>%
    filter(as.character(cimis_region) %in% regions)

  page_data <- heatmap_data %>%
    filter(as.character(cimis_region) %in% regions) %>%
    mutate(
      cimis_region = factor(as.character(cimis_region), levels = regions),
      station_label = factor(station_label, levels = rev(page_station_order$station_label))
    )

  ggplot(page_data, aes(month_name, station_label, fill = signed_error_mm_day)) +
    geom_tile(colour = "white", linewidth = 0.18) +
    facet_grid(cimis_region ~ ., scales = "free_y", space = "free_y") +
    scale_fill_gradient2(
      # Same palette as Figure 4, the station bias map.
      low = "#0B57D0", mid = "#F7F7F7", high = "#E3120B", midpoint = 0,
      limits = c(-3, 3), oob = squish,
      # One line to save vertical space; was three lines.
      name = "Signed difference (mm/day)     Blue: RS-ML lower     Red: RS-ML higher",
      guide = guide_colorbar(
        title.position = "top",
        barwidth = grid::unit(5, "cm"),
        barheight = grid::unit(0.6, "cm")
      )
    ) +
    month_scale +
    labs(
      title = NULL,  # no title; the paper's caption goes below the figure
      subtitle = subtitle,
      x = "Calendar month",
      y = NULL,
      caption = paste0(
        continuation_note,
        "\nValues are RS-ML ETo \u2212 station-based ETo; colors are capped at \u00b13 mm/day."
      )
    ) +
    theme_station(10) +
    theme(
      # Print sizing: saved 8.5 x 11 in, shown about 6.5 in wide (x0.76).
      # Left-aligned panel label, as in Figure 5 and Figure A2.
      plot.subtitle = element_text(size = 13, face = "bold", hjust = 0, margin = margin(b = 8)),
      plot.title.position = "plot",
      axis.title.x = element_text(size = 13, face = "bold", margin = margin(t = 8)),
      axis.text.x = element_text(size = 12, face = "bold"),
      axis.text.y = element_text(size = 9.5, colour = "black"),
      strip.text.y = element_text(size = 12, face = "bold", angle = 0),
      strip.background = element_rect(fill = "grey94", colour = NA),
      panel.spacing.y = grid::unit(0.22, "lines"),
      legend.position = "bottom",
      legend.title = element_text(size = 12, face = "bold", hjust = 0.5),
      legend.frame = element_rect(colour = "black", linewidth = 0.5),   # outlined colour bar, as in Figure 4
      legend.text = element_text(size = 11),
      plot.caption = element_text(size = 11, hjust = 0.5, colour = "grey25", margin = margin(t = 6)),
      plot.margin = margin(10, 28, 12, 18)
    )
}

save_residual_heatmap_pages <- function(plots, name, width = 8.5, height = 11, dpi = 320) {
  suffixes <- letters[seq_along(plots)]
  for (i in seq_along(plots)) {
    ggsave(
      filename = file.path(FIGURE_DIR, paste0(name, "_", suffixes[i], ".png")),
      plot = plots[[i]], width = width, height = height, units = "in", dpi = dpi, bg = "white"
    )
    # pdf() substitutes "-" for U+2212 and draws it with the minus glyph; those warnings are muffled.
    withCallingHandlers(
      ggsave(
        filename = file.path(FIGURE_DIR, paste0(name, "_", suffixes[i], ".pdf")),
        plot = plots[[i]], width = width, height = height, units = "in", bg = "white"
      ),
      warning = function(w) if (grepl("U+2212", conditionMessage(w), fixed = TRUE)) invokeRestart("muffleWarning")
    )
  }

  grDevices::pdf(
    file = file.path(FIGURE_DIR, paste0(name, ".pdf")),
    width = width, height = height, onefile = TRUE, bg = "white"
  )
  withCallingHandlers(
    for (plot in plots) print(plot),
    warning = function(w) if (grepl("U+2212", conditionMessage(w), fixed = TRUE)) invokeRestart("muffleWarning")
  )
  grDevices::dev.off()
}

p_residual_heatmap_a <- make_residual_heatmap(
  page_a_regions,
  "Figure A1a. Station-month signed difference by CIMIS region",
  "(a) Northern and central-coastal California",   # panel label
  "Continued on the following page."
)
p_residual_heatmap_b <- make_residual_heatmap(
  page_b_regions,
  "Figure A1b. Station-month signed difference by CIMIS region (continued)",
  "(b) Central interior, southern, and desert California",
  "Continued from the preceding page."
)

save_residual_heatmap_pages(
  list(p_residual_heatmap_a, p_residual_heatmap_b),
  "Figure_A1_station_month_differences"
)

message("Station figures written to: ", normalizePath(FIGURE_DIR))
