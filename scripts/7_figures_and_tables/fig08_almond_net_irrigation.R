# =============================================================================
# Figure 8  Modeled California almond net-irrigation requirement under the two ETo scenarios
# Paper: Results 3.4
#
# (a) Annual difference in almond-area-weighted NIR depth, RS-ML minus continuous
#     station-based (mm; depth averaged over each whole 1-km cell). Grey marks
#     non-almond or excluded cells.
# (b) Monthly statewide NIR volume for each scenario (thousand acre-feet).
# This is modeled climatic net-irrigation requirement, not measured pumping. The
# annual totals and difference are in 6c's annual_water_accounting_summary.csv
# (checked by 6d). Basemap boundaries from map_boundaries.R.
#
# Inputs:  outputs/6_net_irrigation_requirement/6c_almond_net_irrigation/
#            rsml_minus_ebk_annual_nir_mm_almond_fraction_weighted.tif, monthly_water_accounting_summary.csv,
#            almond_fraction_1km_supported_all_months.tif
#          outputs/7_figures_and_tables/map_boundaries/map_context_natural_earth_admin1.gpkg
# Outputs: outputs/7_figures_and_tables/Figure_08_almond_net_irrigation.png / .pdf (one page)
#          and the separate panels Figure_08a_nir_difference_map, Figure_08b_monthly_net_irrigation
# Run from the repository root (open ETo-RS-ML.Rproj).
# =============================================================================

options(stringsAsFactors = FALSE)

required_packages <- c("dplyr", "ggplot2", "patchwork", "readr", "sf", "terra")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) stop("Install required packages: ", paste(missing_packages, collapse = ", "), call. = FALSE)

library(dplyr)
library(ggplot2)
library(patchwork)
library(readr)
library(sf)
library(terra)

if (!file.exists("CITATION.cff")) stop("Run this script from the repository root.", call. = FALSE)
ROOT <- file.path("outputs", "7_figures_and_tables")
dir.create(ROOT, recursive = TRUE, showWarnings = FALSE)
OUT <- file.path("outputs", "6_net_irrigation_requirement", "6c_almond_net_irrigation")
MAP_CONTEXT_GPKG <- file.path("outputs", "7_figures_and_tables", "map_boundaries", "map_context_natural_earth_admin1.gpkg")

required_files <- c(file.path(OUT, "monthly_water_accounting_summary.csv"), file.path(OUT, "almond_fraction_1km_supported_all_months.tif"), MAP_CONTEXT_GPKG)
if (any(!file.exists(required_files))) stop("One or more Figure 8 inputs are missing.", call. = FALSE)

# This is modeled net irrigation requirement, not a measured pumping volume.
monthly <- read_csv(file.path(OUT, "monthly_water_accounting_summary.csv"), show_col_types = FALSE) |>
  mutate(
    month_name = factor(month_name, levels = month.abb, ordered = TRUE),
    # Factor levels keep the original order (station-based EBK first, red) after the relabel.
    # "Continuous station-based ETo" = the EBK surfaces
    # Legend names the scenario, since the bars show NIR rather than ETo.
    source_label = factor(recode(eto_source, "EBK CIMIS PM" = "Continuous station-based ETo scenario",
                                 "RS-ML" = "RS-ML ETo scenario"),
                          levels = c("Continuous station-based ETo scenario", "RS-ML ETo scenario")),
    nir_thousand_af = net_irrigation_requirement_acre_feet / 1000
  )


# ---- (a) Annual NIR difference map -------------------------------------------
# show where the ETo-product difference falls instead of
# the almond extent. Plots the existing step-19 raster as saved (no new calculation):
# annual net-irrigation requirement, RS-ML minus continuous station-based (EBK) ETo
# scenario, in mm, weighted by each 1-km cell's almond fraction. Cropped to the
# Central Valley; the crop leaves out 453 scattered cells (about 1% of almond cells,
# 0.1% of the summed absolute difference).
diff_file <- file.path(OUT, "rsml_minus_ebk_annual_nir_mm_almond_fraction_weighted.tif")
if (!file.exists(diff_file)) stop("Missing ", diff_file, call. = FALSE)
nir_diff <- rast(diff_file)                       # EPSG:3310, 1 km
california <- st_read(MAP_CONTEXT_GPKG, layer = "california", quiet = TRUE) |> st_transform(3310)

bin_breaks <- c(-Inf, -100, -50, -20, -5, 5, 20, Inf)
bin_labels <- c("< −100", "−100 to −50", "−50 to −20", "−20 to −5",
                "−5 to 5", "5 to 20", "> 20")
bin_colors <- setNames(c("#313695", "#4575B4", "#74ADD1", "#ABD9E9", "#F7F7F7", "#F46D43", "#D73027"), bin_labels)
map_df <- as.data.frame(nir_diff, xy = TRUE, na.rm = TRUE)
names(map_df)[3] <- "diff_mm"
map_df$bin <- cut(map_df$diff_mm, bin_breaks, labels = bin_labels)

crop_x <- c(-250000, 150000)
crop_y <- c(-420000, 305000)
mile_m <- 1609.344
# 150-mile scale bar (50-mile divisions) along the top of the map, allowed to cross the
# state line; north arrow near the right edge. The bar area
# holds no almond cells.
sb_x <- -140000; sb_y <- 276000; sb_h <- 20000      # thicker bar
scale_segments <- data.frame(xmin = sb_x + c(0, 50, 100) * mile_m, xmax = sb_x + c(50, 100, 150) * mile_m,
                             fill = c("black", "white", "black"))
scale_labels <- data.frame(x = sb_x + c(0, 50, 100, 150) * mile_m, y = sb_y - 7000,
                           label = c("0", "50", "100", "150 mi"))   # labelled every 50 mi
arrow_x <- 128000

p_map <- ggplot() +
  # Grey background with its own legend key so it is not confused with near-zero
  # orchard cells.
  geom_sf(data = california, aes(colour = "Non-almond or excluded cells"), fill = "#B5B5B5", linewidth = 0.3) +
  geom_raster(data = map_df, aes(x = x, y = y, fill = bin), key_glyph = draw_key_polygon) +
  geom_sf(data = california, fill = NA, colour = "black", linewidth = 0.4) +
  geom_rect(data = scale_segments, aes(xmin = xmin, xmax = xmax), ymin = sb_y, ymax = sb_y + sb_h,
            fill = scale_segments$fill, colour = "black", linewidth = 0.4, inherit.aes = FALSE) +
  geom_text(data = scale_labels, aes(x = x, y = y, label = label), vjust = 1, size = 4.9,
            fontface = "bold", family = "Helvetica", inherit.aes = FALSE) +
  annotate("segment", x = arrow_x, xend = arrow_x, y = 115000, yend = 185000, linewidth = 0.7,
           arrow = grid::arrow(length = grid::unit(0.2, "cm"), type = "closed")) +
  annotate("text", x = arrow_x, y = 204000, label = "N", fontface = "bold", size = 5.6, family = "Helvetica") +
  scale_fill_manual(values = bin_colors, limits = bin_labels, drop = FALSE,
                    name = "RS-ML − continuous station-based\n(mm, almond-area weighted)") +
  # Legend keys outlined in black so the white -5 to 5 key is visible.
  scale_colour_manual(values = c("Non-almond or excluded cells" = "#B5B5B5"), name = NULL) +
  guides(fill = guide_legend(order = 1, reverse = TRUE, ncol = 1,
                             override.aes = list(colour = "black", linewidth = 0.6)),
         colour = guide_legend(order = 2, override.aes = list(colour = "black", linewidth = 0.6))) +
  coord_sf(crs = 3310, datum = NA, xlim = crop_x, ylim = crop_y, expand = FALSE) +
  labs(title = NULL, x = NULL, y = NULL) +   # panel label drawn separately at the left margin (see below)
  theme_void(base_size = 15, base_family = "Helvetica") +
  theme(
    text = element_text(family = "Helvetica", face = "bold"),
    plot.title = element_text(face = "bold", size = 17, hjust = 0, margin = margin(b = 6)),
    plot.title.position = "plot",
    panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.6),
    legend.position = "right",
    legend.box.spacing = grid::unit(0.9, "cm"),   # room between the map box and the legend
    legend.title = element_text(size = 12.5, face = "bold", lineheight = 1.05, margin = margin(b = 6)),
    legend.text = element_text(size = 12.5, face = "bold"),
    legend.key.size = grid::unit(0.75, "cm"),   # modestly smaller legend
    legend.box = "vertical", legend.spacing.y = grid::unit(0.35, "cm"),
    legend.key.spacing.y = grid::unit(0.08, "cm"),
    plot.margin = margin(4, 8, 4, 4)
  )

# ---- (b) Monthly NIR bars, all twelve months ----------------------------------------
# All twelve months shown (the Results text discusses
# December-February). January and December bars are near zero.
bars_df <- monthly

p_bars <- ggplot(bars_df, aes(x = month_name, y = nir_thousand_af, fill = source_label)) +
  # Black outlines on bars and legend keys; red = EBK-based, blue = RS-ML-based estimate.
  geom_col(position = position_dodge(width = 0.76), width = 0.68, colour = "black", linewidth = 0.3) +
  scale_fill_manual(values = c("Continuous station-based ETo scenario" = "#D7372B", "RS-ML ETo scenario" = "#1F78B4"), name = NULL) +
  scale_x_discrete(expand = expansion(add = c(0.45, 0.45))) +
  scale_y_continuous(breaks = seq(0, 1500, by = 250), minor_breaks = seq(0, 1625, by = 125),
                     labels = scales::comma, limits = c(0, 1650), expand = expansion(mult = c(0, 0))) +
  labs(title = NULL, x = "Calendar month", y = "Thousand acre-feet") +   # panel label drawn separately (see below)
  theme_minimal(base_size = 15, base_family = "Helvetica") +
  theme(
    text = element_text(family = "Helvetica", face = "bold"),
    plot.title = element_text(face = "bold", size = 17, hjust = 0, margin = margin(b = 8)),
    plot.title.position = "plot",
    axis.text = element_text(size = 14.5, colour = "black"),
    axis.title.y = element_text(size = 16, margin = margin(r = 10)),
    axis.title.x = element_text(size = 16, margin = margin(t = 8)),
    panel.grid.minor = element_line(colour = "grey92", linewidth = 0.25),
    panel.grid.major.x = element_blank(),
    axis.line = element_line(colour = "black", linewidth = 0.5),
    axis.ticks = element_line(colour = "black", linewidth = 0.5),
    axis.ticks.length = grid::unit(0.15, "cm"),
    legend.text = element_text(size = 13, margin = margin(l = 4)),
    legend.key.spacing.x = grid::unit(1.4, "cm"),
    legend.position = "bottom", legend.justification = "center",
    plot.margin = margin(10, 14, 8, 14)
  )

ggsave(file.path(ROOT, "Figure_08a_nir_difference_map.png"), p_map, width = 8.5, height = 7, units = "in", dpi = 320, bg = "white")
ggsave(file.path(ROOT, "Figure_08a_nir_difference_map.pdf"), p_map, width = 8.5, height = 7, units = "in", bg = "white")
ggsave(file.path(ROOT, "Figure_08b_monthly_net_irrigation.png"), p_bars, width = 11, height = 7.5, units = "in", dpi = 320, bg = "white")
ggsave(file.path(ROOT, "Figure_08b_monthly_net_irrigation.pdf"), p_bars, width = 11, height = 7.5, units = "in", bg = "white")

# One-page, vertically stacked version.
# wrap_elements() keeps patchwork from aligning panel (b)'s plotting area to the narrow,
# fixed-aspect map panel, which had squeezed the bar chart.
# Panel labels are separate text rows at the same left margin, so (a) and (b) line up
# on the left even though the fixed-shape map is centred.
panel_label <- function(txt) wrap_elements(full = grid::textGrob(
  txt, x = grid::unit(14, "pt"), hjust = 0,
  gp = grid::gpar(fontfamily = "Helvetica", fontface = "bold", fontsize = 15)))
figure_8_one_page <- panel_label("(a)  Annual difference in almond-area-weighted NIR depth") /
  wrap_elements(full = p_map) / plot_spacer() /
  panel_label("(b)  Monthly almond net-irrigation requirement") /
  wrap_elements(full = p_bars) +
  plot_layout(heights = c(0.05, 1.45, 0.03, 0.05, 0.85))

# pdf() may substitute "-" for U+2212 in the legend labels; those warnings are muffled.
quiet_minus <- function(expr) withCallingHandlers(expr, warning = function(w)
  if (grepl("U+2212", conditionMessage(w), fixed = TRUE)) invokeRestart("muffleWarning"))
ggsave(file.path(ROOT, "Figure_08_almond_net_irrigation.png"), figure_8_one_page, width = 8.5, height = 11, units = "in", dpi = 320, bg = "white")
quiet_minus(ggsave(file.path(ROOT, "Figure_08_almond_net_irrigation.pdf"), figure_8_one_page, width = 8.5, height = 11, units = "in", bg = "white"))
message("Wrote panels (a), (b) and the one-page Figure 8 to ", ROOT)
