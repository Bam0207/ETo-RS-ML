# =============================================================================
# Figure 6  Monthly signed percentage differences between RS-ML and continuous
#           station-based ETo (twelve maps)
# Paper: Results 3.2.2
# Maps the cell-level percent difference, 100 x (RS-ML - EBK) / EBK, for each
# calendar month on the cells valid in all twelve months (computed in 4h). Grey
# marks California cells outside the EBK output extent, which ArcGIS Pro limited
# to the rectangle around the 107 input stations. The January RS-ML footprint
# supplies only the California outline drawn behind the values.
# Inputs:  outputs/4_continuous_surface_agreement/4h_relative_differences/relative_difference_percent_12_months.tif
#          outputs/2_rsml_eto/2f_rsml_surfaces/liu_rs_ml_eto_climatology_Jan_2014_2024.tif
# Outputs: outputs/7_figures_and_tables/Figure_06_monthly_relative_difference_maps.png / .pdf
# Run from the repository root (open ETo-RS-ML.Rproj).
# =============================================================================

options(stringsAsFactors = FALSE)

required_packages <- c("terra", "sf", "ggplot2", "dplyr", "tidyr")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) {
  stop("Install these packages before running this script: ", paste(missing_packages, collapse = ", "), call. = FALSE)
}
suppressPackageStartupMessages({
  library(terra)
  library(sf)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
})

if (!file.exists("CITATION.cff")) stop("Run this script from the repository root.", call. = FALSE)
percent_file <- file.path("outputs", "4_continuous_surface_agreement", "4h_relative_differences", "relative_difference_percent_12_months.tif")
rsml_january <- file.path("outputs", "2_rsml_eto", "2f_rsml_surfaces", "liu_rs_ml_eto_climatology_Jan_2014_2024.tif")
output_dir <- file.path("outputs", "7_figures_and_tables")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
missing_files <- c(percent_file, rsml_january)[!file.exists(c(percent_file, rsml_january))]
if (length(missing_files)) stop("Run 4h first. Missing:\n", paste(missing_files, collapse = "\n"), call. = FALSE)

month_abbreviations <- month.abb
percent_difference <- rast(percent_file)
names(percent_difference) <- month_abbreviations

# Shared figure styling ------------------------------------------------------
minus <- function(x) gsub("-", "\u2212", x)
percent_label <- function(x) minus(paste0(format(x), "%"))
color_positive <- "#D7372B"
color_negative <- "#1F7BB6"
color_dark <- "#333333"

theme_rq <- function(base_size = 12) {
  theme_minimal(base_size = base_size, base_family = "Helvetica") +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = base_size + 4),
      plot.subtitle = element_text(face = "bold", hjust = 0),
      axis.title = element_text(face = "bold"),
      axis.text = element_text(face = "bold", colour = "black"),   # black, as in Figures 1-4
      legend.position = "bottom",
      legend.title = element_blank(),
      legend.text = element_text(face = "bold"),
      panel.grid.minor = element_blank(),
      strip.text = element_text(face = "bold", size = base_size)
    )
}

save_figure <- function(plot, pdf_file, width, height) {
  # pdf() cannot encode U+2212 and substitutes "-", which it draws with the minus
  # glyph, so the PDF still shows minus signs; those warnings are muffled.
  # The PDF is written to a temporary file first and then moved into place.
  pdf_path <- file.path(output_dir, pdf_file)
  pdf_tmp <- tempfile(fileext = ".pdf")
  withCallingHandlers(
    ggsave(pdf_tmp, plot, width = width, height = height, device = "pdf"),
    warning = function(w) if (grepl("U+2212", conditionMessage(w), fixed = TRUE)) invokeRestart("muffleWarning")
  )
  if (file.exists(pdf_path)) file.remove(pdf_path)
  if (!file.copy(pdf_tmp, pdf_path)) stop("Could not write ", pdf_path, call. = FALSE)
  unlink(pdf_tmp)
  ggsave(
    file.path(output_dir, sub("pdf$", "png", pdf_file)), plot,
    width = width, height = height, dpi = 300, bg = "white"
  )
}

# Twelve monthly relative-difference maps ------------------------------------
# The January RS-ML footprint defines the California outline shown behind the
# relative-difference raster; it does not supply the comparison values.
state_outline <- st_as_sf(as.polygons(ifel(is.na(rast(rsml_january)), NA, 1)))
map_data <- as.data.frame(percent_difference, xy = TRUE, na.rm = TRUE) %>%
  pivot_longer(-c(x, y), names_to = "month", values_to = "percent_difference") %>%
  mutate(month = factor(month, levels = month_abbreviations, labels = month.name))

bin_breaks <- c(-Inf, -30, -15, -5, 5, 15, 30, 50, 75, Inf)
bin_labels <- minus(c(
  "< -30", "-30 to -15", "-15 to -5", "-5 to 5", "5 to 15",
  "15 to 30", "30 to 50", "50 to 75", "> 75"
))
bin_colors <- c("#313695", "#4575B4", "#ABD9E9", "#FFFFBF", "#FEE090", "#FDAE61", "#F46D43", "#D73027", "#A50026")
map_data$bin <- cut(map_data$percent_difference, bin_breaks, labels = bin_labels)

# North arrow and a segmented 100-mile scale bar (50-mile divisions), drawn only
# in the March panel, in the empty Nevada-side space. Coordinates are EPSG:3310
# metres; that space spans roughly x 60,000-541,000 m for y 150,000-450,000 m.
march <- factor("March", levels = month.name)
# scale bar above the north arrow. The bar sits below the
# panel's top edge and clear of its right edge; the arrow is centred under the bar,
# above the diagonal state border.
mile_m <- 1609.344
# Arrow near the right border, below the scale-bar labels.
north_arrow <- data.frame(month = march, x = 490000, y = 75000, yend = 190000)   # in from the border, under the end of the scale label
# 200-mile bar with 50-mile divisions; labels at 0, 100, and 200 mi.
scale_x <- 40000 + c(0, 50, 100, 150, 200) * mile_m
scale_y <- 405000   # close to the top border to save space
scale_h <- 30000    # thicker bar
scale_segments <- data.frame(
  month = march,
  xmin = head(scale_x, -1), xmax = tail(scale_x, -1),
  fill = c("black", "white", "black", "white")
)
# Numbers sit under the ticks; the unit sits just right of the bar so nothing
# runs past the panel edge.
# Only the two ends are labelled (the panel is too small for a middle label).
# "200" is centred under the end of the bar with "mi" on the line beneath it.
scale_labels <- data.frame(
  month = march,
  x = scale_x[c(1, 5)],
  y = scale_y - 10000,
  label = c("0", "200 mi"), hjust = c(0.5, 0.5)   # one line, so the label stays clear of the "N" below
)

# "Continuous station-based ETo" = the EBK surfaces
# The grey "outside" key gets its own legend row (label to the right of the key),
# so the nine difference bins have room.
outside_label <- "Outside continuous station-based ETo extent"
legend_levels <- bin_labels
legend_colors <- setNames(bin_colors, bin_labels)

figure_6 <- ggplot() +
  # Grey: inside California (RS-ML footprint) but outside the EBK output extent,
  # which ArcGIS limited to the rectangle around the 107 input stations.
  geom_sf(data = state_outline, aes(colour = outside_label), fill = "grey85", linewidth = 0.3) +
  geom_raster(data = map_data, aes(x, y, fill = bin)) +
  geom_sf(data = state_outline, fill = NA, colour = "black", linewidth = 0.3) +
  geom_segment(
    data = north_arrow, aes(x = x, xend = x, y = y, yend = yend),
    arrow = grid::arrow(length = grid::unit(0.18, "cm"), type = "closed"),
    linewidth = 0.6, colour = "black"
  ) +
  geom_text(
    data = north_arrow, aes(x = x, y = yend + 50000), label = "N",
    fontface = "bold", size = 4.2, family = "Helvetica"
  ) +
  geom_rect(
    data = scale_segments, aes(xmin = xmin, xmax = xmax),
    ymin = scale_y, ymax = scale_y + scale_h,
    fill = scale_segments$fill, colour = "black", linewidth = 0.35, inherit.aes = FALSE
  ) +
  geom_text(
    data = scale_labels, aes(x = x, y = y, label = label, hjust = hjust),
    vjust = 1, lineheight = 0.85, size = 3.6, fontface = "bold", family = "Helvetica", inherit.aes = FALSE
  ) +
  # Month labels sit in grey boxes on the left of each map, which leaves more
  # height for the maps themselves.
  facet_wrap(~ month, ncol = 3, strip.position = "left") +
  scale_fill_manual(
    values = legend_colors, limits = legend_levels, breaks = legend_levels, drop = FALSE,
    name = "(RS-ML \u2212 continuous station-based ETo) / continuous station-based ETo (%)"  # one line
  ) +
  scale_colour_manual(values = setNames("grey85", outside_label), name = NULL) +
  # A small margin (15 km) keeps the state outline off the panel border.
  coord_sf(
    crs = 3310, datum = NA, expand = FALSE,
    xlim = sf::st_bbox(state_outline)[c("xmin", "xmax")] + c(-15000, 15000),
    ylim = sf::st_bbox(state_outline)[c("ymin", "ymax")] + c(-15000, 15000)
  ) +
  guides(
    fill = guide_legend(
      order = 1, nrow = 1, title.position = "top", label.position = "bottom",
      keywidth = grid::unit(1.05, "cm"), keyheight = grid::unit(0.4, "cm")
    ),
    colour = guide_legend(
      order = 2, label.position = "right",
      keywidth = grid::unit(1.05, "cm"), keyheight = grid::unit(0.4, "cm")
    )
  ) +
  labs(title = NULL) +
  theme_rq(base_size = 12) +
  theme(
    # Print sizing: saved 7.5 in wide, shown about 6.5 in wide (x0.87). Title 16.2 pt -> 14 pt on the page.
    plot.title = element_text(face = "bold", hjust = 0.5, size = 16.2, margin = margin(b = 6)),
    axis.title = element_blank(), axis.text = element_blank(), panel.grid = element_blank(),
    panel.border = element_rect(fill = NA, colour = "grey10", linewidth = 0.6),
    strip.placement = "inside",
    strip.background = element_rect(fill = "grey92", colour = "grey10", linewidth = 0.6),
    strip.text.y.left = element_text(face = "bold", size = 12.5, angle = 90, margin = margin(0, 3, 0, 3)),
    strip.switch.pad.wrap = grid::unit(0, "cm"),
    panel.spacing.x = grid::unit(0.25, "cm"),
    panel.spacing.y = grid::unit(0.2, "cm"),
    legend.text = element_text(face = "bold", size = 10.5, lineheight = 0.9),   # bold for readability
    legend.title = element_text(face = "bold", size = 11.5, hjust = 0.5),
    legend.box = "vertical", legend.box.just = "center",
    legend.spacing.y = grid::unit(0.15, "cm"),
    legend.key.spacing.x = grid::unit(0.3, "cm"),   # more room between bin labels
    plot.margin = margin(5, 5, 5, 5)
  )

# 7.5 x 10 inches fits within 8.5 x 11-inch paper with 0.5-inch margins.
save_figure(
  figure_6,
  "Figure_06_monthly_relative_difference_maps.pdf",
  width = 7.5, height = 10
)
message("Wrote Figure 6 to: ", normalizePath(output_dir))
