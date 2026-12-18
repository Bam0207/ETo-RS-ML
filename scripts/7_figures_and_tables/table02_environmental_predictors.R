# =============================================================================
# Table 2  Environmental predictors in the seasonal regression models
# Paper: Methods 2.6.2
#
# Text only. Definitions match the scripts that compute the predictors: 5b
# (low-sun day = daily solar radiation below 60% of FAO-56 clear-sky radiation)
# and 5d (seasonal means of the six monthly values); distance to coast from 5c.
# Styled like Table 1 and Figure 1: black and white, light teal header row, dark
# grey grid, slightly rounded corners, bold Helvetica at a 6.5-inch width.
#
# Inputs:  none
# Outputs: outputs/7_figures_and_tables/Table_02_environmental_predictors.png / .pdf
# Run from the repository root (open ETo-RS-ML.Rproj).
# =============================================================================

if (!file.exists("CITATION.cff")) stop("Run this script from the repository root.", call. = FALSE)
if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Install the ggplot2 package.", call. = FALSE)
library(ggplot2)

out_dir <- file.path("outputs", "7_figures_and_tables")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- Shared style (matches Figure 1 and Table 1) ------------------------------
teal_dark  <- "#00807A"
teal_mid   <- "#9FD5D1"
teal_light <- "#E3F2F1"
ink        <- "#1A1A1A"
line_col   <- "grey30"  # same dark grey as the workflow arrows
corner_r   <- 0.05   # inches; a little tighter than the workflow boxes (0.09)

# Rounded rectangle as a polygon (coordinates are inches, so corners are round).
round_rect <- function(xmin, xmax, ymin, ymax, r = corner_r, n = 12) {
  a <- seq(0, pi / 2, length.out = n)
  corner <- function(cx, cy, from) data.frame(x = cx + r * cos(from + a), y = cy + r * sin(from + a))
  rbind(corner(xmax - r, ymax - r, 0), corner(xmin + r, ymax - r, pi / 2),
        corner(xmin + r, ymin + r, pi), corner(xmax - r, ymin + r, 3 * pi / 2))
}
# White patches that trim the square table corners to the rounded outline.
corner_masks <- function(w, h, r = corner_r, n = 12) {
  a <- seq(0, pi / 2, length.out = n)
  one <- function(cx, cy, from, px, py, id) {
    arc <- data.frame(x = cx + r * cos(from + a), y = cy + r * sin(from + a))
    d <- rbind(data.frame(x = px, y = py), arc); d$id <- id; d
  }
  rbind(one(w - r, h - r, 0,          w, h, "tr"), one(r, h - r, pi / 2,     0, h, "tl"),
        one(r, r, pi,                 0, 0, "bl"), one(w - r, r, 3 * pi / 2, w, 0, "br"))
}

# ---- Content ----------------------------------------------------------------
# Kept short: the seasonal aggregation (mean of the six monthly climatologies in
# each season; distance to coast is static) is stated in the paper's caption.
header <- c("Predictor", "Daily source variable", "Unit")
rows <- list(
  c("Minimum relative humidity", "CIMIS daily minimum relative humidity", "%"),
  c("Low-sun days", "Days with solar radiation below\n60% of FAO-56 clear-sky radiation", "% of days"),
  c("Daily temperature range", "CIMIS daily maximum minus\nminimum air temperature", "\u00b0C"),
  c("Wind speed", "CIMIS daily mean wind speed", "m/s"),
  c("Distance to coast", "Straight-line distance to the\nnearest Pacific coastline", "km")
)

# ---- Layout (inches) --------------------------------------------------------
col_w    <- c(2.30, 3.20, 1.00)  # sums to 6.5 in, the text width
header_h <- 0.50
row_h    <- 0.58
x_edges  <- c(0, cumsum(col_w))
n_rows   <- length(rows)
total_h  <- header_h + n_rows * row_h

cell <- function(row_index, col_index, label, header_row) {
  top <- if (header_row) total_h else total_h - header_h - (row_index - 1) * row_h
  h   <- if (header_row) header_h else row_h
  data.frame(
    xmin = x_edges[col_index], xmax = x_edges[col_index + 1],
    ymin = top - h, ymax = top,
    label = label,
    fill = if (header_row) teal_light else "white",
    text_col = ink,
    face = "bold",
    size_pt = if (header_row) 12.5 else 11,
    stringsAsFactors = FALSE
  )
}

cells <- rbind(
  do.call(rbind, lapply(seq_along(header), function(j) cell(0, j, header[j], TRUE))),
  do.call(rbind, lapply(seq_len(n_rows), function(i)
    do.call(rbind, lapply(seq_along(rows[[i]]), function(j) cell(i, j, rows[[i]][j], FALSE)))))
)

outline <- round_rect(0, sum(col_w), 0, total_h)
masks   <- corner_masks(sum(col_w), total_h)

p <- ggplot(cells) +
  geom_rect(aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill),
            colour = line_col, linewidth = 0.45) +
  geom_polygon(data = masks, aes(x = x, y = y, group = id), fill = "white", colour = NA) +
  geom_polygon(data = outline, aes(x = x, y = y), fill = NA, colour = line_col, linewidth = 0.7) +
  geom_text(aes(x = (xmin + xmax) / 2, y = (ymin + ymax) / 2, label = label,
                fontface = face, size = size_pt / .pt, colour = text_col),
            family = "Helvetica", lineheight = 0.95) +
  scale_fill_identity() +
  scale_colour_identity() +
  scale_size_identity() +
  coord_cartesian(xlim = c(0, sum(col_w)), ylim = c(0, total_h), expand = FALSE, clip = "off") +
  theme_void(base_family = "Helvetica") +
  theme(plot.margin = margin(4, 4, 4, 4))

png_file <- file.path(out_dir, "Table_02_environmental_predictors.png")
pdf_file <- file.path(out_dir, "Table_02_environmental_predictors.pdf")
fig_w <- sum(col_w) + 0.12
fig_h <- total_h + 0.12
ggsave(png_file, p, width = fig_w, height = fig_h, units = "in", dpi = 400, bg = "white")
# Write the PDF to a temporary file first, then move it into place.
pdf_tmp <- tempfile(fileext = ".pdf")
ggsave(pdf_tmp, p, width = fig_w, height = fig_h, units = "in", device = "pdf", bg = "white")
if (file.exists(pdf_file)) file.remove(pdf_file)
if (!file.copy(pdf_tmp, pdf_file)) stop("Could not write ", pdf_file, call. = FALSE)
unlink(pdf_tmp)


message("Table 2 written to:\n  ", png_file, "\n  ", pdf_file)
