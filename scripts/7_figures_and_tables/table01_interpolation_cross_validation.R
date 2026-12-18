# =============================================================================
# Table 1  Leave-one-out cross-validation performance of four interpolation methods
# Paper: Methods 2.5.1
# Draws the pooled January, July and October cross-validation metrics from 4f
# as a shaded table. Rows are bias, MAE and RMSE (mm/day); columns are the four
# methods. For each metric the best (lowest-error) method is dark teal and the
# runner-up mid teal, with bias judged by its absolute value. Only bias carries
# a sign (+ = predicts higher than observed on average).
# Input:   outputs/4_continuous_surface_agreement/4d_4f_interpolation_selection/interpolation_metrics_pooled.csv
# Outputs: outputs/7_figures_and_tables/Table_01_interpolation_cross_validation.png / .pdf
# Run from the repository root (open ETo-RS-ML.Rproj).
# =============================================================================

if (!file.exists("CITATION.cff")) stop("Run this script from the repository root.", call. = FALSE)
if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Install the ggplot2 package.", call. = FALSE)
library(ggplot2)

pooled_file <- file.path("outputs", "4_continuous_surface_agreement", "4d_4f_interpolation_selection", "interpolation_metrics_pooled.csv")
if (!file.exists(pooled_file)) stop("Run 4f first. Missing: ", pooled_file, call. = FALSE)
fig_dir <- file.path("outputs", "7_figures_and_tables")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
pooled <- read.csv(pooled_file, stringsAsFactors = FALSE)

# ---- Shared style (matches Figure 1 and Table 2) -------------------------------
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

# Styled like Table 2 and Figure 1: mostly black and white, light teal header
# row, dark grey grid, slightly rounded outer corners, bold Helvetica. All cells
# other than the best and runner-up stay white. MAE and RMSE are never negative.
metric_names <- c("Bias", "MAE", "RMSE")
values <- list(Bias = pooled$bias_mm_day, MAE = pooled$mae_mm_day, RMSE = pooled$rmse_mm_day)
ranks  <- list(Bias = pooled$rank_abs_bias, MAE = pooled$rank_mae, RMSE = pooled$rank_rmse)
method_header <- c(
  "IDW" = "IDW", "Ordinary kriging" = "Ordinary\nkriging",
  "Thin-plate spline" = "Thin-plate\nspline", "EBK" = "EBK"
)

label_w  <- 1.30          # inches; metric label column
method_w <- (6.5 - label_w) / nrow(pooled)
header_h <- 0.62
row_h    <- 0.58
total_h  <- header_h + length(metric_names) * row_h
x_edges  <- c(0, label_w + method_w * seq(0, nrow(pooled)))

shade_fill <- c(best = teal_dark, second = teal_mid, other = "white")
shade_text <- c(best = "white", second = ink, other = ink)

cells <- list()
add_cell <- function(col, top, h, label, fill, text_col, size_pt) {
  cells[[length(cells) + 1]] <<- data.frame(
    xmin = x_edges[col], xmax = x_edges[col + 1], ymin = top - h, ymax = top,
    label = label, fill = fill, text_col = text_col, size_pt = size_pt, stringsAsFactors = FALSE
  )
}
add_cell(1, total_h, header_h, "Metric", teal_light, ink, 13)
for (j in seq_len(nrow(pooled))) {
  add_cell(j + 1, total_h, header_h, method_header[[pooled$method[j]]], teal_light, ink, 13)
}
for (i in seq_along(metric_names)) {
  m <- metric_names[i]
  top <- total_h - header_h - (i - 1) * row_h
  add_cell(1, top, row_h, m, "white", ink, 13)
  for (j in seq_len(nrow(pooled))) {
    v <- values[[m]][j]
    lab <- if (m == "Bias") sub("^-", "\u2212", sprintf("%+.3f", v)) else sprintf("%.3f", v)
    shade <- if (ranks[[m]][j] == 1) "best" else if (ranks[[m]][j] == 2) "second" else "other"
    add_cell(j + 1, top, row_h, lab, shade_fill[[shade]], shade_text[[shade]], 14)
  }
}
cells <- do.call(rbind, cells)

outline <- round_rect(0, 6.5, 0, total_h)
masks   <- corner_masks(6.5, total_h)

p <- ggplot(cells) +
  geom_rect(aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill),
            colour = line_col, linewidth = 0.45) +
  geom_polygon(data = masks, aes(x = x, y = y, group = id), fill = "white", colour = NA) +
  geom_polygon(data = outline, aes(x = x, y = y), fill = NA, colour = line_col, linewidth = 0.7) +
  geom_text(aes(x = (xmin + xmax) / 2, y = (ymin + ymax) / 2, label = label,
                colour = text_col, size = size_pt / .pt),
            family = "Helvetica", fontface = "bold", lineheight = 0.95) +
  scale_fill_identity() +
  scale_colour_identity() +
  scale_size_identity() +
  coord_cartesian(xlim = c(0, 6.5), ylim = c(0, total_h), expand = FALSE, clip = "off") +
  theme_void(base_family = "Helvetica") +
  theme(plot.margin = margin(4, 4, 4, 4))
fig_w <- 6.5 + 0.12
fig_h <- total_h + 0.12

fig_file <- file.path(fig_dir, "Table_01_interpolation_cross_validation.png")
fig_pdf  <- sub("png$", "pdf", fig_file)
ggsave(fig_file, p, width = fig_w, height = fig_h, units = "in", dpi = 400, bg = "white")
# pdf() substitutes "-" for U+2212 and draws it as a minus; those warnings are muffled.
pdf_tmp <- tempfile(fileext = ".pdf")
withCallingHandlers(
  ggsave(pdf_tmp, p, width = fig_w, height = fig_h, units = "in", device = "pdf", bg = "white"),
  warning = function(w) if (grepl("U+2212", conditionMessage(w), fixed = TRUE)) invokeRestart("muffleWarning")
)
if (file.exists(fig_pdf)) file.remove(fig_pdf)
if (!file.copy(pdf_tmp, fig_pdf)) stop("Could not write ", fig_pdf, call. = FALSE)
unlink(pdf_tmp)
message("Wrote Table 1: ", fig_file, " and ", fig_pdf)
