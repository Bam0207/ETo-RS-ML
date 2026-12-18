# =============================================================================
# Figure 1  Workflow for the two ETo products and the four analyses
# Paper: Methods 2.1
#
# Diagram only (no data). The two ETo products run down the sides (inputs, then
# outputs); the four analyses sit between them, each fed by the data it compares:
#   Analysis 1 station-point agreement: RS-ML surfaces sampled at stations vs
#              station ETo points
#   Analysis 2 continuous surface agreement: RS-ML surfaces vs EBK surfaces
#   Analysis 3 seasonal and environmental associations: RS-ML, station ETo points
#              and CIMIS weather station values
#   Analysis 4 marginal difference in net-irrigation requirement: RS-ML surfaces
#              vs EBK surfaces
# Rounded boxes and bold Helvetica sized for print at a 6.5-inch text width.
#
# Inputs:  none
# Outputs: outputs/7_figures_and_tables/Figure_01_methods_workflow.png / .pdf
# Run from the repository root (open ETo-RS-ML.Rproj).
# =============================================================================

if (!file.exists("CITATION.cff")) stop("Run this script from the repository root.", call. = FALSE)
if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Install the ggplot2 package.", call. = FALSE)
library(ggplot2)

out_dir <- file.path("outputs", "7_figures_and_tables")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

teal_dark  <- "#00807A"  # same teal as the interpolation metrics matrix
teal_mid   <- "#9FD5D1"
teal_light <- "#E3F2F1"
ink        <- "#1A1A1A"
line_col   <- "grey30"

# Rounded rectangle as a polygon (coordinates are inches, so corners are round).
round_rect <- function(xmin, xmax, ymin, ymax, r = 0.09, n = 10) {
  a <- seq(0, pi / 2, length.out = n)
  corner <- function(cx, cy, from) data.frame(x = cx + r * cos(from + a), y = cy + r * sin(from + a))
  rbind(corner(xmax - r, ymax - r, 0), corner(xmin + r, ymax - r, pi / 2),
        corner(xmin + r, ymin + r, pi), corner(xmax - r, ymin + r, 3 * pi / 2))
}
polys <- function(b, prefix) {
  do.call(rbind, lapply(seq_len(nrow(b)), function(i) {
    p <- round_rect(b$xmin[i], b$xmax[i], b$ymin[i], b$ymax[i])
    p$id <- paste0(prefix, i); p$fill <- b$fill[i]; p   # unique id per box
  }))
}

# ---- Layout (inches) --------------------------------------------------------
X <- list(rs = c(0.85, 2.55), an = c(2.80, 4.50), st = c(4.75, 6.45))
Y <- list(
  header = c(6.40, 6.90), inputs = c(5.25, 6.10), outputs = c(4.00, 4.85),
  ebk = c(2.85, 3.70), a3 = c(1.70, 2.55), a4 = c(0.55, 1.40)
)
mid <- function(v) mean(v)

box <- function(x, y, label, fill, text_col = ink, size_pt = 11, tag = "") {
  data.frame(xmin = x[1], xmax = x[2], ymin = y[1], ymax = y[2], label = label,
             fill = fill, text_col = text_col, size_pt = size_pt, tag = tag,
             stringsAsFactors = FALSE)
}
products <- rbind(
  box(X$rs, Y$header, "RS-ML", teal_dark, "white", 13.5),
  box(X$st, Y$header, "Station-based", teal_dark, "white", 13.5),
  box(X$rs, Y$inputs, "Surface temperature,\nlatitude, day of year", teal_light, tag = "Input"),
  box(X$st, Y$inputs, "CIMIS weather\nstation values", teal_light, tag = "Input"),
  box(X$rs, Y$outputs, "Continuous\nETo surfaces", teal_light, tag = "Output"),
  box(X$st, Y$outputs, "Discrete\nETo points", teal_light, tag = "Output"),
  box(X$st, Y$ebk, "Interpolated into\nsurfaces with EBK", teal_light, tag = "Output")
)
# Tagged boxes: tag near the top edge, main label nudged down beneath it.
products$label_y <- (products$ymin + products$ymax) / 2 - ifelse(products$tag != "", 0.07, 0)
tags <- products[products$tag != "", ]

analyses <- data.frame(
  title = paste("Analysis", 1:4),
  # Names follow the Introduction, Sections 5.1-5.4
  label = c("Station-point\nagreement", "Continuous\nsurface agreement",
            "Seasonal and\nenvironmental\nassociations", "Marginal difference\nin net-irrigation\nrequirement"),
  ymin = c(Y$outputs[1], Y$ebk[1], Y$a3[1], Y$a4[1]),
  ymax = c(Y$outputs[2], Y$ebk[2], Y$a3[2], Y$a4[2]),
  fill = teal_mid, stringsAsFactors = FALSE
)
analyses$xmin <- X$an[1]; analyses$xmax <- X$an[2]
analyses$cy <- (analyses$ymin + analyses$ymax) / 2
# Centre each title + name as one block so the title-to-name gap is the same in
# every box, whether the name runs to two lines or three (heights in inches).
title_h <- 0.17; name_gap <- 0.06; name_line_h <- 10.5 * 0.95 / 72
n_lines <- lengths(strsplit(analyses$label, "\n", fixed = TRUE))
block_h <- title_h + name_gap + n_lines * name_line_h
analyses$title_y <- analyses$cy + block_h / 2 - title_h / 2
analyses$name_y  <- analyses$title_y - title_h / 2 - name_gap - n_lines * name_line_h / 2

# ---- Connectors -------------------------------------------------------------
rs_x  <- mid(X$rs)
st_x  <- mid(X$st)
bus_w <- 6.75               # CIMIS weather station values -> Analysis 3 (outer right route)
bus_p <- 6.60               # discrete ETo points -> Analysis 3 (inner right route)
a3_hi <- analyses$cy[3] + 0.14
a3_lo <- analyses$cy[3] - 0.14

seg <- function(x, y, xend, yend) data.frame(x = x, y = y, xend = xend, yend = yend)
arrow_segs <- rbind(
  seg(rs_x, Y$header[1], rs_x, Y$inputs[2] + 0.02),
  seg(st_x, Y$header[1], st_x, Y$inputs[2] + 0.02),
  seg(rs_x, Y$inputs[1], rs_x, Y$outputs[2] + 0.02),
  seg(st_x, Y$inputs[1], st_x, Y$outputs[2] + 0.02),
  seg(st_x, Y$outputs[1], st_x, Y$ebk[2] + 0.02),
  seg(X$rs[2], analyses$cy[1], X$an[1] - 0.02, analyses$cy[1]),   # RS-ML -> A1
  seg(X$st[1], analyses$cy[1], X$an[2] + 0.02, analyses$cy[1]),   # points -> A1
  seg(rs_x, analyses$cy[2], X$an[1] - 0.02, analyses$cy[2]),      # RS-ML -> A2
  seg(rs_x, analyses$cy[3], X$an[1] - 0.02, analyses$cy[3]),      # RS-ML -> A3
  seg(rs_x, analyses$cy[4], X$an[1] - 0.02, analyses$cy[4]),      # RS-ML -> A4
  seg(X$st[1], analyses$cy[2], X$an[2] + 0.02, analyses$cy[2]),   # EBK -> A2
  seg(bus_p, a3_hi, X$an[2] + 0.02, a3_hi),                       # points -> A3
  seg(bus_w, a3_lo, X$an[2] + 0.02, a3_lo),                       # weather -> A3
  seg(st_x, analyses$cy[4], X$an[2] + 0.02, analyses$cy[4])       # EBK -> A4
)
line_segs <- rbind(
  seg(rs_x, Y$outputs[1], rs_x, analyses$cy[4]),                  # RS-ML route down the left
  seg(X$st[2], mid(Y$inputs), bus_w, mid(Y$inputs)),              # weather route out ...
  seg(bus_w, mid(Y$inputs), bus_w, a3_lo),                        # ... and down
  seg(X$st[2], mid(Y$outputs), bus_p, mid(Y$outputs)),            # points route out ...
  seg(bus_p, mid(Y$outputs), bus_p, a3_hi)                        # ... and down
)
# EBK route: one line down from the EBK box into Analysis 4. The points and weather
# routes each cross it once (no break).
line_segs <- rbind(line_segs, seg(st_x, Y$ebk[1], st_x, analyses$cy[4]))

arrow_style <- arrow(type = "closed", length = unit(0.08, "in"))
box_polys <- rbind(polys(products, "product"), polys(analyses, "analysis"))

p <- ggplot() +
  geom_segment(data = line_segs, aes(x = x, y = y, xend = xend, yend = yend),
               colour = line_col, linewidth = 0.6, lineend = "square") +
  geom_segment(data = arrow_segs, aes(x = x, y = y, xend = xend, yend = yend),
               colour = line_col, linewidth = 0.6, arrow = arrow_style) +
  geom_polygon(data = box_polys, aes(x = x, y = y, group = id, fill = fill),
               colour = teal_dark, linewidth = 0.7) +
  geom_text(data = products, aes(x = (xmin + xmax) / 2, y = label_y, label = label,
                                 colour = text_col, size = size_pt / .pt),
            family = "Helvetica", fontface = "bold", lineheight = 0.95) +
  geom_text(data = analyses, aes(x = (xmin + xmax) / 2, y = title_y, label = title),
            family = "Helvetica", fontface = "bold", size = 12 / .pt, colour = ink) +
  geom_text(data = analyses, aes(x = (xmin + xmax) / 2, y = name_y, label = label),
            family = "Helvetica", fontface = "bold", size = 10.5 / .pt, colour = "#2B2B2B", lineheight = 0.95) +
  geom_text(data = tags, aes(x = (xmin + xmax) / 2, y = ymax - 0.13, label = tag),
            family = "Helvetica", fontface = "bold.italic", size = 9 / .pt, colour = "grey30") +
  scale_fill_identity() +
  scale_colour_identity() +
  scale_size_identity() +
  coord_cartesian(xlim = c(0.72, 6.88), ylim = c(0.48, 6.97), expand = FALSE, clip = "off") +
  theme_void(base_family = "Helvetica") +
  theme(plot.margin = margin(4, 4, 4, 4))

png_file <- file.path(out_dir, "Figure_01_methods_workflow.png")
pdf_file <- file.path(out_dir, "Figure_01_methods_workflow.pdf")
fig_w <- 6.08 + 0.11 + 0.08
fig_h <- 6.49 + 0.11
ggsave(png_file, p, width = fig_w, height = fig_h, units = "in", dpi = 400, bg = "white")
pdf_tmp <- tempfile(fileext = ".pdf")
ggsave(pdf_tmp, p, width = fig_w, height = fig_h, units = "in", device = "pdf", bg = "white")
if (file.exists(pdf_file)) file.remove(pdf_file)
if (!file.copy(pdf_tmp, pdf_file)) stop("Could not write ", pdf_file, call. = FALSE)
unlink(pdf_tmp)

message("Figure 1 written to:\n  ", png_file, "\n  ", pdf_file)
