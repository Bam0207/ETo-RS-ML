# =============================================================================
# Figure 5  Monthly statewide agreement between RS-ML and continuous station-based ETo
# Paper: Results 3.2.1
#
# (a) Mean signed difference, RS-ML minus continuous station-based (mm/day);
#     red bars where RS-ML is higher, blue where lower.
# (b) Relative raster MAE: mean absolute difference as a percentage of the
#     mean continuous station-based ETo, on the same cells.
# Both panels come from one table (4h), computed on the cells valid in all
# twelve months. Sized for the page (6.5 x 7.0 in).
#
# Inputs:  outputs/4_continuous_surface_agreement/4h_relative_differences/rq2_monthly_stats_percent.csv
# Outputs: outputs/7_figures_and_tables/Figure_05_monthly_surface_agreement.png / .pdf
# Run from the repository root (open ETo-RS-ML.Rproj).
# =============================================================================

need <- c("ggplot2", "patchwork")
missing <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install: ", paste(missing, collapse = ", "), call. = FALSE)
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })

if (!file.exists("CITATION.cff")) stop("Run this script from the repository root.", call. = FALSE)
stats_file <- file.path("outputs", "4_continuous_surface_agreement", "4h_relative_differences", "rq2_monthly_stats_percent.csv")
fig_dir <- file.path("outputs", "7_figures_and_tables")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

s <- read.csv(stats_file, stringsAsFactors = FALSE)
if (nrow(s) != 12 || !all(s$month == month.abb)) stop("Expected 12 monthly rows, Jan-Dec.", call. = FALSE)
# Consistency check: relative MAE must equal 100 * MAE / mean EBK on the same mask.
if (max(abs(s$rel_mae_pct - 100 * s$mae_mm / s$ebk_mean_mm)) > 1e-6) {
  stop("rel_mae_pct is not 100 * mae_mm / ebk_mean_mm; check the input table.", call. = FALSE)
}
s$month <- factor(s$month, levels = month.abb)
s$direction <- ifelse(s$mean_diff_mm >= 0, "RS-ML higher", "RS-ML lower")

# Styling shared with Figures 2-3 ------------------------------------------------
col_higher <- "#D73027"   # Figure 2 "RS-ML higher than station-based ETo"
col_lower  <- "#0072B2"   # Figure 2 "RS-ML lower than station-based ETo"
col_line   <- "#333333"   # Figure 3 charcoal
minus_lab  <- function(x) gsub("-", "−", format(x, trim = TRUE))
pt <- function(points) points / .pt   # geom_text sizes are in mm

# Readability: all figure text bold Helvetica, axis text black.
theme_fig <- theme_minimal(base_size = 10, base_family = "Helvetica") +
  theme(
    text = element_text(family = "Helvetica", face = "bold"),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(colour = "grey88", linewidth = 0.35),
    axis.line.x = element_line(colour = "black", linewidth = 0.4),
    axis.ticks = element_line(colour = "black", linewidth = 0.35),
    axis.ticks.length = grid::unit(0.1, "cm"),
    axis.title.y = element_text(size = 10.5, face = "bold", margin = margin(r = 8)),
    axis.text = element_text(size = 9.5, colour = "black"),
    plot.title = element_text(size = 11.5, face = "bold", hjust = 0, margin = margin(b = 12)),
    plot.title.position = "plot",
    legend.position = "none",
    plot.margin = margin(4, 6, 4, 4)
  )

# (a) Mean signed difference -------------------------------------------------------
p_a <- ggplot(s, aes(month, mean_diff_mm, fill = direction)) +
  geom_col(width = 0.7, colour = "black", linewidth = 0.25) +
  geom_hline(yintercept = 0, colour = "black", linewidth = 0.5) +
  scale_fill_manual(values = c("RS-ML higher" = col_higher, "RS-ML lower" = col_lower)) +
  # Range stays -0.8 to 0.6; the x-axis line sits at -0.8 in place of a -0.8 tick label.
  scale_y_continuous(limits = c(-0.8, 0.6), breaks = seq(-0.6, 0.6, by = 0.2),
                     labels = function(x) minus_lab(sprintf("%.1f", x)),
                     expand = expansion(add = c(0, 0.03))) +
  labs(title = "(a) Mean signed difference", x = NULL,
       # "Continuous station-based ETo" = the EBK surfaces
       y = "RS-ML \u2212 continuous\nstation-based ETo (mm/day)") +
  theme_fig

# (b) Relative raster MAE ------------------------------------------------------------
# Every month is labelled. Labels sit below the point, except January and October,
# where the neighbouring line segments run below the point and a label there would
# cross the line. The January maximum and July minimum are bold.
lab <- s
lab$label <- sprintf("%.1f%%", lab$rel_mae_pct)
# Y-axis runs 10-37% (no need to start at 0%; show the small
# month-to-month changes). Label offsets scale with the shorter range. The January
# label sits to the right of its point so the axis can stop just above 35.7%.
lab$above <- lab$month == "Oct"
lab$side  <- lab$month == "Jan"
lab$label_y <- lab$rel_mae_pct + ifelse(lab$side, 0, ifelse(lab$above, 1.6, -1.6))
lab$label_x <- as.numeric(lab$month) + ifelse(lab$side, 0.16, 0)
lab$hjust   <- ifelse(lab$side, 0, 0.5)
lab$face <- "bold"   # all month labels bold for readability (was: only the Jan maximum and Jul minimum)
p_b <- ggplot(s, aes(month, rel_mae_pct, group = 1)) +
  geom_line(colour = col_line, linewidth = 0.7) +          # about 2 pt
  geom_point(colour = col_line, size = 2.2) +
  geom_text(data = lab, aes(x = label_x, y = label_y, label = label, fontface = face, hjust = hjust),
            size = pt(9), family = "Helvetica") +
  scale_y_continuous(limits = c(10, 37), breaks = seq(10, 35, by = 5),
                     labels = function(x) paste0(x, "%"),
                     expand = expansion(add = c(0.3, 0.5))) +
  labs(title = "(b) Relative raster MAE (%)", x = NULL,
       y = "MAE (% of mean continuous\nstation-based ETo)") +
  theme_fig

# Blank spacer row keeps panel (a)'s lowest tick label clear of panel (b)'s title.
figure <- p_a / plot_spacer() / p_b + plot_layout(heights = c(1, 0.12, 1.45))

# Save (PDF written to a temporary file first, then moved into place).
png_file <- file.path(fig_dir, "Figure_05_monthly_surface_agreement.png")
pdf_file <- file.path(fig_dir, "Figure_05_monthly_surface_agreement.pdf")
ggsave(png_file, figure, width = 6.5, height = 7.0, units = "in", dpi = 400, bg = "white")
pdf_tmp <- tempfile(fileext = ".pdf")
withCallingHandlers(
  ggsave(pdf_tmp, figure, width = 6.5, height = 7.0, units = "in", device = "pdf", bg = "white"),
  warning = function(w) if (grepl("U+2212", conditionMessage(w), fixed = TRUE)) invokeRestart("muffleWarning")
)
if (file.exists(pdf_file)) file.remove(pdf_file)
if (!file.copy(pdf_tmp, pdf_file)) stop("Could not write ", pdf_file, call. = FALSE)
unlink(pdf_tmp)
message("Wrote ", png_file, " and ", pdf_file)
