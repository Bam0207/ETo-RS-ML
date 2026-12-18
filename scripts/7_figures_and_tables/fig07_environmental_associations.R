# =============================================================================
# Figure 7  Environmental associations with seasonal signed percentage differences
# Paper: Results 3.3
#
# (a) Relative importance (LMG, % of model R2) of the five predictors in the
#     warm- and cool-season regressions (5d).
# (b) Unadjusted relationship between minimum relative humidity and the seasonal
#     signed percentage difference, by season, with Pearson r and a fitted line;
#     points coloured by the percentage of low-sun days (scale fixed at 0-50%).
# No statistic is recalculated except the displayed Pearson r, computed from the
# same saved station-season table.
#
# Inputs:  outputs/5_environmental_associations/5d_seasonal_regression/
#            final_model_data.csv, lmg_relative_importance.csv, model_summary.csv
# Outputs: outputs/7_figures_and_tables/Figure_07_environmental_associations.png / .pdf
# Run from the repository root (open ETo-RS-ML.Rproj).
# =============================================================================

need <- c("dplyr", "ggplot2", "patchwork")
missing <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install: ", paste(missing, collapse = ", "), call. = FALSE)
suppressPackageStartupMessages({ library(dplyr); library(ggplot2); library(patchwork) })

if (!file.exists("CITATION.cff")) stop("Run this script from the repository root.", call. = FALSE)
tab_dir  <- file.path("outputs", "5_environmental_associations", "5d_seasonal_regression")
stat_dir <- file.path("outputs", "5_environmental_associations", "5d_seasonal_regression")
fig_dir  <- file.path("outputs", "7_figures_and_tables")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

model_data    <- read.csv(file.path(tab_dir, "final_model_data.csv"), check.names = FALSE)
lmg           <- read.csv(file.path(stat_dir, "lmg_relative_importance.csv"), check.names = FALSE)
model_summary <- read.csv(file.path(stat_dir, "model_summary.csv"), check.names = FALSE)

season_levels <- c("Warm season (Apr-Sep)", "Cool season (Oct-Mar)")
season_cols   <- c("Warm season (Apr-Sep)" = "#D73A2E", "Cool season (Oct-Mar)" = "#1F78B4")
preds <- c(rh_min_pct = "Minimum RH", pct_low_sun_days = "Low-sun days",
           temp_range_c = "Temperature range", wind_ms = "Wind speed",
           distance_to_coast_km = "Distance to coast")
col_dark <- "#333333"
fs <- 14   # print sizing: saved 9.5 in wide, shown about 6.5 in wide (x0.68)

theme_fig <- function(base_size = fs) {
  theme_minimal(base_size = base_size, base_family = "Helvetica") +
    theme(
      plot.subtitle = element_text(face = "bold", hjust = 0, size = base_size + 3, margin = margin(b = 8)),
      plot.title.position = "plot",   # (a) and (b) start at the left margin
      axis.title = element_text(face = "bold"),
      axis.text = element_text(face = "bold", colour = "black"),   # black, as in Figures 1-4
      legend.position = "bottom", legend.title = element_blank(),
      legend.text = element_text(face = "bold"),
      panel.grid.minor = element_blank(),
      strip.text = element_text(face = "bold", size = base_size)
    )
}

# ---- (a) LMG relative importance ---------------------------------------------
pred_order <- lmg %>% group_by(predictor) %>%
  summarise(m = mean(relative_importance_percent), .groups = "drop") %>%
  arrange(m) %>% pull(predictor)
# Legend and axis labels use plotmath for R^2 so the superscript renders in any PDF viewer.
season_labels <- do.call(expression, lapply(season_levels, function(s) {
  r2 <- sprintf("%.2f", model_summary$r_squared[model_summary$season == s])
  # Display only: en dash in the month range (data keys keep "Apr-Sep").
  bquote(bold(.(gsub("-", "\u2013", sub(" season", "", s))) * "," ~ R^2 == .(r2)))
}))

lmg_p <- lmg %>% mutate(
  label  = factor(preds[predictor], levels = preds[pred_order]),
  season = factor(season, levels = rev(season_levels)))

pA <- ggplot(lmg_p, aes(relative_importance_percent, label, fill = season)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.74) +
  geom_text(aes(label = sprintf("%.0f%%", relative_importance_percent)),
            position = position_dodge(width = 0.8), hjust = -0.15,
            size = 4.8, fontface = "bold", colour = col_dark) +
  scale_fill_manual(values = season_cols, breaks = season_levels, labels = season_labels) +
  scale_x_continuous(limits = c(0, max(lmg_p$relative_importance_percent) * 1.15),
                     breaks = seq(0, 40, 10), labels = function(b) paste0(b, "%"), expand = c(0, 0)) +
  labs(x = expression(bold("Relative importance (% of model " * R^2 * ")")), y = NULL,
       subtitle = "(a) Relative importance by season") +
  theme_fig() +
  theme(panel.grid.major.y = element_blank(),
        # Season key sits right under the x-axis title.
        legend.box.spacing = grid::unit(2, "pt"), legend.margin = margin(0, 0, 0, 0))

# ---- (b) Unadjusted relationship with minimum RH -----------------------------
counts <- model_data %>% count(season, name = "n")
panel_names <- setNames(sprintf("%s, n = %d", gsub("-", "\u2013", counts$season), counts$n), counts$season)[season_levels]   # en dash for display
model_data_b <- model_data %>%
  mutate(panel = factor(panel_names[season], levels = panel_names))
r_lab <- model_data_b %>% group_by(panel) %>%
  summarise(label = sprintf("Pearson r = %.2f", cor(rh_min_pct, percent_difference)), .groups = "drop")

x_lim <- range(model_data$rh_min_pct)
pB <- ggplot(model_data_b, aes(rh_min_pct, percent_difference)) +
  geom_hline(yintercept = 0, colour = col_dark, linewidth = 0.5) +
  geom_smooth(method = "lm", formula = y ~ x, fullrange = TRUE,
              colour = col_dark, fill = "grey85", linewidth = 0.8) +
  geom_point(aes(fill = pct_low_sun_days), shape = 21, colour = "grey20", size = 3, stroke = 0.4) +
  geom_text(data = r_lab, aes(x = -Inf, y = Inf, label = label),
            hjust = -0.15, vjust = 1.6, fontface = "bold", size = 5, colour = col_dark) +
  facet_wrap(~ panel, ncol = 2) +
  scale_fill_gradientn(
    colours = c("#2C7BB6", "#9EAFBE", "#FFF2A8", "#F4A15D", "#D7301F"),
    values = c(0, 0.2, 0.45, 0.72, 1), limits = c(0, 50), oob = scales::squish,
    breaks = seq(0, 50, 10), labels = function(b) paste0(b, "%"),
    name = "Low-sun days (% of days)") +
  scale_x_continuous(limits = x_lim, breaks = seq(10, 80, 10)) +
  scale_y_continuous(breaks = seq(-30, 90, 15), labels = function(b) gsub("-", "\u2212", paste0(b, "%"))) +   # true minus sign
  # Panel (b) shows seasonal signed percentage differences.
  labs(x = "Minimum relative humidity (%)", y = "RS-ML \u2212 station-based ETo (%)",
       subtitle = "(b) Seasonal signed percentage difference vs. minimum RH") +
  guides(fill = guide_colourbar(title.position = "top", title.hjust = 0.5,
                                barwidth = grid::unit(7, "cm"), barheight = grid::unit(0.45, "cm"))) +
  theme_fig() +
  theme(legend.title = element_text(face = "bold", size = fs + 1),
        legend.frame = element_rect(colour = "black", linewidth = 0.5),   # outlined colour bar, as in Figure 4
        axis.title.x = element_text(margin = margin(t = 10)),            # x-axis title a little lower
        panel.border = element_rect(fill = NA, colour = "grey60", linewidth = 0.4),
        strip.background = element_rect(fill = "grey92", colour = "grey60", linewidth = 0.4),
        panel.spacing = grid::unit(0.5, "cm"))

figure_7 <- wrap_elements(full = pA) / wrap_elements(full = pB) +
  plot_layout(heights = c(1, 1.25)) +
  plot_annotation(
    title = NULL,  # no title; the paper's caption goes below the figure
    theme = theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 20.5,  # 14 pt on the page
                                            family = "Helvetica", margin = margin(b = 8))))

png_file <- file.path(fig_dir, "Figure_07_environmental_associations.png")
pdf_file <- file.path(fig_dir, "Figure_07_environmental_associations.pdf")
ggsave(png_file, figure_7, width = 9.5, height = 12.5, dpi = 320, bg = "white")
# pdf() may substitute "-" for U+2212 (minus) or U+2013 (en dash); those warnings are muffled.
# The PNG always shows the true characters.
withCallingHandlers(
  ggsave(pdf_file, figure_7, width = 9.5, height = 12.5, device = "pdf"),
  warning = function(w) if (grepl("U+2212|U+2013", conditionMessage(w))) invokeRestart("muffleWarning")
)
message("Figure 7 written to:\n  ", png_file, "\n  ", pdf_file)
