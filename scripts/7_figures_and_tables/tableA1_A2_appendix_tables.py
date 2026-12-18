"""Tables A1 and A2  Appendix tables
Paper: Appendix Tables A1 and A2

  Table A1  Regression diagnostics for the seasonal models (from 5e)
  Table A2  Cool-season regression with and without January (from 5f)
Reads saved outputs and recomputes no statistic; values are only rounded for
display. Styled like Table 2: white cells, light-teal header row, dark-grey
grid, slightly rounded outer corners, bold Helvetica, 6.5-inch width, no title.
Both tables check that the model R-squared matches the paper's seasonal models.

Inputs:  outputs/5_environmental_associations/5e_regression_diagnostics/
           regression_diagnostics_tests.csv, regression_diagnostics_vif.csv
         outputs/5_environmental_associations/5f_cool_season_without_january/
           model_comparison.csv, coefficients_and_lmg.csv
Outputs: outputs/7_figures_and_tables/Table_A1_regression_diagnostics.png / .pdf
         outputs/7_figures_and_tables/Table_A2_cool_season_without_january.png / .pdf
Run from the repository root:
  python3 scripts/7_figures_and_tables/tableA1_A2_appendix_tables.py
Needs numpy, pandas and matplotlib.
"""
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import FancyBboxPatch, Polygon, Rectangle  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

if not os.path.exists("CITATION.cff"):
    sys.exit("Run this script from the repository root.")
OUT = os.path.join("outputs", "7_figures_and_tables")
os.makedirs(OUT, exist_ok=True)

TEAL_LIGHT, INK, LINE = "#E3F2F1", "#1A1A1A", "#4D4D4D"   # grey30 as in Table 2
# Header row a shade darker than the section rows:
# halfway between the light (#E3F2F1) and mid (#9FD5D1) project teals.
TEAL_HEADER = "#C1E4E1"
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Helvetica", "Nimbus Sans", "Liberation Sans", "Arial"],
    "font.weight": "bold", "text.color": INK,
    # PDF uses the standard Helvetica-Bold font, as R's pdf() does for Table 2 and Figures 1-8.
    "pdf.use14corefonts": True,
})
MINUS = "−"


def read(*parts):
    p = os.path.join("outputs", *parts)
    if not os.path.exists(p):
        sys.exit(f"Missing input: {p}")
    return pd.read_csv(p)


def pfmt(p):
    return "p < 0.001" if p < 0.001 else f"p = {p:.3f}" if p < 0.1 else f"p = {p:.2f}"


def draw_table(header, rows, col_w, name, row_h=0.42, header_h=0.60, group_rows=()):
    """rows: list of lists of cell text. group_rows: indexes of full-width group label rows."""
    # Rows with a two-line label get extra height (as in Table 2).
    hs = [row_h + 0.22 * max(c.count("\n") for c in r) for r in rows]
    tops = [None] * len(rows)
    total_h = header_h + sum(hs)
    W = sum(col_w)
    fig = plt.figure(figsize=(W + 0.12, total_h + 0.12))
    ax = fig.add_axes([0.06 / (W + 0.12), 0.06 / (total_h + 0.12), W / (W + 0.12), total_h / (total_h + 0.12)])
    ax.set_xlim(0, W)
    ax.set_ylim(0, total_h)
    ax.axis("off")
    x = [0]
    for w in col_w:
        x.append(x[-1] + w)
    # header
    for j, h in enumerate(header):
        ax.add_patch(Rectangle((x[j], total_h - header_h), col_w[j], header_h, facecolor=TEAL_HEADER,
                               edgecolor=LINE, linewidth=1.28))
        ax.text((x[j] + x[j + 1]) / 2, total_h - header_h / 2, h, ha="center", va="center",
                fontsize=12.5, fontweight="bold", linespacing=1.05)
    # body
    for i, r in enumerate(rows):
        top = total_h - header_h - sum(hs[:i])
        row_h = hs[i]
        if i in group_rows:
            ax.add_patch(Rectangle((0, top - row_h), W, row_h, facecolor=TEAL_LIGHT, edgecolor=LINE, linewidth=1.28))
            ax.text(W / 2, top - row_h / 2, r[0], ha="center", va="center", fontsize=11, fontweight="bold")
            continue
        for j, c in enumerate(r):
            ax.add_patch(Rectangle((x[j], top - row_h), col_w[j], row_h, facecolor="white",
                                   edgecolor=LINE, linewidth=1.28))
            ax.text((x[j] + x[j + 1]) / 2, top - row_h / 2, c, ha="center", va="center",
                    fontsize=11, fontweight="bold", linespacing=1.05)   # centered in every column, as in Table 2
    # Rounded outer outline; white patches trim the square cell corners (as in Table 2).
    r_c = 0.09   # same corner radius as the Figure 1 boxes
    th = np.linspace(0, np.pi / 2, 12)
    for cx, cy, px, py, start in [(W - r_c, total_h - r_c, W, total_h, 0), (r_c, total_h - r_c, 0, total_h, np.pi / 2),
                                  (r_c, r_c, 0, 0, np.pi), (W - r_c, r_c, W, 0, 3 * np.pi / 2)]:
        arc = np.column_stack([cx + r_c * np.cos(start + th), cy + r_c * np.sin(start + th)])
        ax.add_patch(Polygon(np.vstack([[px, py], arc]), closed=True, facecolor="white",
                             edgecolor="none", zorder=5))
    ax.add_patch(FancyBboxPatch((0, 0), W, total_h, boxstyle=f"round,pad=0,rounding_size={r_c}",
                                facecolor="none", edgecolor=LINE, linewidth=2.0, zorder=6, clip_on=False))
    png, pdf = (os.path.join(OUT, name + e) for e in (".png", ".pdf"))
    fig.savefig(png, dpi=400, facecolor="white")
    fig.savefig(pdf, facecolor="white")
    plt.close(fig)
    return png, pdf


# ---- Table A1: regression diagnostics (5e) -----------------------------------
tests = read("5_environmental_associations", "5e_regression_diagnostics", "regression_diagnostics_tests.csv")
vif = read("5_environmental_associations", "5e_regression_diagnostics", "regression_diagnostics_vif.csv")
seasons = ["Warm season (Apr-Sep)", "Cool season (Oct-Mar)"]
labels = {"rh_min_pct": "Minimum relative humidity", "pct_low_sun_days": "Low-sun days",
          "temp_range_c": "Daily temperature range", "wind_ms": "Wind speed",
          "distance_to_coast_km": "Distance to coast"}


def t(season, test, detail=None):
    d = tests[(tests["season"] == season) & (tests["test"] == test)]
    if detail is not None:
        d = d[d["detail"] == detail]
    if len(d) != 1:
        sys.exit(f"Expected one row for {season} / {test} / {detail}")
    return d.iloc[0]


rows_a1, groups_a1 = [], []
groups_a1.append(len(rows_a1)); rows_a1.append(["Variance inflation factor"])
for k, lab in labels.items():
    rows_a1.append([lab] + [f"{vif[(vif.season == s) & (vif.predictor == k)]['vif'].iloc[0]:.2f}" for s in seasons])
groups_a1.append(len(rows_a1)); rows_a1.append(["Residual spatial autocorrelation (Moran's I)"])
for kk in (4, 8, 12):
    mi = [t(s, "Moran's I (residuals)", f"k-nearest neighbours, k = {kk}") for s in seasons]
    rows_a1.append([f"{kk} nearest neighbors"] + [f"{r['statistic']:.2f} ({pfmt(r['p_value'])})" for r in mi])
groups_a1.append(len(rows_a1)); rows_a1.append(["Residual tests"])
bp = [t(s, "Breusch-Pagan (Koenker)") for s in seasons]
rows_a1.append(["Breusch–Pagan\n(Koenker) statistic"] + [f"{r['statistic']:.2f} ({pfmt(r['p_value'])})" for r in bp])
rs = [t(s, "RESET") for s in seasons]
rows_a1.append(["RESET F statistic"] + [f"{r['statistic']:.2f} ({pfmt(r['p_value'])})" for r in rs])
sw = [t(s, "Shapiro-Wilk") for s in seasons]
rows_a1.append(["Shapiro–Wilk W"] + [f"{r['statistic']:.3f} ({pfmt(r['p_value'])})" for r in sw])
for s in seasons:   # consistency with the models in the paper
    r2 = t(s, "Model check")["statistic"]
    if abs(r2 - (0.968087033365413 if s.startswith("Warm") else 0.874769774330205)) > 1e-9:
        sys.exit("5e R-squared does not match the seasonal model in the paper.")
a1 = draw_table(["Diagnostic", "Warm season\n(April–September)", "Cool season\n(October–March)"],
                rows_a1, [2.90, 1.80, 1.80], "Table_A1_regression_diagnostics", group_rows=groups_a1)

# ---- Table A2: cool season with and without January (5f) ---------------------
mc = read("5_environmental_associations", "5f_cool_season_without_january", "model_comparison.csv").set_index("model")
cl = read("5_environmental_associations", "5f_cool_season_without_january", "coefficients_and_lmg.csv")
if abs(mc.loc["original", "r_squared"] - 0.874769774330205) > 1e-9:
    sys.exit("5f original model does not match the cool-season model in the paper.")


def lmg(model, label):
    d = cl[(cl.model == model) & (cl.label == label)].iloc[0]
    return f"{d['lmg_percent_of_r2']:.1f} ({int(d['lmg_rank'])})"


m = ("original", "no_jan")
rows_a2, groups_a2 = [], []
rows_a2.append(["Months included"] + ["October–March", "Oct–Dec, Feb–Mar"])
rows_a2.append(["Stations"] + [f"{int(mc.loc[k, 'n_stations'])}" for k in m])
rows_a2.append(["R²"] + [f"{mc.loc[k, 'r_squared']:.3f}" for k in m])
rows_a2.append(["Adjusted R²"] + [f"{mc.loc[k, 'adjusted_r_squared']:.3f}" for k in m])
rows_a2.append(["Mean signed percentage\ndifference (SD), %"] +
               [f"{mc.loc[k, 'mean_percent_difference']:.1f} ({mc.loc[k, 'sd_percent_difference']:.1f})" for k in m])
rows_a2.append(["Pearson r with minimum\nrelative humidity"] + [f"{mc.loc[k, 'pearson_r_rh_min']:.2f}" for k in m])
groups_a2.append(len(rows_a2)); rows_a2.append(["Relative importance, LMG % of R² (rank)"])
for lab, txt in [("Minimum RH", "Minimum relative humidity"), ("Low-sun days", "Low-sun days"),
                 ("Wind speed", "Wind speed"), ("Temperature range", "Daily temperature range"),
                 ("Distance to coast", "Distance to coast")]:
    rows_a2.append([txt] + [lmg(k, lab) for k in m])
a2 = draw_table(["", "Cool-season model\n(as reported)", "Cool-season model\nwithout January"],
                rows_a2, [2.90, 1.80, 1.80], "Table_A2_cool_season_without_january",
                group_rows=groups_a2)

print("Wrote", *a1, *a2, sep="\n  ")
