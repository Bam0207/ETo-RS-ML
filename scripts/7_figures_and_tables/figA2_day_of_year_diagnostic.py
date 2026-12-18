"""Figure A2  Day-of-year diagnostic for the December-January increase in RS-ML ETo
Paper: Appendix Figure A2 (supports Methods 2.6.3 and Discussion 4.2)

Draws the 5g diagnostic results; loads no model and recomputes no prediction.
  (a) Day-of-year sweep: mean RS-ML ETo across the 107 CIMIS stations when only
      the day-of-year input changes (LST and latitude held at each station's
      December-January mean). Drawn July-June so the calendar-year boundary
      sits mid-panel. Band = 10th-90th percentile across stations.
  (b) Day-of-year swap: mean RS-ML ETo for December and January inputs given the
      December 15 or January 15 day of year, at the 107 stations (station-years)
      and on sampled statewide 1-km cells.
Helvetica bold (metric-identical fallbacks if Helvetica is missing), teal
palette as in Figure 1 and the tables, panel labels (a) and (b), no title.

Inputs:  outputs/5_environmental_associations/5g_day_of_year_diagnostic/ (CSV summaries)
Outputs: outputs/7_figures_and_tables/Figure_A2_day_of_year_diagnostic.png / .pdf
         outputs/7_figures_and_tables/Figure_A2_numbers.txt (values quoted in the caption)
Run from the repository root:
  python3 scripts/7_figures_and_tables/figA2_day_of_year_diagnostic.py
Needs pandas and matplotlib.
"""
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

if not os.path.exists("CITATION.cff"):
    sys.exit("Run this script from the repository root.")

IN = os.path.join("outputs", "5_environmental_associations", "5g_day_of_year_diagnostic")
OUT = os.path.join("outputs", "7_figures_and_tables")
os.makedirs(OUT, exist_ok=True)
NAME = "Figure_A2_day_of_year_diagnostic"

# ---- Style ------------------------------------------------------------------
TEAL_DARK, TEAL_MID, TEAL_LIGHT = "#00807A", "#9FD5D1", "#E3F2F1"
INK, GRID = "#1A1A1A", "#E0E0E0"   # grey88 as in Figure 4
# Helvetica if installed; metric-identical fallbacks otherwise.
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Helvetica", "Nimbus Sans", "Liberation Sans", "Arial"],
    "font.weight": "bold",
    "axes.labelweight": "bold",
    "axes.titleweight": "bold",
    "axes.unicode_minus": True,
    "pdf.fonttype": 42,
    "text.color": INK, "axes.labelcolor": INK,
    "xtick.color": "black", "ytick.color": "black",
})
FS_TITLE, FS_LAB, FS_TICK, FS_NOTE = 11.5, 10.5, 9.5, 9


def style_axes(ax):
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_linewidth(0.6)
    ax.yaxis.grid(True, color=GRID, linewidth=0.5)
    ax.set_axisbelow(True)
    ax.tick_params(labelsize=FS_TICK, width=0.5, length=3)
    for t in ax.get_xticklabels() + ax.get_yticklabels():
        t.set_fontweight("bold")


def read(name):
    p = os.path.join(IN, name)
    if not os.path.exists(p):
        sys.exit(f"Missing 5g output (run 5g first): {p}")
    return pd.read_csv(p)


# ---- Inputs -----------------------------------------------------------------
sweep = read("doy_sweep_mean.csv")
by_station = read("doy_sweep_by_station.csv")
jumps = read("doy_sweep_boundary_jumps.csv")
swap = read("station_swap_test_summary.csv").set_index("month")
cf = read("statewide_counterfactual_sampled_summary.csv").set_index("quantity")["mean_mm_day"]
lst_year = read("statewide_lst_dec_jan_by_year.csv")
lst_diff = read("statewide_lst_jan_minus_dec_summary.csv").set_index("Unnamed: 0")   # rows: day, night

n_stations = by_station["station_id"].nunique()
if len(sweep) != 366 or n_stations != 107:
    sys.exit("Expected a 366-day sweep over 107 stations.")
n_cells = int(read("statewide_counterfactual_sampled_summary.csv")["n_sampled_cells"].iloc[0])
jump_15_349 = jumps.loc[jumps["comparison"].str.startswith("yDate 349"), "mean_change_mm_day"].iloc[0]
jump_1_365 = jumps.loc[jumps["comparison"].str.startswith("yDate 365"), "mean_change_mm_day"].iloc[0]
largest_other = jumps.loc[jumps["comparison"].str.startswith("largest"), :].iloc[0]

# ---- Panel (a): sweep, drawn July to June -----------------------------------
# Position 0 = July 1 (day 182 in a common year; the model's yDate is a plain
# number, so day 182 is used for the start). Days 182-366 first, then 1-181.
first = sweep[sweep["yDate"] >= 182].copy()
second = sweep[sweep["yDate"] <= 181].copy()
first["x"] = first["yDate"] - 182
second["x"] = second["yDate"] + (366 - 182)
boundary_x = (first["x"].max() + second["x"].min()) / 2

month_start_doy = [182, 213, 244, 274, 305, 335, 1, 32, 60, 91, 121, 152]
month_lab = ["Jul", "Aug", "Sep", "Oct", "Nov", "Dec", "Jan", "Feb", "Mar", "Apr", "May", "Jun"]
month_x = [d - 182 if d >= 182 else d + (366 - 182) for d in month_start_doy]

fig = plt.figure(figsize=(6.5, 7.6))
gs = fig.add_gridspec(3, 2, height_ratios=[1.0, 0.38, 0.85], hspace=0.0, wspace=0.12,
                      left=0.12, right=0.98, top=0.94, bottom=0.10)
ax = fig.add_subplot(gs[0, :])

# Explanations live in the caption, so the panel keeps only the curve, band, boundary line, Dec 15 / Jan 15 points and the jump.
for part in (first, second):
    ax.fill_between(part["x"], part["p10"], part["p90"], color=TEAL_MID, alpha=0.55, linewidth=0)
    ax.plot(part["x"], part["mean"], color=TEAL_DARK, linewidth=1.8)
ax.axvline(boundary_x, color="#555555", linestyle=(0, (4, 3)), linewidth=0.9)

# Dec 15 and Jan 15 points (the day-of-year values used for the monthly predictions)
x349 = float(first.loc[first["yDate"] == 349, "x"].iloc[0])
x15 = float(second.loc[second["yDate"] == 15, "x"].iloc[0])
y349 = float(sweep.loc[sweep["yDate"] == 349, "mean"].iloc[0])
y15 = float(sweep.loc[sweep["yDate"] == 15, "mean"].iloc[0])
ax.scatter([x349, x15], [y349, y15], s=34, color=TEAL_DARK, edgecolor="black",
           linewidth=0.6, zorder=5)
# Jump arrow set well right of the boundary line, with
# dotted guides from the Dec 15 and Jan 15 points to its ends.
arrow_x = boundary_x + 32
ax.plot([x349, arrow_x], [y349, y349], color="black", linestyle=":", linewidth=0.9, zorder=4)
ax.plot([x15, arrow_x], [y15, y15], color="black", linestyle=":", linewidth=0.9, zorder=4)
ax.annotate("", xy=(arrow_x, y15), xytext=(arrow_x, y349),
            arrowprops=dict(arrowstyle="-|>", color="black", linewidth=1.2, mutation_scale=12,
                            shrinkA=0, shrinkB=0), zorder=6)
ax.text(arrow_x + 6, (y15 + y349) / 2, f"+{jump_15_349:.2f} mm/day",
        ha="left", va="center", fontsize=FS_NOTE + 0.5, fontweight="bold")

ax.set_xlim(-2, 366 - 1 + 2)
ax.set_ylim(0.8, 6.0)
ax.set_yticks([v / 2 for v in range(2, 13)])   # ticks every 0.5 mm/day, as in panel (b)
ax.set_xticks(month_x)
ax.set_xticklabels(month_lab)
ax.set_ylabel("RS-ML ETo (mm/day)", fontsize=FS_LAB, labelpad=8)
ax.set_xlabel("Day of year given to the model", fontsize=FS_LAB, labelpad=6)
style_axes(ax)

# ---- Panel (b): swap test ---------------------------------------------------
groups = ["December\ninputs", "January\ninputs"]
station_vals = {
    "Dec 15": [swap.loc["Dec", "mean_pred_ydate_dec15"], swap.loc["Jan", "mean_pred_ydate_dec15"]],
    "Jan 15": [swap.loc["Dec", "mean_pred_ydate_jan15"], swap.loc["Jan", "mean_pred_ydate_jan15"]],
}
cell_vals = {
    "Dec 15": [cf["December, own yDate (Dec 15)"], cf["January, given Dec 15 yDate"]],
    "Jan 15": [cf["December, given Jan 15 yDate"], cf["January, own yDate (Jan 15)"]],
}
panels = [(gs[2, 0], station_vals, "CIMIS stations"), (gs[2, 1], cell_vals, "Statewide 1-km cells")]
w = 0.36
axes_b = []
for i, (spec, vals, sub) in enumerate(panels):
    axb = fig.add_subplot(spec, sharey=axes_b[0] if axes_b else None)
    axes_b.append(axb)
    for j, (key, colr) in enumerate([("Dec 15", TEAL_MID), ("Jan 15", TEAL_DARK)]):
        xs = [k + (j - 0.5) * w for k in range(2)]
        axb.bar(xs, vals[key], width=w, color=colr, edgecolor="black", linewidth=0.5,
                label=f"{key} day of year")
        for x, v in zip(xs, vals[key]):
            axb.text(x, v + 0.05, f"{v:.2f}", ha="center", va="bottom", fontsize=FS_NOTE - 0.5,
                     fontweight="bold")
    axb.set_xticks([0, 1])
    axb.set_xticklabels(groups)
    axb.set_xlim(-0.6, 1.6)
    axb.set_ylim(0, 2.6)
    axb.set_title(sub, fontsize=FS_NOTE + 0.5, fontweight="bold", pad=6)
    style_axes(axb)
    axb.tick_params(axis="x", length=0, pad=3)
    if i == 0:
        axb.set_ylabel("RS-ML ETo (mm/day)", fontsize=FS_LAB, labelpad=8)
    else:
        plt.setp(axb.get_yticklabels(), visible=False)
        axb.tick_params(axis="y", length=0)
fig.text(0.012, ax.get_position().y1 + 0.02, "(a) Day-of-year sweep", fontsize=FS_TITLE,
         fontweight="bold", ha="left")
fig.text(0.012, axes_b[0].get_position().y1 + 0.045, "(b) Day-of-year swap", fontsize=FS_TITLE,
         fontweight="bold", ha="left")
handles, labels = axes_b[0].get_legend_handles_labels()
fig.legend(handles, labels, loc="lower center", ncol=2, frameon=False,
           prop={"weight": "bold", "size": FS_NOTE}, bbox_to_anchor=(0.55, 0.0))

png = os.path.join(OUT, NAME + ".png")
pdf = os.path.join(OUT, NAME + ".pdf")
fig.savefig(png, dpi=400, facecolor="white")
fig.savefig(pdf, facecolor="white")
plt.close(fig)

# ---- Numbers for the caption (written alongside the figure) -----------------
vp = lst_year.groupby("month")["valid_pixels"].mean()
lines = [
    f"stations in sweep: {n_stations}",
    f"sweep jump yDate 349 -> 15: {jump_15_349:.3f} mm/day",
    f"sweep jump yDate 365 -> 1: {jump_1_365:.3f} mm/day",
    f"largest one-day change elsewhere: {largest_other['mean_change_mm_day']:.3f} mm/day at yDate {largest_other['at_yDate']}",
    f"station swap Dec inputs: Dec15 {swap.loc['Dec','mean_pred_ydate_dec15']:.3f}, Jan15 {swap.loc['Dec','mean_pred_ydate_jan15']:.3f}, share Jan15 higher {swap.loc['Dec','share_jan15_higher']:.4f}",
    f"station swap Jan inputs: Dec15 {swap.loc['Jan','mean_pred_ydate_dec15']:.3f}, Jan15 {swap.loc['Jan','mean_pred_ydate_jan15']:.3f}, share Jan15 higher {swap.loc['Jan','share_jan15_higher']:.4f}",
    f"statewide cells n = {n_cells}; Jan-Dec as analyzed {cf['Jan minus Dec, own yDates (as analyzed)']:.3f}; same Dec15 yDate {cf['Jan minus Dec, both given Dec 15 yDate']:.3f}; same Jan15 yDate {cf['Jan minus Dec, both given Jan 15 yDate']:.3f}",
    f"statewide LST Jan-Dec mean: day {lst_diff.loc['day','mean']:.2f} C, night {lst_diff.loc['night','mean']:.2f} C",
    f"mean valid LST pixels per band: Dec {vp['Dec']:.0f}, Jan {vp['Jan']:.0f} (diff {100*(vp['Jan']-vp['Dec'])/vp['Dec']:.3f}%)",
]
with open(os.path.join(OUT, "Figure_A2_numbers.txt"), "w") as f:
    f.write("\n".join(lines) + "\n")
print("\n".join(lines))
print("Wrote", png, "and", pdf)
