import os
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from common import LOAD_PROXY
from figures_common import FIGURES, add_panel_letters, save_figure, set_plot_theme
from ibis_common import COLOR_MAP

# Step 7 of the inbreeding analyses: the inbreeding proxies of the B line, the Big Birds and the scandens descendants of the Big Birds (from
# 2011; fig 3B's purple points) against their first year, one panel per proxy, from inbreeding_per_bird.tsv (scripts/build_table.py). The
# other fortis and scandens of the same years are shown in gray behind them for comparison; high coverage birds are triangles. A supplementary
# figure, saved with the manuscript's figure settings (figures_ibis/scripts/common.py save_figure) but kept in load_proxy/figures/.

# ---------------- settings you may want to change ----------------
PANELS = [("FROH_0.3Mb", r"$F_\mathrm{ROH}$ (ROH $\geq$ 0.3 Mb)"),
          ("FROH_5Mb", r"$F_\mathrm{ROH}$ (ROH $\geq$ 5 Mb)"),
          ("het_per_site", "Heterozygosity (per SNP site)"),
          ("F", r"$F$ (pre-1987 baseline)")]  # baseline: pre-1987 G. fortis + G. scandens (in the caption)
FIG_SIZE = (12, 8.5)
X_LIMITS = (1989, 2024)
POINT_SIZE = 45
JITTER = 0.25          # random horizontal spread of the points of one year (years)
OUT = f"{LOAD_PROXY}/figures/inbreeding_vs_year.png"
# ------------------------------------------------------------------

table = pd.read_csv(f"{LOAD_PROXY}/inbreeding_per_bird.tsv", sep="\t", index_col="ind")
table["focal"] = table["group"].where(table["group"].isin(["B line", "Big Birds"]))
table.loc[table["scandens_descendant"], "focal"] = "scandens descendants"
FOCAL = {"B line": COLOR_MAP["B line"], "Big Birds": COLOR_MAP["Big Birds"], "scandens descendants": COLOR_MAP["scandens"]}
LABELS = {"B line": "B line", "Big Birds": "Big Birds", "scandens descendants": r"$G.\ scandens$ descendants"}
background = table[table["focal"].isna() & table["group"].isin(["fortis", "scandens"]) & table["year"].between(*X_LIMITS)]
rng = np.random.default_rng(1)
table["x"] = table["year"] + rng.uniform(-JITTER, JITTER, len(table))
background = table.loc[background.index]

set_plot_theme()
fig, axes = plt.subplots(2, 2, figsize=FIG_SIZE, sharex=True)
for ax, (column, label) in zip(axes.flat, PANELS):
    ax.scatter(background["x"], background[column], s=POINT_SIZE * 0.3, color="#D3D3D3", alpha=0.5, linewidth=0, zorder=1)
    for group, color in FOCAL.items():
        for coverage, marker in [("imputed", "o"), ("high coverage", "^")]:
            d = table[(table["focal"] == group) & (table["coverage"] == coverage)]
            ax.scatter(d["x"], d[column], s=POINT_SIZE, marker=marker, color=color, edgecolor="#333333", linewidth=0.6, alpha=0.9, zorder=3)
    # trend lines (least squares on year): a quadratic through the B line and the Big Birds together, pink until halfway between the last B line
    # year and the first Big Birds year, then purple; a straight line through the descendants; the quadratic ends and the straight line starts
    # halfway between the first descendants' year and the last Big Birds year, joined there by a dashed vertical line
    year = {g: table.loc[table["focal"] == g, "year"] for g in FOCAL}
    d = table[table["focal"].isin(["B line", "Big Birds"])]
    s = table[table["focal"] == "scandens descendants"]
    curve, line = np.polyfit(d["year"], d[column], 2), np.polyfit(s["year"], s[column], 1)
    switch = (year["B line"].max() + year["Big Birds"].min()) / 2
    drop = (year["scandens descendants"].min() + year["Big Birds"].max()) / 2
    for start, end, coef, color in [(year["B line"].min(), switch, curve, COLOR_MAP["B line"]), (switch, drop, curve, COLOR_MAP["Big Birds"]),
                                    (drop, year["scandens descendants"].max(), line, "#1E7B4A")]:
        years = np.linspace(start, end, 100)
        ax.plot(years, np.polyval(coef, years), color=color, linewidth=2.5, alpha=0.9, solid_capstyle="butt", zorder=2)
    ax.plot([drop, drop], [np.polyval(curve, drop), np.polyval(line, drop)], color="black", linestyle="--", linewidth=1.5, zorder=2)
    ax.set_ylabel(label)
    ax.set_xlim(*X_LIMITS)
    ax.set_xticks(np.arange(1990, 2025, 5))
    ax.grid(axis="x", visible=False)
    for side in ["top", "right"]:
        ax.spines[side].set_visible(False)
axes[0, 0].set_ylim(bottom=0)
axes[0, 1].set_ylim(bottom=0)

handles = [Line2D([], [], marker="o", linestyle="", markersize=8, markerfacecolor=c, markeredgecolor="#333333", label=LABELS[g]) for g, c in FOCAL.items()]
handles += [Line2D([], [], marker="o", linestyle="", markersize=6, markerfacecolor="#D3D3D3", markeredgecolor="none", label=r"other $G.\ fortis$ / $G.\ scandens$"),
            Line2D([], [], marker="^", linestyle="", markersize=8, markerfacecolor="white", markeredgecolor="#333333", label="high coverage")]
fig.legend(handles=handles, loc="lower center", ncol=len(handles), frameon=False, bbox_to_anchor=(0.5, -0.02))
fig.tight_layout(rect=(0, 0.04, 1, 1), h_pad=3)
add_panel_letters(fig, list(axes.flat), pad=6, anchor="label")
os.makedirs(os.path.dirname(OUT), exist_ok=True)
save_figure(os.path.relpath(OUT, FIGURES), fig)
print(OUT)
