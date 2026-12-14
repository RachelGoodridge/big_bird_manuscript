import os
import sys
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# Supplementary figure: IBIS kinship of the pedigree's parent-offspring pairs (pedigree_kinship.py), as histograms with the cutoffs between
# degrees of relatedness of figure 3. (A) biological parents (expected 1st degree), (B) nest parents recorded as not the biological parent
# (extra-pair offspring, egg dumping; expected not 1st degree). The few pairs named only in other_father / other_mother are not shown.
PEDIGREE_CHECK = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, f"{os.path.dirname(PEDIGREE_CHECK)}/figures_ibis/scripts")
from common import FIGURES, add_panel_letters, save_figure, set_plot_theme  # noqa: E402

# ---------------- settings you may want to change ----------------
FIG_SIZE = (9, 7)
BIN_WIDTH = 0.005
X_MAX = 0.27
PANELS = [("biological", "Biological parent", "#4A4A4A"), ("nest only", "Nest parent, not the biological parent", "#E07B39")]
OUT = f"{PEDIGREE_CHECK}/figures/pedigree_kinship.png"
# ------------------------------------------------------------------

pairs = pd.read_csv(f"{PEDIGREE_CHECK}/data/pedigree_kinship.tsv", sep="\t")
cutoffs = pd.read_csv(f"{PEDIGREE_CHECK}/data/degree_cutoffs.tsv", sep="\t", index_col=0)["kinship"].to_list()

set_plot_theme()
fig, axes = plt.subplots(len(PANELS), 1, figsize=FIG_SIZE, sharex=True)
bins = np.arange(0, X_MAX + BIN_WIDTH, BIN_WIDTH)
for ax, (relationship, title, color) in zip(axes, PANELS):
    d = pairs[pairs["relationship"] == relationship]
    ax.hist(d["Kinship_Coefficient"], bins=bins, color=color, edgecolor="white", linewidth=0.5, zorder=2)
    for c in cutoffs:
        ax.axvline(c, color="gray", linestyle="--", linewidth=1, zorder=1)
    first = (d["Degree"] == 1).sum()
    ax.set_title(f"{title} (n = {len(d):,}): {first:,} ({first / len(d):.0%}) called 1st degree", loc="left", pad=24)
    ax.set_ylabel("Parent-offspring pairs")
    ax.grid(axis="x", visible=False)
    ax.tick_params(axis="both", pad=10)  # keeps the x and y "0" tick labels apart at the corner
    for side in ["top", "right"]:
        ax.spines[side].set_visible(False)

# degree labels between the cutoffs, at the top of each panel
edges = [X_MAX] + cutoffs + [0]
for ax in axes:
    for degree, (hi, lo) in enumerate(zip(edges[:-1], edges[1:]), start=1):
        label = {1: "1st", 2: "2nd", 3: "3rd", 4: "4th"}.get(degree, "5th+")
        ax.text((hi + lo) / 2, 1.0, label, transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize="small", color="gray")
axes[-1].set_xlabel("IBIS kinship coefficient")
axes[-1].set_xlim(0, X_MAX)
fig.tight_layout(h_pad=2.5)
add_panel_letters(fig, list(axes), pad=26, anchor="label")
os.makedirs(os.path.dirname(OUT), exist_ok=True)
save_figure(os.path.relpath(OUT, FIGURES), fig)
print(OUT)
