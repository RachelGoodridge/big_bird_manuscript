import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from common import COLOR_MAP, add_panel_letters, load_allometry_birds, plot_trait_scatter, save_figure, set_plot_theme, style_legend

set_plot_theme()

# body size, beak size and beak pointedness against each other, for the birds of supp_allometry.py (no magnirostris, fuliginosa, hybrids, or
# unknowns), without regressions
PCS = ["PC(Body Size)", "PC(Beak Size)", "PC(Beak Pointedness)"]
PAIRS = [(PCS[0], PCS[1]), (PCS[1], PCS[2]), (PCS[0], PCS[2])]  # x, y of each panel

birds = load_allometry_birds()
birds = birds[~birds["Species"].isin(["magnirostris", "fuliginosa", "hybrid", "unknown", "Unknown"])]

# Big Bird morphospace: the Big Birds' min-max on each PC (a dashed box in each panel); print the other birds that fall within it on all
# three PCs
big = birds.loc[birds["Species"] == "Big Birds", PCS]
low, high = big.min(), big.max()
in_range = ((birds[PCS] >= low) & (birds[PCS] <= high)).all(axis=1) & (birds["Species"] != "Big Birds")
print("other birds within the Big Birds' min-max on all three PCs:", birds.loc[in_range, "Species"].value_counts().to_dict())
print("of which fortis / scandens:", list(birds.loc[in_range & birds["Species"].isin(["fortis", "scandens"]), "meaningful.unique"]))


fig, axes = plt.subplots(1, len(PAIRS), figsize=(21, 6))
for ax, (x, y) in zip(axes, PAIRS):
    handles = plot_trait_scatter(ax, birds, x, y)
    ax.add_patch(Rectangle((low[x], low[y]), high[x] - low[x], high[y] - low[y], fill=False, edgecolor=COLOR_MAP["Big Birds"], linestyle="--",
                           linewidth=1.4, alpha=0.6, zorder=5))
handles += [Line2D([], [], color=COLOR_MAP["Big Birds"], linestyle="--", linewidth=1.4, alpha=0.6, label="min-max\nrange")]
style_legend(axes[-1], handles=handles, bbox_to_anchor=(1, 1), loc="upper left")
plt.tight_layout()
add_panel_letters(fig, axes, anchor="label")
save_figure("supplement/morphospace.png", fig)
