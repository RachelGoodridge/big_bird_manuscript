import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from common import (COLOR_MAP, DESCENDANT_LINEAGES, format_year_axis, load_master, order_groups, save_figure, set_plot_theme, style_legend,
                    yearly_abundance)

set_plot_theme()
LINEAGES = ["founder"] + DESCENDANT_LINEAGES  # founder, A line, B line, Big Birds

# number of known individuals of the founder's lineages alive each year (every bird recorded on Daphne, whether measured / genotyped or not;
# the founder's line shows the years he was alive)
master = load_master()
summary = order_groups(yearly_abundance(master), LINEAGES, by=["Year", "Species"])

# add Big Birds end point in 2022 (none left)
bb_extinct = pd.DataFrame({"Year": [2022], "Species": pd.Categorical(["Big Birds"], categories=LINEAGES, ordered=True), "count_all": [0]})
summary = pd.concat([summary, bb_extinct], ignore_index=True).sort_values(by=["Year", "Species"])


############################
fig, ax = plt.subplots(1, 1, figsize=(7,5))
for lineage in LINEAGES:
    d = summary[summary["Species"] == lineage]
    ax.plot(d["Year"], d["count_all"], color=COLOR_MAP[lineage], linewidth=1.5, zorder=2, label=lineage)
    ax.scatter(d["Year"], d["count_all"], color=COLOR_MAP[lineage], edgecolor="none", s=25, zorder=3)

ax.set_ylabel("Known individuals per lineage")
format_year_axis(ax)
ax.set_xlim(1978, 2024)
ax.set_ylim(bottom=-0.5)

style_legend(ax, loc="upper left")
sns.despine(top=True, right=True, left=False, bottom=False, ax=ax)

plt.tight_layout()
save_figure("supplement/lineage_counts.png")
