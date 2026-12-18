import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from scipy import stats
from common import COLOR_MAP, add_bird_info, load_master, save_figure, set_plot_theme, style_legend

set_plot_theme()

# beak morphospace of the Daphne G. scandens in raw measurements (beak size = length + depth + width, beak pointedness = length / depth, as in
# supp_beak_traits_over_time.py), colored by period of the first year each bird was alive (light to dark green, 2022 darkest), over G. fortis
# in gray and with the Big Birds in purple. Circled: the N_CLOSEST scandens (of any year) closest to the Big Birds by Mahalanobis distance
# (the Big Birds' mean and covariance in these two traits, so that the traits' different scales and the shape of the cluster are accounted
# for); whether they are from 2022 more often than by chance is tested with the hypergeometric distribution (drawing N_CLOSEST of all
# scandens at random)
GROUPS = ["fortis", "scandens", "Big Birds"]
PERIODS = {"\n1975–1986": (1975, 1986), "\n1987–1995": (1987, 1995), "\n1996–2004": (1996, 2004), "\n2005–2012": (2005, 2012), "\n2022": (2022, 2022)}
GREENS = LinearSegmentedColormap.from_list("scandens_periods", ["#C7EBD3", "#43CD80", "#00441B"])  # light green -> scandens green -> darkest
PERIOD_COLORS = {p: GREENS(i / (len(PERIODS) - 1)) for i, p in enumerate(PERIODS)}
X, Y = "Beak Size (L + D + W)", "Beak Pointedness (L / D)"
DIST = "Mahalanobis Distance to Big Birds"
N_CLOSEST = 5

master = load_master()
birds = master[master["Species"].isin(GROUPS)].dropna(subset=["bill.length", "bill.depth", "bill.width"]).rename(columns={"meaningful.unique": "ind"})
birds = add_bird_info(birds, master)
birds[X] = birds["bill.length"] + birds["bill.depth"] + birds["bill.width"]
birds[Y] = birds["bill.length"] / birds["bill.depth"]
fortis, scandens, big = (birds[birds["Species"] == g] for g in GROUPS)
scandens = scandens.assign(period=pd.cut(scandens["Year"], [lo - 0.5 for lo, _ in PERIODS.values()] + [2022.5], labels=list(PERIODS)))
print("birds:", birds.groupby("Species").size().to_dict())
print("scandens per period:", scandens["period"].value_counts(sort=False).to_dict())

# Mahalanobis distance of every scandens to the Big Birds, and the N_CLOSEST closest
diff = scandens[[X, Y]].to_numpy() - big[[X, Y]].mean().to_numpy()
inv_cov = np.linalg.inv(np.cov(big[[X, Y]].to_numpy(), rowvar=False))
scandens[DIST] = np.sqrt(np.einsum("ij,jk,ik->i", diff, inv_cov, diff))
closest = scandens.nsmallest(N_CLOSEST, DIST)
n_2022 = (closest["Year"] == 2022).sum()
p = stats.hypergeom.sf(n_2022 - 1, len(scandens), (scandens["Year"] == 2022).sum(), N_CLOSEST)
print("closest scandens:\n", closest[["ind", "Year", X, Y, DIST]].round(2).to_string(index=False))
print(f"{n_2022} of the {N_CLOSEST} closest are from 2022 ({(scandens['Year'] == 2022).sum()} of {len(scandens)} scandens); "
      f"hypergeometric P(at least {n_2022}) = {p:.2g}")
print("2022 among the 10 closest:", (scandens.nsmallest(10, DIST)["Year"] == 2022).sum())

fig, ax = plt.subplots(figsize=(9.5, 6.5))
ax.scatter(fortis[X], fortis[Y], color="#BEBEBE", alpha=0.35, s=22, edgecolors="none", zorder=1)
for period, color in PERIOD_COLORS.items():  # later periods drawn on top
    d = scandens[scandens["period"] == period]
    ax.scatter(d[X], d[Y], color=color, alpha=0.75, s=30, edgecolors="white", linewidths=0.3, zorder=2)
ax.scatter(big[X], big[Y], color=COLOR_MAP["Big Birds"], alpha=0.75, s=34, edgecolors="white", linewidths=0.3, zorder=3)
ax.scatter(closest[X], closest[Y], facecolors="none", edgecolors="black", s=130, linewidths=1.0, alpha=0.75, zorder=4)
ax.set_box_aspect(1)  # a square plot area
ax.set_xlabel(X)
ax.set_ylabel(Y)
handles = [Line2D([], [], color="#BEBEBE", marker="o", linestyle="None", markersize=6, label="fortis")]
handles += [Line2D([], [], color=c, marker="o", linestyle="None", markersize=6, label=rf"$\it{{G.\ scandens}}$ {p}") for p, c in PERIOD_COLORS.items()]
handles += [Line2D([], [], color=COLOR_MAP["Big Birds"], marker="o", linestyle="None", markersize=6, label="Big Birds")]
            # Line2D([], [], color="black", marker="o", markerfacecolor="none", markeredgewidth=1.0, alpha=0.75, linestyle="None", markersize=9,
            #        label=f"{N_CLOSEST} closest\n" + rf"$\it{{G.\ scandens}}$" + "\nto Big Birds")]
style_legend(ax, handles=handles, loc="upper right", fontsize=9, handletextpad=0.3, borderpad=0.4, labelspacing=0.45)

sns.despine(top=True, right=True, ax=ax)
plt.tight_layout()
save_figure("supplement/scandens_morphospace.png", fig)
