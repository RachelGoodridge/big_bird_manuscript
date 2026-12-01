#!/usr/bin/env python
import importlib.util
import os
import sys
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.lines as mlines
import numpy as np
import random
import seaborn as sns
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA
from sklearn.cluster import KMeans, SpectralClustering
from sklearn.mixture import GaussianMixture
from sklearn.ensemble import RandomForestClassifier
from scipy.stats import norm
from scipy.optimize import fsolve
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import accuracy_score

# figures are saved next to this script, so it works from any working directory
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)

# reuse the bird metadata, beak PCs, colors, and plot theme from figures_ibis (loaded by path since all are named common.py)
_spec = importlib.util.spec_from_file_location("figures_common", f"{REPO}/figures_ibis/scripts/common.py")
sys.modules["figures_common"] = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(sys.modules["figures_common"])
from figures_common import COLOR_MAP, add_bill_pcs, add_panel_letters, load_master, set_plot_theme, species_label

set_plot_theme()
color_map_hex = {spp: COLOR_MAP[spp] for spp in ["fortis", "scandens", "fuliginosa", "hybrid"]}
# species are written as an italic "G. fortis" in figure legends
SPECIES_NAMES = {"fortis", "scandens", "fuliginosa"}

# set random seed
seed = 1
random.seed(seed)
np.random.seed(seed)

####################################################################################
# PCA

# Daphne birds (first year alive, lineages, and species corrections as in every other analysis) of the species of interest
master = load_master()
master = master[master["Species"].isin(["scandens", "fortis", "hybrid", "fuliginosa"])]
master.set_index("meaningful.unique", inplace=True)
master = master[["Species", "year", "bill.length", "bill.depth", "bill.width", "weight"]].dropna().copy()

# PC1/PC2 of bill dimensions -> beak size / beak pointedness (signed so larger values mean bigger / more pointed beaks)
master = add_bill_pcs(master)
exp_var1, exp_var2 = PCA(n_components=2).fit(StandardScaler().fit_transform(master[["bill.length", "bill.depth", "bill.width"]])).explained_variance_ratio_

# compute beak dimensions
master["pointy"] = master["bill.length"] / master["bill.depth"]
master["sum"] = master["bill.length"] + master["bill.depth"] + master["bill.width"]

def species_scatter(ax, x, y, xlabel, ylabel, legend=True):
    """Every bird's beak values, colored by species (with a species legend if legend)."""
    sns.scatterplot(data=master, x=x, y=y, hue="Species", palette=color_map_hex, s=40, alpha=0.7, legend=legend, ax=ax)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    if legend:
        leg = ax.legend(title=None)
        for text in leg.get_texts():
            if text.get_text() in SPECIES_NAMES:
                text.set_text(species_label(text.get_text()))
    sns.despine(ax=ax, top=True, right=True, left=True, bottom=True)


# PC1 vs. sum of beak traits (A) and PC2 vs. pointedness (B), with one species legend (in A)
fig, (ax_sum, ax_pointy) = plt.subplots(1, 2, figsize=(12.8, 4.8))
species_scatter(ax_sum, "PC(Beak Size)", "sum", "PC1, Beak Size", "Sum of Beak Traits")
species_scatter(ax_pointy, "PC(Beak Pointedness)", "pointy", "PC2, Beak Pointedness", "Beak Pointedness", legend=False)
fig.tight_layout()
add_panel_letters(fig, [ax_sum, ax_pointy], anchor="label")
fig.savefig(f"{HERE}/beak_pcs_vs_traits.png", dpi=450, bbox_inches="tight", pad_inches=0.05)
plt.close(fig)

# beak PCA of every bird (A); B, the PCA with the 2022 predictions, is drawn after the random forest below
fig_pca, (ax_pca, ax_rfc) = plt.subplots(1, 2, figsize=(12.8, 4.8))
species_scatter(ax_pca, "PC(Beak Size)", "PC(Beak Pointedness)", f"PC1, Beak Size ({round(exp_var1*100, 2)}%)",
                f"PC2, Beak Pointedness ({round(exp_var2*100, 2)}%)")

####################################################################################
# Random Forest

# remove hybrids
master = master[master["Species"] != "hybrid"].copy()

# get the admixture info
data = pd.read_csv(f"{REPO}/ancestry_estimates/whole_data_new/admixture/finches.9.Q", sep="\\s+", header=None)
fam = pd.read_csv(f"{REPO}/ancestry_estimates/whole_data_new/admixture/finches.fam", sep="\\s+", header=None)
data.index = fam[1]

# add the admixture info to the master dataframe
data.rename(columns={0: "anc_fort", 5: "anc_scan", 4: "anc_fuli"}, inplace=True)
for anc in ["anc_fort", "anc_scan", "anc_fuli"]:
    master[anc] = master.index.map(data[anc])

# remove any that were not sequenced
master.dropna(inplace=True)

# select training and test data
training = master[master["year"] != 2022].copy()
test = master[master["year"] == 2022].copy()
features = ["PC(Beak Size)", "PC(Beak Pointedness)", "weight", "anc_fort", "anc_scan", "anc_fuli"]

# function to find the outliers
def find_outliers(data):
    Q1 = data.quantile(0.25)
    Q3 = data.quantile(0.75)
    IQR = Q3 - Q1
    lower = Q1 - 1.5 * IQR
    upper = Q3 + 1.5 * IQR
    return(lower, upper)

# remove outliers of each species (except hybrids) and for each feature
inds_to_drop = []
for spp in ["scandens", "fortis", "fuliginosa"]:
    subset = training[(training["Species"] == spp)]
    for feature in features:
        lower, upper = find_outliers(subset[feature])
        outliers = subset[(subset[feature] < lower) | (subset[feature] > upper)].index.to_list()
        for outlier in outliers:
            inds_to_drop.append(outlier)
training.drop(inds_to_drop, inplace=True)

# split into features and labels
X_all = training[features].values
Y_all = training["Species"].values
X_test = test[features].values
Y_test = test["Species"].values

# evaluate the performace of the model
skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=seed)
accuracies = []
for fold, (train_idx, val_idx) in enumerate(skf.split(X_all, Y_all), 1):
    # split into training and validation sets
    X_train, X_val = X_all[train_idx], X_all[val_idx]
    Y_train, Y_val = Y_all[train_idx], Y_all[val_idx]

    # standardize features
    scaler = StandardScaler()
    X_train_scaled = scaler.fit_transform(X_train)
    X_val_scaled = scaler.transform(X_val)

    # fit Random Forest and predict on validation data
    clf = RandomForestClassifier(class_weight="balanced", random_state=seed)
    clf.fit(X_train_scaled, Y_train)
    Y_pred = clf.predict(X_val_scaled)

    # report the accuracy
    acc = accuracy_score(Y_val, Y_pred)
    accuracies.append(acc)
    print(f"Fold {fold} Accuracy: {round(acc * 100, 2)}%")

print(f"\nAverage Accuracy Across 5 Folds: {round(np.mean(accuracies) * 100, 2)}%")

# standardize features
scaler = StandardScaler()
X_all_scaled = scaler.fit_transform(X_all)
X_test_scaled = scaler.transform(X_test)

# fit Random Forest and predict on the test data
clf = RandomForestClassifier(class_weight="balanced", random_state=seed)
clf.fit(X_all_scaled, Y_all)
test["prediction"] = clf.predict(X_test_scaled)
test["same"] = (test["Species"] == test["prediction"])

####################################################################################
# Post-ML Plots

# plot the pca data again but with predictions for 2022 (B, next to the beak PCA of every bird)
different = test[~test["same"]]
sns.scatterplot(data=test[test["same"]], x="PC(Beak Size)", y="PC(Beak Pointedness)", hue="Species", palette=color_map_hex, s=30, alpha=0.6, zorder=2,
                ax=ax_rfc)
for spp, color in color_map_hex.items():
    train_sub = training[training["Species"] == spp]
    if not train_sub.empty:
        ax_rfc.scatter(train_sub["PC(Beak Size)"], train_sub["PC(Beak Pointedness)"], facecolors="none", edgecolors=color, marker="o", linewidths=0.8, s=20,
                       alpha=0.5, zorder=1)
    test_sub = different[different["prediction"] == spp]
    if not test_sub.empty:
        ax_rfc.scatter(test_sub["PC(Beak Size)"], test_sub["PC(Beak Pointedness)"], c=test_sub["Species"].map(color_map_hex), edgecolors=color, marker="o",
                       linewidths=1.5, s=50, alpha=0.75, zorder=3)
train_handle = mlines.Line2D([], [], color="gray", marker="o", linestyle="None", markersize=6, markerfacecolor="None", markeredgewidth=1, label="training")
test_handle = mlines.Line2D([], [], color="gray", marker="o", linestyle="None", markersize=6, markerfacecolor="gray", label="2022")
ax_rfc.set_xlabel("PC1, Beak Size")
ax_rfc.set_ylabel("PC2, Beak Pointedness")
ax_rfc.legend(title=None, handles=[train_handle, test_handle], loc="upper left")
sns.despine(ax=ax_rfc, top=True, right=True, left=True, bottom=True)
fig_pca.tight_layout()
add_panel_letters(fig_pca, [ax_pca, ax_rfc], anchor="label")
fig_pca.savefig(f"{HERE}/beak_pca_rfc_ml.png", dpi=450, bbox_inches="tight", pad_inches=0.05)
plt.close(fig_pca)

# ancestry vs. beak PC plots: one row per PC (beak size, beak pointedness), one column per ancestry, each panel with its own axes, and a single
# legend above
ancestries = {"anc_fort": "fortis", "anc_scan": "scandens", "anc_fuli": "fuliginosa"}
pcs = {"PC(Beak Size)": "PC1, Beak Size", "PC(Beak Pointedness)": "PC2, Beak Pointedness"}
fig, axs = plt.subplots(nrows=len(pcs), ncols=len(ancestries), figsize=(23, 12))
for row, (pc, pc_label) in enumerate(pcs.items()):
    for col, (anc, spp_name) in enumerate(ancestries.items()):
        ax = axs[row, col]
        sns.scatterplot(data=test[test["same"]], x=anc, y=pc, hue="Species", palette=color_map_hex, s=30, alpha=0.6, zorder=2, ax=ax)
        for spp, color in color_map_hex.items():
            train_sub = training[training["Species"] == spp]
            if not train_sub.empty:
                ax.scatter(train_sub[anc], train_sub[pc], facecolors="none", edgecolors=color, marker="o", linewidths=0.8, s=20, alpha=0.5, zorder=1)
            test_sub = different[different["prediction"] == spp]
            if not test_sub.empty:
                ax.scatter(test_sub[anc], test_sub[pc], c=test_sub["Species"].map(color_map_hex), edgecolors=color, marker="o", linewidths=1.5, s=50,
                           alpha=0.75, zorder=3)
        ax.set_xlabel(f"{species_label(spp_name)} ancestry")
        ax.set_ylabel(pc_label)
        handles, legend_labels = ax.get_legend_handles_labels()
        ax.get_legend().remove()
sns.despine(top=True, right=True, left=True, bottom=True)
plt.tight_layout(h_pad=3)  # room between the rows for the bottom row's panel letters
fig.legend(handles, [species_label(name) for name in legend_labels], loc="lower center", bbox_to_anchor=(0.5, 1.02), ncol=len(handles), frameon=False,
           fontsize=16, markerscale=2, handletextpad=0.1)
add_panel_letters(fig, axs.flatten(), fontsize=28, anchor="label", align=[[0, 3], [1, 4], [2, 5]])
plt.savefig(f"{HERE}/anc_vs_PCs.png", dpi=450, bbox_inches="tight", pad_inches=0.05)
plt.close()

# print out the ones that changed
print(different)